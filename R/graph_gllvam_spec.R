# Language-agnostic JSON Schema v1.0 + binary Fortran-order data exporter for certified GLLVAM graphs.
# Lives in jaba.graph so downstream backends (e.g. jaba.torch persistent PyTorch worker) consume a
# stable, zero-`:::` public specification directly from graph_gllvam_view().

spec_ast_to_json <- function(expr) {
  if (is.null(expr) || missing(expr)) return(list(kind = "const", val = 0))
  if (is.numeric(expr) || is.logical(expr)) {
    v <- as.numeric(expr)
    if (any(!is.finite(v))) {
      stop("graph_gllvam_spec: non-finite numeric constant in model AST: ", deparse1(expr), call. = FALSE)
    }
    if (length(v) == 1L) return(list(kind = "const", val = v))
    return(list(kind = "const_vec", val = I(v)))
  }
  if (is.name(expr)) {
    return(list(kind = "var", name = as.character(expr)))
  }
  if (!is.call(expr)) {
    stop("graph_gllvam_spec: unsupported AST node type: ", typeof(expr), call. = FALSE)
  }
  op <- if (is.name(expr[[1L]])) as.character(expr[[1L]]) else deparse1(expr[[1L]])
  if (op == "(") return(spec_ast_to_json(expr[[2L]]))
  if (op == "[") {
    target <- spec_ast_to_json(expr[[2L]])
    raw_idx <- as.list(expr)[-(1:2)]
    idx_list <- lapply(raw_idx, function(a) {
      if (missing(a) || (is.name(a) && identical(as.character(a), ""))) {
        list(kind = "slice_all")
      } else {
        spec_ast_to_json(a)
      }
    })
    return(list(kind = "index", target = target, idx = idx_list))
  }
  args <- lapply(unname(as.list(expr)[-1L]), spec_ast_to_json)
  if (op == "-" && length(args) == 1L) return(list(kind = "call", fn = "neg", args = args))
  if (op == "+" && length(args) == 1L) return(args[[1L]])
  list(kind = "call", fn = op, args = args)
}

# Structurally collect all index variable symbols & indexed target symbols from ASTs
spec_scan_indexing <- function(exprs, data_names) {
  index_cols <- character()
  indexed_targets <- character()
  target_index_map <- list()
  for (e in unlist(lapply(exprs, dsl_calls), recursive = FALSE)) {
    if (!identical(e[[1L]], as.name("[")) || !is.name(e[[2L]])) next
    tnm <- as.character(e[[2L]])
    indexed_targets <- c(indexed_targets, tnm)
    d_syms <- intersect(unlist(lapply(as.list(e)[-(1:2)], \(a) if (!dsl_is_empty(a)) all.vars(a))), data_names)
    if (length(d_syms) > 0L) {
      index_cols <- c(index_cols, d_syms)
      target_index_map[[tnm]] <- unique(c(target_index_map[[tnm]], d_syms))
    }
  }
  list(
    index_cols = unique(index_cols),
    indexed_targets = unique(indexed_targets),
    target_index_map = target_index_map
  )
}

# Turns ordered(axis = ) and fix(values) of a node into numbers. What was written is on the node (graph_node()); the
# values are computed from the data
spec_parse_wrappers <- function(nd, dm, data) {
  ordered_axis <- if (!is.null(nd$ordered)) {
    if (!is.null(nd$ordered$axis)) {
      as.integer(eval(nd$ordered$axis, envir = data))
    } else if (length(dm) <= 2L) {
      length(dm)
    } else {
      stop(sprintf("graph_gllvam_spec: ordered() on %dD `%s` requires explicit `axis =`", length(dm), nd$name), call. = FALSE)
    }
  }
  fix_vals <- if (!is.null(nd$fix)) {
    if (isTRUE(nd$as_data)) {
      stop(sprintf("graph_gllvam_spec: fix(..., as_data = TRUE) on `%s` is not supported by GLLVAM spec export", nd$name), call. = FALSE)
    }
    raw_fix <- eval(nd$fix, envir = data)
    n_el <- prod(dm)
    if (length(raw_fix) == 1L) raw_fix <- rep(raw_fix, n_el)
    fv <- as.numeric(as.vector(raw_fix))
    if (length(fv) != n_el) {
      stop(sprintf("graph_gllvam_spec: fix() length %d does not match parameter dim %d", length(fv), n_el), call. = FALSE)
    }
    fv
  }
  list(ordered_axis = ordered_axis, fix_vals = fix_vals)
}

# The words of the language for which jaba.torch has a density (PRIOR_REGISTRY of pyjaba); normal_above_0 is normal()
# with a lower bound of 0. A registered distribution (register_distribution()) is not in this list: it is sent under
# its own name, and Python says whether it has the density (@register_prior)
spec_torch_priors <- c("normal", "normal_above_0", "lognormal", "half_normal", "student_t", "gamma", "inv_gamma", "pc_sd",
  "pc_prec", "exponential", "beta", "uniform", "dirichlet", "lkj_corr", "random_walk", "ar1", "weibull", "logistic", "multi_normal",
  "flat", "half_flat", "inv_wishart")

# Writes the arguments of a prior in the order of the language (args of the word, or as registered). The arguments on
# the node are complete: dsl_match() has checked them and filled in the defaults
spec_canonical_prior_args <- function(dist, args, inline_fn) {
  word <- sub("_above_0$", "", dist)
  if (!dist %in% c(spec_torch_priors, sub("^d_", "", ls(registered)))) {
    graph_stop(sprintf("jaba.torch does not have %s() as the prior of a parameter.", dist), more = "Fit the model with another method: ecm(), gibbs() or nuts().")
  }
  # The transform follows the range in the record (gllvam_bijector_of()). jaba.torch has three: all numbers, positive
  # numbers, 0 to 1; it has none for whole numbers and other ranges
  w <- dist_of_word(word)
  if (w$discrete || !any(vapply(list(c(-Inf, Inf), c(0, Inf), c(0, 1)), identical, NA, w$support))) {
    graph_stop(sprintf("jaba.torch has no transform for the prior %s(), which %s.", dist,
      if (w$discrete) "takes whole numbers" else sprintf("lies between %s and %s", w$support[1L], w$support[2L])),
      more = c("It has one for all numbers, for positive numbers and for numbers between 0 and 1.", "Fit the model with another method: ecm() or gibbs()."))
  }
  if (dist == "multi_normal" && !is.null(args$prec)) {
    stop("jaba.torch does not take `prec =` in the prior of a parameter; use `cov =`, or `sd =` with `corr =`.", call. = FALSE)
  }
  # multi_normal(): mu, then cov, or sd and corr
  order <- intersect(dsl_dist_table()[[word]]$args, names(args))
  lapply(unname(args[order]), \(e) spec_ast_to_json(inline_fn(e)))
}

#' Export a certified GLLVAM `jaba_graph` to JSON Schema v1.0 + binary Fortran-order data
#'
#' Produces a language-agnostic specification (`spec.json`) and lossless little-endian binary
#' array pack (`data.bin`, Fortran column-major `order = "F"`) suitable for external inference
#' engines such as `jaba.torch`'s persistent Python PyTorch worker.
#'
#' @param g A `jaba_graph` from [jaba_graph()].
#' @param out_dir Optional directory path where `spec.json` and `data.bin` are written. When
#'   `NULL`, returns the in-memory `spec` list without writing files.
#' @param allow_3pl Logical; whether to certify 3PL/4PL guessing expressions.
#' @return A list with `spec`, `view`, and (when `out_dir` is provided) `spec_path` and `bin_path`.
#' @export
graph_gllvam_spec <- function(g, out_dir = NULL, allow_3pl = TRUE) {
  g <- gllvam_constants(gllvam_censored(gllvam_coded(g)))
  view <- graph_gllvam_view(g, allow_3pl = allow_3pl)
  graph_gllvam_validate(view)

  nodes <- g$nodes
  dims <- graph_dims(g)
  inline_fn <- graph_inliner(g)
  empty_map <- structure(list(), names = character(0))

  gllvam_check_statements(g, allow_3pl, view$slot3_latent$layer1_disc$vars, inline_fn)

  obs_names <- names(view$slot1_outcomes)
  if (length(obs_names) == 0L) stop("graph_gllvam_spec: graph has no observed outcome nodes", call. = FALSE)

  l1_c_vars <- view$slot3_latent$layer1_cont$vars
  l1_d_vars <- view$slot3_latent$layer1_disc$vars
  all_l1 <- c(l1_c_vars, l1_d_vars)

  # Structural scan of all ASTs for index columns & indexed targets
  all_inlined <- lapply(nodes, \(x) inline_fn(x$rhs))
  idx_scan <- spec_scan_indexing(all_inlined, names(g$data))

  # Primary Layer 1 plate & unit count
  primary_plate <- view$slot3_latent$layer1_cont$plate
  if ((is.null(primary_plate) || is.na(primary_plate)) && length(l1_d_vars) > 0L) {
    cand <- idx_scan$target_index_map[[l1_d_vars[1L]]]
    if (length(cand) > 0L && cand[1L] %in% names(g$data)) primary_plate <- cand[1L]
  }
  if (is.na(primary_plate %||% NA_character_)) primary_plate <- NULL

  # Per-outcome plate detection (supports multi-outcome models with differing lengths like ctar/mnar/riclpm!)
  find_first_l1_plate <- function(expr, n_ov) {
    found <- NULL
    walk <- function(e) {
      if (!is.null(found) || missing(e) || !is.call(e)) return()
      if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% all_l1) {
        ix1 <- e[[3L]]
        if (is.name(ix1)) {
          cn <- as.character(ix1)
          if (cn %in% names(g$data) && length(g$data[[cn]]) == n_ov) { found <<- cn; return() }
        }
      }
      for (a in as.list(e)[-1L]) if (!missing(a)) walk(a)
    }
    walk(expr)
    found
  }

  outcomes_spec <- list()
  all_obs_cols <- character()
  for (ov in obs_names) {
    nd <- nodes[[ov]]
    ov_info <- view$slot1_outcomes[[ov]]
    lk <- gllvam_extract_outcome_link(nd, allow_3pl = allow_3pl, disc_lats = l1_d_vars, inline_fn = inline_fn)
    yn <- nd$vars[1L]
    gaps <- lapply(nd$vars, \(v) is.na(g$data[[v]]))
    if (length(unique(gaps)) > 1L) graph_stop(sprintf("jaba.torch takes `%s` only when they are missing in the same rows.", ov), more = "Fit the model with gibbs() or nuts().")
    n_ov <- as.integer(length(g$data[[yn]]))
    fold <- function(e) {
      f <- gllvam_fold(inline_fn(e), g, n_ov, paste0(yn, length(g$data)))
      g$data[names(f$data)] <<- f$data
      f$e
    }
    eta_inlined <- fold(lk$eta)
    extra_inlined <- lapply(lk$extra, fold)
    ov_plate <- find_first_l1_plate(eta_inlined, n_ov)
    if (is.null(ov_plate) && !is.null(primary_plate) && length(g$data[[primary_plate]]) == n_ov) {
      ov_plate <- primary_plate
    }
    # Which data columns appear in this outcome with length n_ov?
    ov_vars <- unique(c(nd$vars, all.vars(eta_inlined), unlist(lapply(extra_inlined, all.vars))))
    ov_obs_cols <- Filter(function(vn) {
      vn %in% names(g$data) && is.null(dim(g$data[[vn]])) && length(g$data[[vn]]) == n_ov &&
        !(vn %in% idx_scan$indexed_targets && !vn %in% nd$vars)
    }, ov_vars)
    if (!is.null(ov_plate)) ov_obs_cols <- unique(c(ov_obs_cols, ov_plate))
    all_obs_cols <- unique(c(all_obs_cols, ov_obs_cols))

    extra_json <- if (length(extra_inlined) > 0L) lapply(extra_inlined, spec_ast_to_json) else empty_map
    outcomes_spec[[ov]] <- list(
      name = yn,
      dist = ov_info$dist,
      link = ov_info$link,
      n_obs = n_ov,
      plate = ov_plate,
      obs_cols = I(ov_obs_cols),
      eta_ast = spec_ast_to_json(eta_inlined),
      extra_asts = extra_json
    )
  }
  n_obs <- as.integer(outcomes_spec[[1L]]$n_obs)
  # A latent variable that is not normal: its nodes come from a normal distribution (gllvam_base()), and one more outcome with a row
  # for each value has the log of the ratio of the two densities. Its columns are .prior_<v> and .unit_<v>, and .col_<v> for a matrix
  for (lv in Filter(\(v) !nodes[[v]]$dist %in% c("normal", "multi_normal"), l1_c_vars)) {
    nd <- nodes[[lv]]
    dm <- as.integer(dims[[lv]] %||% 1L)
    base <- gllvam_base(nd)
    cols <- paste0(c(".unit_", ".col_")[seq_along(dm)], lv)
    for (k in seq_along(dm)) g$data[[cols[k]]] <- as.vector(slice.index(array(0, dm), k))
    unit <- as.name(cols[1L])
    here <- as.call(c(quote(`[`), as.name(lv), lapply(cols, as.name)))
    # Each name with one value per unit is read at its own unit
    wide <- \(v) dm[1L] > 1L && identical(as.integer(dims[[v]] %||% dim(g$data[[v]]) %||% length(g$data[[v]]))[1L], dm[1L])
    own <- function(e) {
      if (is.name(e)) return(if (wide(as.character(e))) call("[", e, unit) else e)
      if (!is.call(e)) return(e)
      held <- if (identical(e[[1L]], quote(`[`))) 1:2 else 1L
      as.call(c(as.list(e)[held], lapply(as.list(e)[-held], \(a) if (dsl_is_empty(a)) a else own(a))))
    }
    y <- paste0(".prior_", lv)
    g$data[[y]] <- rep(0, prod(dm))
    ratio <- call("-", gllvam_log_density(list(dist = nd$dist, args = lapply(nd$args, \(e) own(inline_fn(e)))), as.name(y)),
      gllvam_log_density(list(dist = "normal", args = lapply(base, \(e) own(inline_fn(e)))), as.name(y)))
    idx_scan$index_cols <- c(idx_scan$index_cols, cols)
    all_obs_cols <- c(all_obs_cols, y, cols)
    outcomes_spec[[y]] <- list(name = y, dist = "log_lik", link = "identity", n_obs = as.integer(prod(dm)), plate = cols[1L], obs_cols = I(c(y, cols)),
      eta_ast = spec_ast_to_json(graph_substitute(ratio, stats::setNames(list(here), y))), extra_asts = empty_map)
    nodes[[lv]]$args <- base
  }

  index_cols <- unique(c(primary_plate, unlist(lapply(outcomes_spec, `[[`, "plate")), idx_scan$index_cols))
  index_cols <- intersect(index_cols, names(g$data))

  # Data columns: an index column is integer, the others are double (integers stay as they are); the shape does not change
  as_num <- function(val, nm, what) {
    dv <- as.double(val)
    if (any(is.infinite(dv))) stop(sprintf("graph_gllvam_spec: %s `%s` contains Inf/-Inf", what, nm), call. = FALSE)
    if (!is.null(dim(val))) dim(dv) <- dim(val)
    dv
  }
  clean_data <- list()
  for (nm in names(g$data)) {
    val <- g$data[[nm]]
    is_idx <- nm %in% index_cols
    if (is.factor(val) || is.character(val)) {
      if (!is_idx) next
      lvls <- if (is.factor(val)) levels(val) else sort(unique(val[!is.na(val)]))
      val <- as.integer(match(as.character(val), lvls))
    }
    if (!is.numeric(val) && !is.logical(val)) next
    clean_data[[nm]] <- if (nm %in% unlist(lapply(nodes[obs_names], `[[`, "vars"))) {
      as_num(val, nm, "observed outcome")
    } else if (is_idx) {
      flat <- as.double(val)
      if (anyNA(flat) || any(!is.finite(flat))) {
        stop(sprintf("graph_gllvam_spec: index column `%s` contains NA or non-finite values", nm), call. = FALSE)
      }
      if (any(flat != round(flat)) || any(flat < 1) || any(flat > 2147483647)) {
        stop(sprintf("graph_gllvam_spec: index column `%s` must contain positive 1-based integers (got range [%g, %g])",
                     nm, min(flat), max(flat)), call. = FALSE)
      }
      iv <- as.integer(flat)
      if (!is.null(dim(val))) dim(iv) <- dim(val)
      iv
    } else if (is.integer(val) && !anyNA(val)) {
      val
    } else {
      as_num(val, nm, "data variable")
    }
  }

  # Derive n_units from L1 declaration dim (falling back to max(primary_plate) or n_obs)
  l1_first <- all_l1[1L]
  n_units <- if (!is.null(l1_first) && !is.na(l1_first) && !is.null(dims[[l1_first]])) {
    as.integer(dims[[l1_first]][1L])
  } else if (!is.null(primary_plate) && primary_plate %in% names(clean_data)) {
    as.integer(max(clean_data[[primary_plate]], na.rm = TRUE))
  } else {
    n_obs
  }
  if (!is.null(primary_plate) && primary_plate %in% names(clean_data)) {
    if (max(clean_data[[primary_plate]]) > n_units) {
      stop(sprintf("graph_gllvam_spec: `%s` has index %d > n_units (%d)",
                   primary_plate, max(clean_data[[primary_plate]]), n_units), call. = FALSE)
    }
  }

  # Layer 1 Continuous (supporting normal AND multi_normal with cov / sd + corr)
  l1_cont_specs <- lapply(l1_c_vars, function(lv) {
    nd <- nodes[[lv]]
    dm <- as.integer(dims[[lv]] %||% 1L)
    if (!is.null(spec_parse_wrappers(nd, dm, g$data)$fix_vals)) {
      stop(sprintf("graph_gllvam_spec: fix() on integrated Layer 1 latent `%s` is not supported by GLLVAM spec export", lv),
           call. = FALSE)
    }
    ncol_k <- if (length(dm) >= 2L) dm[2L] else 1L
    mu_raw <- nd$args[["mu"]]
    if (identical(nd$dist, "multi_normal")) {
      if (!is.null(nd$args[["prec"]])) {
        stop(sprintf("graph_gllvam_spec: multi_normal(prec = ...) on Layer 1 latent `%s` is not supported by GLLVAM spec export (use `cov =` or `sd =` + `corr =`)", lv),
             call. = FALSE)
      }
      list(
        var = lv,
        dist = "multi_normal",
        dim = as.integer(prod(dm)),
        shape = I(dm),
        n_cols = as.integer(ncol_k),
        plate = primary_plate,
        mean_ast = spec_ast_to_json(inline_fn(mu_raw)),
        cov_ast = if (!is.null(nd$args[["cov"]])) spec_ast_to_json(inline_fn(nd$args[["cov"]])) else NULL,
        sd_ast = if (!is.null(nd$args[["sd"]])) spec_ast_to_json(inline_fn(nd$args[["sd"]])) else NULL,
        corr_ast = if (!is.null(nd$args[["corr"]])) spec_ast_to_json(inline_fn(nd$args[["corr"]])) else NULL
      )
    } else {
      list(
        var = lv,
        dist = "normal",
        dim = as.integer(prod(dm)),
        shape = I(dm),
        n_cols = as.integer(ncol_k),
        plate = primary_plate,
        mean_ast = spec_ast_to_json(inline_fn(mu_raw)),
        sd_ast = spec_ast_to_json(inline_fn(nd$args[["sigma"]]))
      )
    }
  })

  # Layer 1 Discrete (supporting categorical(prob=...), categorical(logit=...), and multi-column bernoulli(pk, dim=c(N,K)))
  l1_disc_specs <- lapply(l1_d_vars, function(dv) {
    nd <- nodes[[dv]]
    dm <- as.integer(dims[[dv]] %||% 1L)
    if (!is.null(spec_parse_wrappers(nd, dm, g$data)$fix_vals)) {
      stop(sprintf("graph_gllvam_spec: fix() on integrated Layer 1 discrete latent `%s` is not supported by GLLVAM spec export", dv),
           call. = FALSE)
    }
    ncol_k <- if (length(dm) >= 2L) dm[2L] else 1L
    has_logit <- !is.null(nd$args[["logit"]])
    prob_raw <- nd$args[["logit"]] %||% nd$args[["p"]] %||%
      graph_stop(sprintf("jaba.torch takes the classes `%s` with `p =` or `logit =` only.", dv), more = "Fit the model with another method: ecm() or gibbs().")
    list(
      var = dv,
      dist = nd$dist,
      dim = as.integer(prod(dm)),
      shape = I(dm),
      n_cols = as.integer(ncol_k),
      plate = primary_plate,
      n_classes = as.integer(view$counts$C_classes),
      prob_link = if (has_logit) "logit" else "prob",
      prob_ast = spec_ast_to_json(inline_fn(prob_raw))
    )
  })

  # The rows are written out only for an outcome that has a mean and an sd
  measured <- vapply(nodes[names(view$slot1_outcomes)], \(x) {d <- dist_of_word(x$dist); !is.null(d$location) && !is.null(d$scale) && !d$discrete}, NA)
  from_data <- if (any(measured)) start_from_data(graph_ir(g), graph_with(g, "integrate_out"))

  # Layer 2 u & Layer 3 h parameter blocks (supporting ordered, fix, corr, cov, interval, simplex)
  integrated <- graph_with(g, "integrate_out")
  prior_block_spec <- function(v, layer_tag) {
    nd <- nodes[[v]]
    dist <- nd$dist %||% "normal"
    if (gllvam_above_0(nd)) dist <- "normal_above_0"
    bij <- gllvam_bijector_of(dist)
    dm <- as.integer(dims[[v]] %||% 1L)
    nat_dim <- as.integer(prod(dm))
    wrap <- spec_parse_wrappers(nd, dm, g$data)

    unc_dim <- if (is.null(wrap$fix_vals)) gllvam_free_dim(bij, dm) else as.integer(sum(is.na(wrap$fix_vals)))

    list(
      var = v,
      integrated = v %in% integrated,
      layer = layer_tag,
      dist = dist,
      bijector = bij,
      dim = nat_dim,
      shape = I(dm),
      unc_dim = unc_dim,
      ordered_axis = wrap$ordered_axis,
      fix_vals = if (!is.null(wrap$fix_vals)) I(wrap$fix_vals) else NULL,
      arg_asts = spec_canonical_prior_args(dist, nd$args, inline_fn),
      start = if (is.null(wrap$fix_vals) && is.null(wrap$ordered_axis)) lapply(from_data[[v]], I)
    )
  }

  u_vars <- intersect(names(nodes), unlist(view$slot3_latent$layer2_u))
  l2_blocks <- lapply(u_vars, prior_block_spec, layer_tag = "layer2_u")
  h_vars <- intersect(names(nodes), view$slot4_priors_hyper$names)
  l3_blocks <- lapply(h_vars, prior_block_spec, layer_tag = "layer3_h")

  # Pack data.bin in raw Fortran column-major order
  data_manifest <- empty_map
  spec_path <- NULL
  bin_path <- NULL
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    bin_path <- file.path(out_dir, "data.bin")
    con <- file(bin_path, "wb")
    byte_off <- 0
    tryCatch({
      for (nm in names(clean_data)) {
        val <- clean_data[[nm]]
        shp <- if (!is.null(dim(val))) as.integer(dim(val)) else as.integer(length(val))
        flat <- as.vector(val)
        if (is.integer(val)) {
          writeBin(flat, con, size = 4L, endian = "little")
          nbytes <- 4 * length(flat)
          dtype <- "int32"
        } else {
          writeBin(as.double(flat), con, size = 8L, endian = "little")
          nbytes <- 8 * length(flat)
          dtype <- "float64"
        }
        data_manifest[[nm]] <- list(
          dtype = dtype,
          order = "F",
          shape = I(shp),
          is_scalar = is.null(dim(val)) && length(flat) == 1L && !(nm %in% idx_scan$indexed_targets) && !(nm %in% all_obs_cols),
          offset = byte_off,
          nbytes = nbytes
        )
        byte_off <- byte_off + nbytes
      }
    }, finally = close(con))
  }

  spec <- list(
    schema_version = "1.0",
    certified = isTRUE(view$certified),
    counts = list(
      d_theta = as.integer(view$counts$d_theta),
      C_classes = as.integer(view$counts$C_classes),
      dim_h = as.integer(sum(vapply(l3_blocks, `[[`, integer(1), "unc_dim"))),
      q_u = as.integer(sum(vapply(l2_blocks, `[[`, integer(1), "unc_dim"))),
      n_units = as.integer(n_units),
      n_obs = as.integer(n_obs)
    ),
    primary_plate = primary_plate,
    index_cols = I(index_cols),
    obs_cols = I(all_obs_cols),
    indexed_data_cols = I(intersect(idx_scan$indexed_targets, names(clean_data))),
    outcomes = unname(outcomes_spec),
    layer1_cont = l1_cont_specs,
    layer1_disc = l1_disc_specs,
    layer2_u = l2_blocks,
    layer3_h = l3_blocks,
    data_manifest = data_manifest
  )

  if (!is.null(out_dir)) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("graph_gllvam_spec: package `jsonlite` is required when `out_dir` is specified", call. = FALSE)
    }
    spec_path <- file.path(out_dir, "spec.json")
    jsonlite::write_json(spec, spec_path, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = FALSE)
  }
  list(spec = spec, view = view, spec_path = spec_path, bin_path = bin_path)
}
