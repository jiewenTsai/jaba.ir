# Symmetries of a model, and the alignment of draws from several chains.
#
# Build: jaba_graph() gives the lines of the model.
# Rewrite: a transformation of the unknown variables, proposed from what the lines read:
#   1. "permute"    : the labels of a discrete class, or exchangeable parallel components (MIRT-NC).
#   2. "procrustes" : an orthogonal rotation of the columns of two matrices (EFA, latent space IRT).
#   3. "sign"       : the sign of a factor with its loadings, paths and covariances.
# Simplify: the rewritten lines are simplified. The rewrite is a symmetry when they are the lines of the model again
# (R/graph_invariance.R). No value of an unknown is tried; what does not simplify is not reported.
#
# The proposals look at no prior, bound, fix() or ordered(): the comparison decides about all of them.

# Safely evaluate a constant/data expression against g$data and g$model$env
sym_eval <- function(e, g) {
  if (is.null(e)) return(NULL)
  env <- list2env(g$data, parent = g$model$env %||% baseenv())
  tryCatch(eval(e, envir = env), error = function(err) NULL)
}

# What the proposals read of every node
sym_node_meta <- function(g) {
  removed <- graph_with(g, "integrate_out")
  inline <- graph_inliner(g)
  size <- inv_dims(g)
  lapply(g$nodes, function(nd) {
    dims <- as.integer(size[[nd$name]])
    list(name = nd$name, stoch = identical(nd$op, "~"), observed = isTRUE(nd$observed), dist = nd$dist %||% "", dims = dims,
      n_el = prod(dims), rhs = nd$rhs, line = inline(nd$rhs), inline = inline, args = nd$args, integrated = nd$name %in% removed)
  })
}

# The variable of a plain reference `v` or `v[...]`, else ""
sym_ref <- function(e) {
  if (is.call(e) && identical(e[[1L]], as.name("["))) e <- e[[2L]]
  if (is.name(e)) as.character(e) else ""
}

# Keep what is a symmetry. The rewrites tried generate the whole group: a cycle and a swap, every factor alone
sym_keep <- function(groups, g, lines, unknown) {
  ok <- \(e) tryCatch(isTRUE(e), error = \(err) FALSE)
  Filter(Negate(is.null), lapply(groups, \(gr) {
    if (gr$type == "sign") {
      M <- length(gr$factors)
      gr$factors <- gr$factors[vapply(seq_len(M), \(f) ok(inv_sign(g, lines, unknown, gr, t(replace(rep(1, M), f, -1)))), NA)]
      return(if (length(gr$factors) > 0L) gr)
    }
    same <- if (gr$type == "permute") {
      ok(inv_permute(g, lines, unknown, gr, t(c(seq_len(gr$K)[-1L], 1L)))) && ok(inv_permute(g, lines, unknown, gr, t(replace(seq_len(gr$K), 1:2, 2:1))))
    } else {
      ok(inv_rotation(g, lines, gr))
    }
    if (same) gr
  }))
}

# ---- Propose: read the statements ----

sym_is_empty <- function(x) missing(x) || is.null(x) || identical(x, quote(expr = ))

# Collect all bracket calls v[i1, i2, ...] inside an expression
sym_collect_brackets <- function(e) {
  lapply(Filter(\(x) identical(x[[1L]], as.name("[")) && is.name(x[[2L]]), dsl_calls(e)), \(x) {
    ix <- as.list(x)[-(1:2)]
    list(var = as.character(x[[2L]]), args = ix[!(names(ix) %||% rep("", length(ix))) %in% "drop"], expr = x)
  })
}

# ---- Propose 1: labels of a class, exchangeable components ----

sym_detect_permute <- function(g, meta, unknown) {
  groups <- list()
  lines <- c(lapply(meta, `[[`, "rhs"), lapply(Filter(\(m) m$observed, meta), \(m) m$line))
  brackets <- Filter(\(br) br$var %in% unknown, unlist(lapply(lines, sym_collect_brackets), recursive = FALSE))
  along <- \(v, axis) list(var = v, kind = "axis", axis = as.integer(axis), dims = meta[[v]]$dims)

  for (z in Filter(\(v) meta[[v]]$dist %in% c("categorical", "bernoulli"), unknown)) {
    binary <- meta[[z]]$dist == "bernoulli"
    # Variables with one slice per class: v[z[...]], or v[z[...] + 1] for a 0/1 class
    members <- list()
    for (br in brackets) for (ax in seq_along(br$args)) {
      if (br$var == z || !z %in% all.vars(br$args[[ax]])) next
      a <- br$args[[ax]]
      if (binary == (is.call(a) && identical(a[[1L]], as.name("+")))) members[[paste0(br$var, ":", ax)]] <- along(br$var, ax)
    }
    if (length(members) == 0L) next
    # The class probabilities
    args <- meta[[z]]$args
    prob <- args[["p"]] %||% args$logit %||% args$probit
    w <- sym_ref(prob)
    if (w %in% unknown) {
      if (binary) {
        kind <- if (is.null(args[["p"]])) "negate" else "complement"
        members[[w]] <- list(var = w, kind = kind, axis = kind, dims = meta[[w]]$dims)
      } else {
        at <- if (is.call(prob)) which(vapply(as.list(prob)[-(1:2)], \(i) identical(i, quote(expr = )) || dsl_is_range(i), NA))
        ax <- if (length(at) == 1L) at else length(meta[[w]]$dims)
        members[[paste0(w, ":", ax)]] <- along(w, ax)
      }
    }
    K <- unique(unlist(lapply(members, \(m) if (m$kind == "axis") m$dims[m$axis])))
    if (length(K) != 1L || is.na(K) || K < 2L) next
    self <- list(var = z, kind = if (binary) "binary_flip" else "value", axis = "value", dims = meta[[z]]$dims)
    groups[[length(groups) + 1L]] <- list(type = "permute", K = as.integer(K), latent = z, members = c(unname(members), list(self)))
  }
  c(groups, sym_detect_exchangeable_tuples(meta, unknown))
}

# Tag members that belong to one group only, and put groups close to the data first (nested classes)
sym_order_groups <- function(g, groups) {
  if (length(groups) == 0L) return(groups)
  var_counts <- table(unlist(lapply(groups, \(gr) unique(unlist(lapply(gr$members, \(m) m$vars %||% m$var))))))
  groups <- lapply(groups, \(gr) {
    gr$members <- lapply(gr$members, \(m) c(m, list(exclusive = all(var_counts[m$vars %||% m$var] == 1L))))
    gr
  })
  latent <- lapply(groups, `[[`, "latent")
  deps <- vapply(latent, \(b) vapply(latent, \(a) {
    !is.null(a) && !is.null(b) && a != b && b %in% vapply(g$nodes[[a]]$reads, `[[`, "", "var")
  }, NA), logical(length(groups))) |> matrix(length(groups))
  own <- vapply(groups, \(gr) sum(vapply(gr$members, \(m) m$exclusive && m$kind %in% c("axis", "var_tuple"), NA)), 1L)
  groups[order(colSums(deps) - rowSums(deps), -own)]
}

# Flatten commutative binary operator (+ or *) into operand list
sym_flatten_op <- function(e, op) {
  if (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) {
    return(sym_flatten_op(e[[2L]], op))
  }
  if (is.call(e) && identical(e[[1L]], as.name(op)) && length(e) == 3L) {
    return(c(sym_flatten_op(e[[2L]], op), sym_flatten_op(e[[3L]], op)))
  }
  list(e)
}

# Exchangeable parallel tuples of variables inside commutative * or + expressions (e.g. MIRT-NC)
sym_detect_exchangeable_tuples <- function(meta, unknown) {
  groups <- list()
  chains <- list()
  for (m in Filter(\(m) m$observed, meta)) for (x in dsl_calls(m$line)) {
    op <- if (is.name(x[[1L]])) as.character(x[[1L]]) else ""
    if (op %in% c("*", "+") && length(x) == 3L) chains[[length(chains) + 1L]] <- sym_flatten_op(x, op)
  }
  for (terms in chains) {
    vars <- lapply(terms, \(t) intersect(all.vars(t), unknown))
    vars <- lapply(vars, setdiff, Reduce(intersect, vars))
    # The same term with other variables in the same places
    skeleton <- mapply(\(t, v) deparse1(do.call(substitute, list(t, stats::setNames(lapply(sprintf("..slot%d", seq_along(v)), as.name), v)))),
      terms, vars)
    for (same in split(vars, skeleton)) {
      all_v <- unlist(same)
      if (length(same) < 2L || length(all_v) == 0L || anyDuplicated(all_v)) next
      slots <- lapply(seq_along(same[[1L]]), \(s) vapply(same, `[`, "", s))
      if (!all(vapply(slots, \(v) length(unique(lapply(meta[v], `[[`, "dims"))) == 1L, NA))) next
      groups[[paste(sort(all_v), collapse = ",")]] <- list(type = "permute", K = length(same), latent = NULL,
        members = lapply(slots, \(v) list(var = paste(v, collapse = "/"), vars = unname(v), kind = "var_tuple", axis = "tuple", dims = meta[[v[1L]]]$dims)))
    }
  }
  unname(groups)
}

# ---- Propose 2: rotation of two matrices ----

# Two continuous matrices with the same number of columns that one observed line reads
sym_detect_procrustes <- function(meta, unknown) {
  mats <- Filter(\(v) length(meta[[v]]$dims) == 2L && meta[[v]]$dims[2L] >= 2L && !dist_is_discrete(meta[[v]]$dist), unknown)
  lines <- lapply(Filter(\(m) m$observed, meta), \(m) all.vars(m$line))
  groups <- list()
  for (a in mats) for (b in mats[seq_along(mats) > match(a, mats)]) {
    D <- meta[[a]]$dims[2L]
    if (meta[[b]]$dims[2L] != D || !any(vapply(lines, \(l) all(c(a, b) %in% l), NA))) next
    # The latents are the integrated ones, or the ones with more rows
    pair <- c(a, b)
    pair <- pair[order(vapply(meta[pair], `[[`, NA, "integrated"), vapply(meta[pair], \(m) m$dims[1L], 1L))]
    groups[[length(groups) + 1L]] <- list(type = "procrustes", D = D, anchors = pair[1L], latents = pair[2L],
      dims_anchors = meta[[pair[1L]]]$dims, dims_latents = meta[[pair[2L]]]$dims)
  }
  groups
}

# ---- Propose 3: signs of factors ----

# The terms of an expression after it is multiplied out, each as the list of its factors. A factor is a reference, or `.`
# for anything else (a power, a function)
sym_terms <- function(e) {
  if (is.null(e) || sym_is_empty(e)) return(list())
  o <- origin_new()
  ref <- list()
  p <- tryCatch(inv_poly(o, e, \(r) {
    i <- origin_symbol(o, deparse1(r), "par")
    ref[[as.character(i)]] <<- r
    origin_one(o, i)
  }), error = \(err) numeric())
  lapply(names(p), \(k) {
    q <- origin_parts(o, k)
    Map(\(i, power) if (power == 1) ref[[as.character(i)]] %||% quote(.) else quote(.), q$i, q$e)
  })
}

# Determine which elements of a loading variable `L` correspond to a factor occurrence in a multiplicative term
sym_loading_elements <- function(L_expr, L_meta, fac_expr, other_factors, g) {
  dims <- L_meta$dims
  n_el <- L_meta$n_el
  # Case 1: 2D loading matrix L[item, d]
  if (length(dims) == 2L && is.call(L_expr) && identical(L_expr[[1L]], as.name("["))) {
    ix <- as.list(L_expr)[-(1:2)]
    if (length(ix) == 2L && is.numeric(ix[[2L]])) {
      d <- as.integer(ix[[2L]])
      if (d >= 1L && d <= dims[2L]) {
        return(seq_len(dims[1L]) + (d - 1L) * dims[1L])
      }
    }
  }
  # Case 2: 1D loading vector L[item] with the factor column of the row, eta[person, f[item]] or eta[person, f]
  if (length(dims) == 1L && is.call(L_expr) && is.call(fac_expr) && length(L_expr) == 3L && length(fac_expr) == 4L) {
    el <- sym_eval(L_expr[[3L]], g)
    col <- sym_eval(fac_expr[[4L]], g)
    if (is.numeric(el) && is.numeric(col) && length(el) == length(col) && !anyDuplicated(unique(cbind(el, col))[, 1L])) {
      return(list(by_factor = as.integer(col[match(seq_len(n_el), el)])))
    }
  }
  # Case 3: 1D loading vector L[item] multiplied by a data indicator (e.g. i1 * e1[person] in SEM)
  if (length(dims) == 1L && is.call(L_expr) && identical(L_expr[[1L]], as.name("["))) {
    l_ix <- as.list(L_expr)[-(1:2)]
    if (length(l_ix) == 1L && is.name(l_ix[[1L]])) {
      item_vec <- sym_eval(l_ix[[1L]], g)
      if (is.numeric(item_vec) && length(other_factors) > 0L) {
        for (of in other_factors) {
          ind <- sym_eval(of, g)
          if (is.numeric(ind) && length(ind) == length(item_vec) && any(ind == 0) && any(ind != 0)) {
            return(sort(unique(as.integer(item_vec[ind != 0]))))
          }
        }
      }
    }
  }
  seq_len(n_el)
}

# A difference z <- theta[...] - b[...] that only an even function reads (GGUM): both can change their sign
sym_detect_unfolding <- function(meta, unknown) {
  factors <- list()
  for (dn in Filter(\(m) !m$stoch, meta)) {
    e <- dn$rhs
    if (!is.call(e) || !identical(e[[1L]], as.name("-")) || length(e) != 3L) next
    pair <- c(sym_ref(e[[2L]]), sym_ref(e[[3L]]))
    if (!all(pair %in% unknown) || pair[1L] == pair[2L] || any(lengths(lapply(meta[pair], `[[`, "dims")) != 1L)) next
    pair <- pair[order(vapply(meta[pair], `[[`, NA, "integrated"), vapply(meta[pair], `[[`, 1, "n_el"))]
    part <- \(v) list(list(var = v, dims = meta[[v]]$dims, elem_idx = seq_len(meta[[v]]$n_el)))
    factors[[length(factors) + 1L]] <- list(id = pair[2L], latents = part(pair[2L]), loadings = part(pair[1L]))
  }
  factors
}

sym_detect_sign <- function(g, meta, unknown) {
  # Paths between latent variables: to ~ normal(coef * from + ..., sd)
  paths <- list()
  for (to in unknown) for (fs in sym_terms(meta[[to]]$args$mu)) {
    vs <- intersect(unlist(lapply(fs, all.vars)), unknown)
    one <- vapply(meta[vs], \(m) m$n_el == 1L, NA)
    if (length(vs) == 2L && sum(one) == 1L && identical(meta[[vs[!one]]]$dims, meta[[to]]$dims)) {
      paths[[length(paths) + 1L]] <- list(var = vs[one], dims = meta[[vs[one]]]$dims, from = vs[!one], to = to)
    }
  }
  in_path <- unlist(lapply(paths, `[`, c("from", "to")))

  # Products of two variables in the lines of the data: a factor and its loadings. Factors are keyed "v" or "v:column"
  factors <- list()
  add <- function(key, lat, lat_idx, load, load_idx) {
    f <- factors[[key]] %||% list(id = key, latents = list(list(var = lat, dims = meta[[lat]]$dims, elem_idx = lat_idx)), loadings = list())
    old <- f$loadings[[load]]$elem_idx
    f$loadings[[load]] <- list(var = load, dims = meta[[load]]$dims, elem_idx = sort(unique(as.integer(c(old, load_idx)))))
    factors[[key]] <<- f
  }
  for (om in Filter(\(m) m$observed, meta)) {
    a <- om$args
    line <- om$inline(a$mu %||% a$logit %||% a$probit %||% a$eta %||% a$log %||% a$p)
    same_dim <- list()
    for (fs in sym_terms(line)) {
      refs <- vapply(fs, sym_ref, "")
      at <- which(refs %in% unknown)
      if (length(at) != 2L || refs[at[1L]] == refs[at[2L]]) next
      v <- refs[at]
      # The factor is integrated or on a path, or has more rows than its loadings
      rank <- 1e9 * vapply(v, \(u) meta[[u]]$integrated || u %in% in_path, NA) + vapply(meta[v], \(m) m$dims[1L], 1L)
      if (rank[1L] == rank[2L]) {
        same_dim[[length(same_dim) + 1L]] <- v
        next
      }
      at <- at[order(rank)]
      load <- refs[at[1L]]
      lat <- refs[at[2L]]
      el <- sym_loading_elements(fs[[at[1L]]], meta[[load]], fs[[at[2L]]], fs[!refs %in% unknown], g)
      if (length(meta[[lat]]$dims) == 1L) {
        add(lat, lat, seq_len(meta[[lat]]$n_el), load, el)
      } else if (length(meta[[lat]]$dims) == 2L && is.call(fs[[at[2L]]]) && length(fs[[at[2L]]]) == 4L) {
        n <- meta[[lat]]$dims[1L]
        cols <- if (is.numeric(fs[[at[2L]]][[4L]])) fs[[at[2L]]][[4L]] else if (is.list(el)) unique(el$by_factor)
        for (k in cols) add(paste0(lat, ":", k), lat, seq_len(n) + (k - 1L) * n, load, if (is.list(el)) which(el$by_factor == k) else el)
      }
    }
    # a[item] * (theta[person] - b[item]) also has a[item] * b[item]: b changes its sign with a
    for (v in same_dim) for (key in names(factors)) {
      partner <- setdiff(v, names(factors[[key]]$loadings))
      if (length(partner) == 1L) add(key, NULL, NULL, partner, seq_len(meta[[partner]]$n_el))
    }
  }
  factors <- c(unname(factors), sym_detect_unfolding(meta, setdiff(unknown, names(factors))))
  if (length(factors) == 0L) return(list())

  # Covariance matrices of the factors
  covs <- list()
  for (lv in unique(vapply(factors, \(f) f$latents[[1L]]$var, ""))) {
    cv <- sym_ref(meta[[lv]]$args$cov %||% meta[[lv]]$args$prec)
    if (cv %in% unknown) covs[[cv]] <- list(var = cv, dims = meta[[cv]]$dims, ids = paste0(lv, ":", seq_len(meta[[lv]]$dims[2L])))
  }
  list(list(type = "sign", factors = factors, bilinear = paths, cov_mats = unname(covs)))
}

#' Detect exact posterior symmetries of a `jaba_graph`
#'
#' A symmetry is a rewrite of the unknown variables under which the log joint
#' density of the graph stays the same. `graph_symmetries()` proposes rewrites
#' from the lines of the model, simplifies the rewritten lines, and keeps the
#' rewrites that give the lines of the model back:
#'
#' * `"permute"`: the labels of a discrete class, and exchangeable parallel
#'   components (e.g., non-compensatory MIRT).
#' * `"procrustes"`: an orthogonal rotation or reflection of two matrices (EFA
#'   loadings and factors, positions in a latent space model).
#' * `"sign"`: the sign of a factor with its loadings, path coefficients and
#'   covariances.
#'
#' No value of an unknown is tried. A symmetry that the simplification cannot
#' show is not reported.
#'
#' @param g A `jaba_graph` object created by [jaba_graph()].
#' @return An object of class `jaba_symmetries` (a list of symmetry group descriptors).
#' @seealso [align_draws()]
#' @export
graph_symmetries <- function(g) {
  if (!inherits(g, "jaba_graph")) {
    stop("graph_symmetries: `g` must be a `jaba_graph` object", call. = FALSE)
  }
  # Index columns with names are read as numbers, as the engines read them
  g$data <- graph_data(g)
  meta <- sym_node_meta(g)
  unknown <- names(Filter(\(m) m$stoch && !m$observed, meta))
  lines <- inv_lines(g)
  keep <- \(groups) sym_keep(groups, g, lines, unknown)

  found <- c(sym_order_groups(g, keep(sym_detect_permute(g, meta, unknown))), keep(sym_detect_procrustes(meta, unknown)))
  covered <- unlist(lapply(found, \(gr) c(gr$anchors, gr$latents, lapply(gr$members, \(m) m$vars %||% m$var))))
  structure(c(found, keep(sym_detect_sign(g, meta, setdiff(unknown, covered)))), class = "jaba_symmetries")
}

#' @param x A `jaba_symmetries` object from [graph_symmetries()].
#' @param ... Not used.
#' @rdname graph_symmetries
#' @export
print.jaba_symmetries <- function(x, ...) {
  if (length(x) == 0L) {
    cat("jaba symmetries: none detected\n")
    return(invisible(x))
  }
  cat(sprintf("jaba symmetries: %d group%s detected\n", length(x), if (length(x) == 1L) "" else "s"))
  for (i in seq_along(x)) {
    gr <- x[[i]]
    if (identical(gr$type, "permute")) {
      mems <- vapply(gr$members, function(m) {
        if (identical(m$kind, "var_tuple")) {
          sprintf("(%s)", paste(m$vars, collapse = ", "))
        } else if (identical(m$kind, "axis")) {
          sprintf("%s[axis %d]", m$var, m$axis)
        } else {
          sprintf("%s[%s]", m$var, m$kind)
        }
      }, character(1))
      cat(sprintf("  %d. permute (K = %d): %s\n", i, gr$K, paste(mems, collapse = ", ")))
    } else if (identical(gr$type, "procrustes")) {
      cat(sprintf("  %d. procrustes (D = %d): anchors = %s, latents = %s\n", i, gr$D, gr$anchors, gr$latents))
    } else if (identical(gr$type, "sign")) {
      fids <- vapply(gr$factors, `[[`, character(1), "id")
      extra <- character()
      if (length(gr$bilinear) > 0L) extra <- c(extra, paste0("paths = ", paste(vapply(gr$bilinear, `[[`, "", "var"), collapse = "/")))
      if (length(gr$cov_mats) > 0L) extra <- c(extra, paste0("cov = ", paste(vapply(gr$cov_mats, `[[`, "", "var"), collapse = "/")))
      cat(sprintf("  %d. sign (%d factor%s): %s%s\n", i, length(fids), if (length(fids) == 1L) "" else "s",
        paste(fids, collapse = ", "), if (length(extra) > 0L) paste0(" [", paste(extra, collapse = "; "), "]") else ""))
    }
  }
  invisible(x)
}

# ---- Exact O(K^3) Hungarian Linear Sum Assignment Solver ----

# Solves min_{p in S_K} sum_{i=1}^K cost[i, p[i]] using shortest augmenting paths (Jonker-Volgenant).
# Returns integer vector p of length K where row i is matched to column p[i].
solve_lsap_min <- function(cost) {
  cost <- as.matrix(cost)
  K <- nrow(cost)
  if (K == 0L) return(integer(0))
  if (K == 1L) return(1L)
  if (K == 2L) {
    return(if (cost[1L, 1L] + cost[2L, 2L] <= cost[1L, 2L] + cost[2L, 1L]) c(1L, 2L) else c(2L, 1L))
  }
  u <- numeric(K + 1L)
  v <- numeric(K + 1L)
  p <- integer(K + 1L)
  way <- integer(K + 1L)
  for (i in seq_len(K)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, K + 1L)
    used <- logical(K + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 1L
      for (j in 2L:(K + 1L)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(K + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  ans <- integer(K)
  for (j in seq_len(K)) ans[p[j + 1L]] <- j
  ans
}

# ---- Column Locator for Parameter Draws ----

# Maps a parameter `var` with shape `dims` to column indices in `cnames` (R column-major order).
# Supports: scalar `v`, linear `v[1]..v[n]` (jaba.rcpp::gibbs), multi-index `v[i,j]` / `v[i, j]` (Stan/RTMB/IR),
# and coordinate-labeled `v[item01,1]`. Returns NULL if variable is absent or incomplete.
sym_find_var_cols <- function(cnames, var, dims) {
  if (is.null(cnames) || length(cnames) == 0L) return(NULL)
  n <- as.integer(prod(dims))
  if (n == 1L) {
    hit <- match(var, cnames)
    if (is.na(hit)) hit <- match(paste0(var, "[1]"), cnames)
    return(if (is.na(hit)) NULL else as.integer(hit))
  }
  # 1. Exact linear indexing v[1]..v[n]
  lin <- sprintf("%s[%d]", var, seq_len(n))
  hit <- match(lin, cnames)
  if (!anyNA(hit)) return(as.integer(hit))

  # 2. Multi-index v[i,j] or v[i, j]
  if (length(dims) > 1L) {
    sub <- arrayInd(seq_len(n), dims)
    m_nospace <- sprintf("%s[%s]", var, apply(sub, 1L, paste, collapse = ","))
    hit <- match(m_nospace, cnames)
    if (!anyNA(hit)) return(as.integer(hit))
    m_space <- sprintf("%s[%s]", var, apply(sub, 1L, paste, collapse = ", "))
    hit <- match(m_space, cnames)
    if (!anyNA(hit)) return(as.integer(hit))
  }

  # 3. Coordinate-labeled columns matching ^var\[...\] in exact column-major order
  esc <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", var)
  idx <- grep(paste0("^", esc, "\\["), cnames)
  if (length(idx) == n) return(as.integer(idx))

  NULL
}

# Pick an actual draw index from chain 1 (or highest log_post) as an un-smeared reference anchor
sym_pick_ref_draw <- function(mat, idx1, log_post = NULL) {
  if (!is.null(log_post)) {
    lp <- as.numeric(log_post)
    if (length(lp) == nrow(mat) && any(is.finite(lp))) {
      lp[!is.finite(lp)] <- -Inf
      return(which.max(lp))
    }
  }
  sub <- mat[idx1, , drop = FALSE]
  if (nrow(sub) == 1L) return(idx1[1L])
  # Subsample at most 200 draws from chain 1 for fast medoid selection
  pick <- if (nrow(sub) > 200L) unique(round(seq(1, nrow(sub), length.out = 200L))) else seq_len(nrow(sub))
  sp <- sub[pick, , drop = FALSE]
  med <- apply(sp, 2L, stats::median, na.rm = TRUE)
  if (sum(med^2) > 1e-10) {
    d2 <- rowSums(sweep(sp, 2L, med, `-`)^2)
    return(idx1[pick[which.min(d2)]])
  }
  # Fallback if median is near zero (e.g. symmetric 50/50 within-chain switches): pick largest norm draw
  n2 <- rowSums(sp^2)
  idx1[pick[which.max(n2)]]
}

# ---- Rewrite: apply a transformation to draws ----

# Columns of a class member as a matrix with one column per class; NULL when the draws do not have it
sym_class_cols <- function(cnames, m) {
  cols <- lapply(m$vars %||% m$var, \(v) sym_find_var_cols(cnames, v, m$dims))
  if (any(vapply(cols, is.null, NA))) return(NULL)
  if (m$kind == "var_tuple") return(do.call(cbind, cols))
  matrix(aperm(array(cols[[1L]], m$dims), c(setdiff(seq_along(m$dims), m$axis), m$axis)), ncol = m$dims[m$axis])
}

# Columns of the parts (var, dims, elem_idx) of a factor
sym_part_cols <- function(cnames, parts) {
  unlist(lapply(parts, \(p) sym_find_var_cols(cnames, p$var, p$dims)[p$elem_idx]))
}

# how, one entry per row of draws: permute, a matrix whose row s says which label every class gets;
# procrustes, a list of orthogonal matrices; sign, a matrix with one column of 1 or -1 per factor
sym_move <- function(draws, group, how) {
  cnames <- colnames(draws)
  if (group$type == "permute") {
    rows <- which(rowSums(how != col(how)) > 0L)
    for (m in group$members) {
      if (m$kind %in% c("axis", "var_tuple")) {
        cols <- sym_class_cols(cnames, m)
        for (s in if (!is.null(cols)) rows) draws[s, cols[, how[s, ]]] <- draws[s, cols]
        next
      }
      cols <- sym_find_var_cols(cnames, m$var, m$dims)
      for (s in if (!is.null(cols)) rows) {
        x <- draws[s, cols]
        draws[s, cols] <- switch(m$kind, value = how[s, round(x)], negate = -x, 1 - x)
      }
    }
  } else if (group$type == "procrustes") {
    for (cols in list(sym_find_var_cols(cnames, group$anchors, group$dims_anchors), sym_find_var_cols(cnames, group$latents, group$dims_latents))) {
      for (s in if (!is.null(cols)) seq_len(nrow(draws))) draws[s, cols] <- matrix(draws[s, cols], ncol = group$D) %*% how[[s]]
    }
  } else {
    ids <- vapply(group$factors, `[[`, "", "id")
    sign_of <- \(id) if (id %in% ids) how[, match(id, ids)] else 1
    flip <- \(cols, by) if (length(cols) > 0L) draws[, cols] <<- draws[, cols] * by
    for (f in seq_along(ids)) flip(unique(sym_part_cols(cnames, c(group$factors[[f]]$loadings, group$factors[[f]]$latents))), how[, f])
    for (b in group$bilinear) flip(sym_find_var_cols(cnames, b$var, b$dims), sign_of(b$from) * sign_of(b$to))
    for (cm in group$cov_mats) {
      cols <- sym_find_var_cols(cnames, cm$var, cm$dims)
      for (k in seq_along(cols)) flip(cols[k], sign_of(cm$ids[(k - 1L) %% cm$dims[1L] + 1L]) * sign_of(cm$ids[(k - 1L) %/% cm$dims[1L] + 1L]))
      # lkj_corr() builds R from the partial correlations 2 u - 1 of the pairs i > j, row by row; D R D has d_i d_j (2 u - 1)
      pairs <- which(upper.tri(diag(cm$dims[1L])), arr.ind = TRUE)
      cpc <- sym_find_var_cols(cnames, paste0(cm$var, "_cpc"), nrow(pairs))
      for (k in seq_along(cpc)) draws[, cpc[k]] <- 0.5 + (draws[, cpc[k]] - 0.5) * sign_of(cm$ids[pairs[k, 1L]]) * sign_of(cm$ids[pairs[k, 2L]])
    }
  }
  draws
}

# How many chains have another typical transformation than the first
sym_chain_flips <- function(key, chain_id) {
  typical <- vapply(split(key, factor(chain_id, unique(chain_id))), \(k) names(which.max(table(k))), "")
  sum(typical != typical[1L])
}

# ---- Per-Group Alignment Kernels ----

# Align one "permute" group using Stephens (2000) iterative relabeling + exact Hungarian assignment
sym_align_permute <- function(draws, group, chain_id, log_post, max_iter) {
  S <- nrow(draws)
  K <- group$K
  idx1 <- which(chain_id == chain_id[1L])
  has <- Filter(\(m) m$kind %in% c("axis", "var_tuple") && !is.null(sym_class_cols(colnames(draws), m)), group$members)
  if (length(has) == 0L) return(list(draws = draws, n_swapped = 0L, n_chain_flips = 0L))
  # Prefer members of this group alone (critical for nested MLCA where wl/pz is shared with h)
  own <- Filter(\(m) m$exclusive, has)

  # Standardized [S, L, K] blocks for the cost
  blocks <- lapply(if (length(own) > 0L) own else has, \(m) {
    cols <- sym_class_cols(colnames(draws), m)
    arr <- array(draws[, cols], c(S, dim(cols)))
    sc <- stats::sd(arr)
    if (is.finite(sc) && sc >= 1e-6) arr / sc else arr
  })
  X <- array(0, c(S, sum(vapply(blocks, ncol, 1L)), K))
  for (k in seq_len(K)) X[, , k] <- do.call(cbind, lapply(blocks, \(b) matrix(b[, , k], S)))
  at <- \(s) matrix(X[s, , ], ncol = K)
  ref <- at(sym_pick_ref_draw(matrix(X, S), idx1, log_post))

  perm <- matrix(seq_len(K), S, K, byrow = TRUE)
  for (it in seq_len(max_iter)) {
    new <- t(vapply(seq_len(S), \(s) solve_lsap_min(outer(colSums(at(s)^2), colSums(ref^2), `+`) - 2 * crossprod(at(s), ref)), integer(K)))
    if (identical(new, perm)) break
    perm <- new
    ref <- Reduce(`+`, lapply(seq_len(S), \(s) at(s)[, order(perm[s, ]), drop = FALSE])) / S
  }
  key <- apply(perm, 1L, paste, collapse = ",")
  list(draws = sym_move(draws, group, perm), n_swapped = sum(key != paste(seq_len(K), collapse = ",")),
    n_chain_flips = sym_chain_flips(key, chain_id))
}

# Align one "procrustes" group (orthogonal O(D) rotation/reflection)
sym_align_procrustes <- function(draws, group, chain_id, log_post, max_iter) {
  S <- nrow(draws)
  D <- group$D
  idx1 <- which(chain_id == chain_id[1L])
  cols <- sym_find_var_cols(colnames(draws), group$anchors, group$dims_anchors) %||%
    sym_find_var_cols(colnames(draws), group$latents, group$dims_latents)
  if (is.null(cols)) return(list(draws = draws, n_swapped = 0L, n_chain_flips = 0L))

  A <- lapply(seq_len(S), \(s) matrix(draws[s, cols], ncol = D))
  ref <- A[[sym_pick_ref_draw(draws[, cols, drop = FALSE], idx1, log_post)]]
  for (it in seq_len(max(1L, min(as.integer(max_iter), 3L)))) {
    R <- lapply(A, \(a) {
      sv <- svd(crossprod(a, ref))
      sv$u %*% t(sv$v)
    })
    ref <- Reduce(`+`, Map(`%*%`, A, R)) / S
  }

  # Chains whose mean rotation differs from the first
  mean_R <- lapply(split(R, factor(chain_id, unique(chain_id))), \(r) Reduce(`+`, r) / length(r))
  list(draws = sym_move(draws, group, R), n_swapped = sum(vapply(R, \(r) max(abs(r - diag(D))) > 1e-4, NA)),
    n_chain_flips = sum(vapply(mean_R, \(r) sqrt(sum((r - mean_R[[1L]])^2)) > 0.3, NA)))
}

# Align one "sign" group: the sign of every factor from its loadings, or from the factor when these are absent
sym_align_sign <- function(draws, group, chain_id, log_post, max_iter) {
  idx1 <- which(chain_id == chain_id[1L])
  sgn <- vapply(group$factors, \(f) {
    sgn_f <- rep(1, nrow(draws))
    cols <- sym_part_cols(colnames(draws), f$loadings) %||% sym_part_cols(colnames(draws), f$latents)
    if (is.null(cols)) return(sgn_f)
    X <- draws[, cols, drop = FALSE]
    ref <- X[sym_pick_ref_draw(X, idx1, log_post), ]
    for (it in seq_len(max_iter)) {
      new <- ifelse(as.vector(X %*% ref) < 0, -1, 1)
      if (identical(new, sgn_f)) break
      sgn_f <- new
      ref <- colMeans(X * sgn_f)
    }
    sgn_f
  }, numeric(nrow(draws))) |> matrix(nrow(draws))
  list(draws = sym_move(draws, group, sgn), n_swapped = sum(rowSums(sgn < 0) > 0L),
    n_chain_flips = sym_chain_flips(apply(sgn, 1L, paste, collapse = ","), chain_id))
}

#' Align MCMC draws across detected posterior symmetries
#'
#' Resolves exact label-switching (`"permute"`), orthogonal rotation/reflection
#' (`"procrustes"`), and factor sign-flipping (`"sign"`) across draws and chains
#' of a [jaba_graph()] model. Absent or unmonitored parameters are silently
#' skipped while all present members of each symmetry group are aligned
#' synchronously.
#'
#' @param g A `jaba_graph` object from [jaba_graph()].
#' @param draws Either a 2D numeric matrix (`total_draws x P`, chains stacked
#'   sequentially in rows) or a 3D numeric array (`[iter, chain, par]`).
#' @param chains Number of equal-length chains stacked in `draws` (ignored when
#'   `draws` is a 3D array), or an integer vector of length `nrow(draws)` giving
#'   each row's chain index.
#' @param log_post Optional numeric vector of log-posterior values (one per draw)
#'   used to pick the reference draw; when `NULL`, a representative draw from
#'   chain 1 is used.
#' @param max_iter Maximum number of Stephens / Procrustes / sign-alignment
#'   iterations (default `5L`).
#' @param symmetries Optional precomputed [graph_symmetries()] result. When
#'   `NULL`, computed via `graph_symmetries(g)`.
#' @return An object with the same dimensions and dimnames as `draws`, with an
#'   `"alignment"` attribute containing `n_groups`, `groups`, `n_swapped_draws`,
#'   `n_chain_flips`, and a one-line English `summary`.
#' @seealso [graph_symmetries()]
#' @export
align_draws <- function(g, draws, chains = 1L, log_post = NULL, max_iter = 5L, symmetries = NULL) {
  if (!inherits(g, "jaba_graph")) {
    stop("align_draws: `g` must be a `jaba_graph` object", call. = FALSE)
  }
  if (is.null(symmetries)) symmetries <- graph_symmetries(g)
  if (length(symmetries) == 0L) {
    out <- draws
    attr(out, "alignment") <- list(
      n_groups = 0L,
      groups = symmetries,
      n_swapped_draws = 0L,
      n_chain_flips = 0L,
      summary = "no symmetries detected"
    )
    return(out)
  }

  # Normalize 3D [iter, chain, par] or 2D [total_draws, par] input
  is_3d <- length(dim(draws)) == 3L
  orig_dim <- dim(draws)
  orig_dimnames <- dimnames(draws)
  if (is_3d) {
    n_it <- orig_dim[1L]
    n_ch <- orig_dim[2L]
    n_par <- orig_dim[3L]
    mat <- matrix(0, nrow = n_it * n_ch, ncol = n_par)
    for (ch in seq_len(n_ch)) {
      mat[(ch - 1L) * n_it + seq_len(n_it), ] <- draws[, ch, ]
    }
    colnames(mat) <- orig_dimnames[[3L]]
    chain_id <- rep(seq_len(n_ch), each = n_it)
  } else {
    if (!is.matrix(draws) || !is.numeric(draws)) {
      stop("align_draws: `draws` must be a numeric matrix or 3D array [iter, chain, par]", call. = FALSE)
    }
    mat <- draws
    S <- nrow(mat)
    if (length(chains) == 1L) {
      n_ch <- as.integer(chains)
      if (is.na(n_ch) || n_ch < 1L) stop("align_draws: `chains` must be a positive integer", call. = FALSE)
      if (S %% n_ch != 0L) {
        stop(sprintf("align_draws: nrow(draws) (%d) is not divisible by chains (%d)", S, n_ch), call. = FALSE)
      }
      chain_id <- rep(seq_len(n_ch), each = as.integer(S / n_ch))
    } else if (length(chains) == S) {
      chain_id <- as.integer(chains)
    } else {
      stop("align_draws: `chains` must be a single integer or a vector of length nrow(draws)", call. = FALSE)
    }
  }

  max_iter <- max(1L, as.integer(max_iter))
  total_swapped <- 0L
  total_chain_flips <- 0L
  parts <- character()

  for (gr in symmetries) {
    res <- switch(gr$type,
      permute = sym_align_permute(mat, gr, chain_id, log_post, max_iter),
      procrustes = sym_align_procrustes(mat, gr, chain_id, log_post, max_iter),
      sign = sym_align_sign(mat, gr, chain_id, log_post, max_iter),
      list(draws = mat, n_swapped = 0L, n_chain_flips = 0L)
    )
    mat <- res$draws
    total_swapped <- total_swapped + as.integer(res$n_swapped)
    total_chain_flips <- total_chain_flips + as.integer(res$n_chain_flips)
    parts <- c(parts, sprintf("%s (%d draw%s, %d chain flip%s)",
      gr$type, res$n_swapped, if (res$n_swapped == 1L) "" else "s",
      res$n_chain_flips, if (res$n_chain_flips == 1L) "" else "s"))
  }

  if (is_3d) {
    out <- array(0, dim = orig_dim, dimnames = orig_dimnames)
    n_it <- orig_dim[1L]
    n_ch <- orig_dim[2L]
    for (ch in seq_len(n_ch)) {
      out[, ch, ] <- mat[(ch - 1L) * n_it + seq_len(n_it), ]
    }
  } else {
    out <- mat
    dimnames(out) <- orig_dimnames
  }

  summary_str <- sprintf("aligned %d symmetry group%s: %s",
    length(symmetries), if (length(symmetries) == 1L) "" else "s", paste(parts, collapse = "; "))
  attr(out, "alignment") <- list(
    n_groups = length(symmetries),
    groups = symmetries,
    n_swapped_draws = as.integer(total_swapped),
    n_chain_flips = as.integer(total_chain_flips),
    summary = summary_str
  )
  out
}
