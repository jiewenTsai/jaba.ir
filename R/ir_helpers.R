# Extracted pure-IR helpers (zero RTMB / torch dependency)

scc_topo <- function(n, from, to) {
  adj <- split(to, factor(from, levels = seq_len(n)))
  index <- integer(n)
  low <- integer(n)
  on_stack <- logical(n)
  stack <- integer(0)
  counter <- 0L
  comps <- list()
  strong <- function(v) {
    counter <<- counter + 1L
    index[v] <<- counter
    low[v] <<- counter
    stack <<- c(stack, v)
    on_stack[v] <<- TRUE
    for (w in adj[[v]]) {
      if (index[w] == 0L) {
        strong(w)
        low[v] <<- min(low[v], low[w])
      } else if (on_stack[w]) {
        low[v] <<- min(low[v], index[w])
      }
    }
    if (low[v] == index[v]) {
      comp <- integer(0)
      repeat {
        w <- stack[length(stack)]
        stack <<- stack[-length(stack)]
        on_stack[w] <<- FALSE
        comp <- c(comp, w)
        if (w == v) break
      }
      comps[[length(comps) + 1]] <<- comp
    }
  }
  for (v in seq_len(n)) if (index[v] == 0L) strong(v)
  rev(comps)
}

index_col <- function(d, ix) match(ix, colnames(d$grid))

range_length <- function(e) {
  if (!is.call(e)) return(NA_integer_)
  if (identical(e[[1]], as.name(":")) && is.numeric(e[[2]]) && is.numeric(e[[3]])) {
    return(as.integer(e[[3]] - e[[2]] + 1))
  }
  for (k in seq_along(e)[-1]) {
    r <- range_length(e[[k]])
    if (!is.na(r)) return(r)
  }
  NA_integer_
}

marg_setup <- function(ir, z) {
  decls <- ir$decls
  z_gid <- ir_var_rows(ir, z)
  chain <- intersect(ir_stoch_parents(ir, z_gid), z_gid)
  if (length(chain) > 0) {
    to <- z_gid[vapply(z_gid, \(g) any(ir_stoch_parents(ir, g) %in% z_gid), logical(1))][1]
    stop("marginalize: ", ir_row_name(ir, to), " depends on another element of ", z,
      " (a Markov chain); summing over each element separately would be wrong, and chains (the forward ",
      "algorithm) are not supported yet", call. = FALSE)
  }
  z_decl <- unique(ir$row_decl[z_gid])
  if (length(z_decl) != 1) stop("marginalize: ", z, " must come from a single declaration")
  dz <- decls[[z_decl]]
  multi <- identical(dz$dist, "dbern")
  if (!multi && !dz$dist %in% c("dcat", "dcatlogit")) {
    stop("marginalize: ", z, " must be dcat() or dcatlogit() (one class per unit) or dbern() (several binary ",
      "attributes per unit)")
  }
  z_row <- z_gid - ir$gid0[z_decl]
  n_gid <- ir_n_rows(ir)
  label <- rep(NA_integer_, n_gid)
  state_tab <- NULL
  attr_of <- NULL
  if (multi) {
    tgt <- dz$lhs
    one_attr <- is.call(tgt) && is.name(tgt[[3]]) &&
      (length(tgt) == 3 || (length(tgt) == 4 && is.numeric(tgt[[4]]) && tgt[[4]] == 1))
    if (!one_attr && (!is.call(tgt) || length(tgt) != 4 || !is.name(tgt[[3]]) || !is.name(tgt[[4]]))) {
      stop("marginalize: write the attributes as ", z, "[i, k] ~ dbern(...), unit first and attribute second")
    }
    um <- dz$grid[z_row, , drop = FALSE]
    unit_val <- um[, index_col(dz, as.character(tgt[[3]]))]
    attr_of <- if (one_attr) rep(1L, length(unit_val)) else as.integer(um[, index_col(dz, as.character(tgt[[4]]))])
    n_attr <- length(unique(attr_of))
    if (any(table(unit_val) != n_attr) || n_attr > 12) {
      stop("marginalize: every unit needs the same attributes ", z, "[i, 1:K] (K <= 12)")
    }
    if (!identical(sort(unique(attr_of)), seq_len(n_attr))) {
      stop("marginalize: the attribute index of ", z, "[i, k] must run over 1:K")
    }
    label[z_gid] <- match(unit_val, unique(unit_val))
    state_tab <- as.matrix(expand.grid(rep(list(0:1), n_attr)))
    dimnames(state_tab) <- NULL
    n_class <- nrow(state_tab)
  } else {
    par_env <- if (exists("vec_fun")) list2env(vec_fun, parent = baseenv()) else baseenv()
    env <- list2env(c(ir$inputs, ir$values), parent = par_env)
    prob <- as.list(dz$rhs)[[if (identical(dz$dist, "dcatlogit")) "z" else "prob"]]
    n_class <- tryCatch(length(eval(prob, as.list(as.data.frame(dz$grid)[z_row[1], , drop = FALSE]), env)),
      error = function(e) range_length(prob))
    if (is.na(n_class) || n_class < 2) stop("marginalize: cannot tell the number of classes of ", z)
    label[z_gid] <- seq_along(z_gid)
  }
  child <- ir_adjacency(ir, "down")
  frontier <- z_gid
  while (length(frontier) > 0) {
    to <- unlist(child[frontier], use.names = FALSE)
    from <- rep(frontier, lengths(child[frontier]))
    la <- label[from]
    n_lab <- tapply(la, to, \(x) length(unique(x)))
    clash <- c(to[!is.na(label[to]) & label[to] != la], as.integer(names(n_lab)[n_lab > 1]))
    if (length(clash) > 0) {
      stop("marginalize: node ", ir_row_name(ir, clash[1]), " depends on more than one ", z, "[i]")
    }
    new <- is.na(label[to])
    label[to[new]] <- la[new]
    fresh <- unique(to[new])
    frontier <- fresh[!ir$row_stoch[fresh]]
  }
  labeled <- which(!is.na(label))
  block_decl <- setdiff(unique(ir$row_decl[labeled]), z_decl)
  for (k in block_decl) {
    d <- decls[[k]]
    if (d$type == "stoch" && anyNA(label[ir_decl_rows(ir, k)])) {
      stop("marginalize: declaration mixes rows with and without ", z, ": ", deparse(d$code)[1])
    }
  }
  list(z = z, z_decl = z_decl, z_gid = z_gid, n_class = n_class, n_grp = length(unique(label[z_gid])),
    label = label, block_decl = block_decl, multi = multi, state_tab = state_tab, attr_of = attr_of)
}

check_layers <- function(ir, data, fixed, random, sr, marginalize, log_par, pd_par) {
  var_names <- names(ir$vars)
  layers <- list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par,
    pd_par = pd_par)
  for (lay in names(layers)) {
    bad <- setdiff(layers[[lay]], var_names)
    if (length(bad) > 0) {
      stop(sprintf("jaba: `%s` names %s, which is not a variable of the BUGS code. Variables: %s",
        lay, paste(bad, collapse = ", "), paste(sort(setdiff(var_names, names(data))), collapse = ", ")),
        call. = FALSE)
    }
  }
  obs_marg <- intersect(marginalize, names(data))
  full_marg <- obs_marg[vapply(obs_marg, \(v) !anyNA(data[[v]]), logical(1))]
  if (length(full_marg) > 0) {
    stop(sprintf(paste0("jaba: `marginalize` variable %s is fully observed in `data`, so there is nothing to sum ",
      "over; remove it from `marginalize`"), paste(full_marg, collapse = ", ")), call. = FALSE)
  }
  main <- layers[c("fixed", "random", "sr", "marginalize")]
  for (a in 1:3) {
    for (b in (a + 1):4) {
      both <- intersect(main[[a]], main[[b]])
      if (length(both) > 0) {
        stop(sprintf("jaba: %s is in both `%s` and `%s`; put each variable in one layer",
          paste(both, collapse = ", "), names(main)[a], names(main)[b]), call. = FALSE)
      }
    }
  }
  for (lay in c("log_par", "pd_par")) {
    outside <- setdiff(layers[[lay]], fixed)
    if (length(outside) > 0) {
      stop(sprintf("jaba: `%s` must be a subset of `fixed`; %s is not in `fixed`", lay,
        paste(outside, collapse = ", ")), call. = FALSE)
    }
  }
  both_tr <- intersect(log_par, pd_par)
  if (length(both_tr) > 0) stop("jaba: ", paste(both_tr, collapse = ", "), " is in both `log_par` and `pd_par`",
    call. = FALSE)
  placed <- unlist(main)
  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  stoch_vars <- unique(target_of[unique(ir$row_decl[ir$row_stoch & !ir$row_obs])])
  loose <- setdiff(stoch_vars, c(placed, names(data)))
  role <- ir_row_role(ir)
  affects_data <- vapply(loose, \(v) any(role[ir_latent_rows(ir, v)] == "latent"), logical(1))
  loose <- loose[affects_data]
  if (length(loose) > 0) {
    stop(sprintf(paste0("jaba: %s has a prior in the BUGS code but is in no layer, so it would be held ",
      "at its inits value. Put it in `fixed`, `random`, `sr` or `marginalize`, or pass it in `constants` ",
      "if it is meant to be known"), paste(loose, collapse = ", ")), call. = FALSE)
  }
  rhs_only <- ir_undefined_reads(ir)
  rhs_var <- sub("\\[.*$", "", rhs_only)
  half <- rhs_only[rhs_var %in% intersect(placed, stoch_vars)]
  if (length(half) > 0) {
    stop(sprintf(paste0("jaba: %s %s used in the model but %s no prior, while other elements of %s do. ",
      "Without a prior it would be held at its inits value. Give every element a prior (for example in a loop), ",
      "or pass the known elements as data"), paste(utils::head(half, 5), collapse = ", "),
      if (length(half) > 1) "are" else "is", if (length(half) > 1) "have" else "has",
      paste(unique(sub("\\[.*$", "", half)), collapse = ", ")), call. = FALSE)
  }
  determ_vars <- unique(target_of[unique(ir$row_decl[!ir$row_stoch])])
  half_d <- rhs_only[rhs_var %in% setdiff(determ_vars, c(names(data), placed))]
  if (length(half_d) > 0) {
    stop(sprintf(paste0("jaba: %s %s used in the model but never defined, while other elements of %s are ",
      "defined with <-. Undefined elements would be 0. Define every element that is used (for example in a ",
      "loop), or pass the known elements as data"), paste(utils::head(half_d, 5), collapse = ", "),
      if (length(half_d) > 1) "are" else "is", paste(unique(sub("\\[.*$", "", half_d)), collapse = ", ")),
      call. = FALSE)
  }
  invisible(TRUE)
}

check_missing <- function(ir, data, layer_vars) {
  for (nm in setdiff(names(data), layer_vars)) {
    x <- data[[nm]]
    if (!is.numeric(x) || !anyNA(x)) next
    if (is.null(ir$vars[[nm]])) next
    d <- ir$def[[nm]]
    rows <- if (is.null(d)) integer() else sort(unique(d[!is.na(d)]))
    stoch_rows <- rows[ir$row_stoch[rows]]
    if (length(stoch_rows) == 0) {
      stop("jaba: data `", nm, "` has missing values but is not modeled (no `", nm, " ~ ...` declaration). ",
        "Model it, or remove the rows with missing values.", call. = FALSE)
    }
    obs <- ir$observed[[nm]]
    elems <- split(seq_along(d), factor(d, levels = stoch_rows))
    part <- stoch_rows[vapply(elems, \(e) length(e) > 1 && any(obs[e]) && !all(obs[e]), logical(1))]
    if (length(part) > 0) {
      stop("jaba: multivariate data node ", ir_row_name(ir, part[1]), " is partly missing; this is not supported. ",
        "Write the rows as conditional univariate declarations, or remove them.", call. = FALSE)
    }
    na_rows <- stoch_rows[!ir$row_obs[stoch_rows]]
    if (length(na_rows) == 0) next
    deps <- ir_dependents(ir, na_rows, self = FALSE, stoch_only = TRUE)
    dep_dist <- vapply(ir$decls[ir$row_decl[deps]], \(dd) dd$dist, character(1))
    deps <- deps[dep_dist != "dinterval"]
    if (length(deps) > 0) {
      stop("jaba: missing values of `", nm, "` (for example ", ir_row_name(ir, na_rows[1]), ") affect other nodes (",
        ir_row_name(ir, deps[1]), "). Put `", nm, "` in `random` or `sr` so its missing elements are integrated out, ",
        "or remove the rows.", call. = FALSE)
    }
  }
  invisible(TRUE)
}
