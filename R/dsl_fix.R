# fix(): do the fixed elements count as data for the unknowns in the prior? (decision 2, 2026-12-25)
#
# x ~ dist(...) |> fix(v) is translated to
#   for (i in 1:M) x[x_free_a1[i]] ~ dist(...)      only free elements have prior rows; the arguments use the index of
#                                                   each element itself
#   for (i in 1:F) x[x_fix_a1[i]] <- x_fix_val[i]   fixed elements are constants, rows that read them are as before
# This is the default: the density of the fixed elements is not in the joint density. fix(v, as_data = TRUE) adds one
# more statement, in which the fixed values are observed values of the same prior:
#   for (i in 1:F) x_fixed[i] ~ dist(...)           arguments are those of the fixed element itself (mu[x_fix_a1[i]])
# The engine sees constants, prior rows and observed rows; it need not work out which rows to skip, and there are no
# elements that are "estimated but do not move".
# Which elements are fixed, whether they count, and which unknowns the prior has are recorded in $held, and the engine
# prints one line from it

# fix(dist, values, as_data = ): one values, and as_data accepts only TRUE or FALSE
dsl_parse_fix <- function(rhs, name) {
  args <- as.list(rhs)[-(1:2)]
  nm <- names(args) %||% rep("", length(args))
  flag <- which(nm == "as_data")
  rest <- which(nm != "as_data")
  if (length(flag) > 1L || length(rest) != 1L || nzchar(nm[rest])) {
    stop(sprintf("jaba_model: write `%s ~ dist(...) |> fix(values)`, NA for the elements to estimate, or `|> fix(values, as_data = TRUE)`",
      name), call. = FALSE)
  }
  as_data <- if (length(flag) == 1L) args[[flag]] else FALSE
  if (!isTRUE(as_data) && !isFALSE(as_data)) {
    stop(sprintf(paste0("jaba_model: fix(as_data = ) for `%s` must be TRUE (the fixed values count as data for the parameters ",
      "of the prior) or FALSE (they do not; the default)"), name), call. = FALSE)
  }
  list(values = args[[rest]], as_data = as_data)
}

# The values of fix(): numbers of the same length and shape as the variable, NA for the free elements
dsl_fix_values <- function(s, dims, ctx) {
  vals <- dsl_eval(s$fix, ctx, paste0("fix() of `", s$name, "`"))
  if (!is.null(dim(vals)) && !identical(as.integer(dim(vals)), as.integer(dims))) {
    stop(sprintf("jaba_model: fix() for `%s` has dimensions %s, expected %s",
      s$name, paste(dim(vals), collapse = " x "), paste(dims, collapse = " x ")), call. = FALSE)
  }
  n_el <- prod(dims)
  if (length(vals) == 1L) vals <- rep(vals, n_el)
  if (length(vals) != n_el) {
    stop(sprintf("jaba_model: fix() for `%s` needs %d values (NA for the ones to estimate)", s$name, n_el), call. = FALSE)
  }
  vals <- as.vector(vals)
  if (!is.numeric(vals) && !all(is.na(vals))) {
    stop(sprintf("jaba_model: fix() for `%s` must be numbers, with NA for the elements to estimate", s$name), call. = FALSE)
  }
  as.numeric(vals)
}

# The indices of the elements pos of variable name (one per axis): a number for one element; for several, the constant
# vectors name_<prefix>_a1[loop_v], ...
dsl_pos_index <- function(name, prefix, pos, dims, ctx, loop_v) {
  at <- arrayInd(pos, dims)
  if (length(pos) == 1L) return(lapply(seq_along(dims), \(a) as.integer(at[1L, a])))
  lapply(seq_along(dims), \(a) {
    cn <- dsl_new_name(ctx, paste0(name, "_", prefix, "_a", a))
    ctx$constants[[cn]] <- as.integer(at[, a])
    ctx$dims[[cn]] <- length(pos)
    call("[", as.name(cn), loop_v)
  })
}

# Write the fixed elements as constants, with the values in <name>_fix_val (the IR recognizes fixed elements by this
# name, see ir_find_held()).
# When the whole variable is fixed, the loop variables are used directly as indices
dsl_fixed_values_stmt <- function(name, vals, dims, ctx, iv) {
  x <- as.name(name)
  pos <- which(!is.na(vals))
  fv <- dsl_new_name(ctx, paste0(name, "_fix_val"))
  if (length(pos) == 1L) {
    ctx$constants[[fv]] <- as.numeric(vals[pos])
    ctx$dims[[fv]] <- 1L
    if (length(vals) == 1L) return(call("<-", x, as.name(fv)))
    return(call("<-", as.call(c(list(as.name("["), x), dsl_pos_index(name, "fix", pos, dims, ctx, iv$i))), as.name(fv)))
  }
  if (length(pos) == length(vals)) {
    idx <- list(iv$i, iv$j, iv$k)[seq_along(dims)]
    ctx$constants[[fv]] <- if (length(dims) == 1L) vals else array(vals, dim = dims)
    ctx$dims[[fv]] <- as.integer(dims)
    st <- call("<-", as.call(c(list(as.name("["), x), idx)), as.call(c(list(as.name("["), as.name(fv)), idx)))
    for (a in rev(seq_along(dims))) st <- dsl_loop(st, idx[[a]], dims[a])
    return(st)
  }
  ctx$constants[[fv]] <- vals[pos]
  ctx$dims[[fv]] <- length(pos)
  lhs <- as.call(c(list(as.name("["), x), dsl_pos_index(name, "fix", pos, dims, ctx, iv$i)))
  dsl_loop(call("<-", lhs, call("[", as.name(fv), iv$i)), iv$i, length(pos))
}

# Strip the outer for loops of a statement: list(stmt, loops = names of the loop variables)
dsl_unloop <- function(st) {
  loops <- character()
  while (is.call(st) && identical(st[[1]], as.name("for"))) {
    loops <- c(loops, as.character(st[[2]]))
    st <- st[[4]]
  }
  list(stmt = st, loops = loops)
}

# Restrict the prior statement st (loops already stripped) to the rows at positions pos of the leading axes: the loop
# variables are replaced by those positions, and the arguments and bounds follow.
# lead: the lengths of the row axes (all axes for a univariate distribution, without the last axis for a vector-valued
# one); axis_of: the loop variable of each axis; rhs: given when the prior is replaced
dsl_rows_at <- function(st, name, prefix, pos, lead, axis_of, ctx, iv, rhs = st[[3]], tail = NULL) {
  if (length(axis_of) == 0L) return(call("~", if (is.null(tail)) st[[2]] else as.call(c(list(as.name("["), as.name(name)), tail)), rhs))
  whole <- length(pos) == prod(lead)
  at <- if (whole) lapply(axis_of, as.name) else dsl_pos_index(name, prefix, pos, lead, ctx, iv$i)
  rhs <- do.call(substitute, list(rhs, stats::setNames(at, axis_of)))
  out <- call("~", as.call(c(list(as.name("["), as.name(name)), at, tail)), rhs)
  if (whole) {
    for (a in rev(seq_along(lead))) out <- dsl_loop(out, at[[a]], lead[a])
    return(out)
  }
  if (length(pos) == 1L) out else dsl_loop(out, iv$i, length(pos))
}

# The observed rows of as_data = TRUE: x_fixed[i] ~ dist(...), row i is the i-th fixed element (for a vector-valued
# distribution the i-th fixed row)
dsl_held_data <- function(st, name, vals, pos, lead, axis_of, ctx, iv, tail = NULL) {
  nm <- dsl_new_name(ctx, paste0(name, "_fixed"))
  ctx$constants[[nm]] <- vals
  ctx$dims[[nm]] <- as.integer(dim(vals) %||% length(vals))
  rhs <- st[[3]]
  if (length(axis_of) > 0L) {
    rhs <- do.call(substitute, list(rhs, stats::setNames(dsl_pos_index(name, "held", pos, lead, ctx, iv$i), axis_of)))
  }
  list(name = nm, code = dsl_loop(call("~", as.call(c(list(as.name("["), as.name(nm), iv$i), tail)), rhs), iv$i, length(pos)))
}

# tie() with fix(as_data = TRUE): which fixed elements count in the prior. One label is one value and counts once, so the
# fixed values must be equal
dsl_held_once <- function(name, vals, tie) {
  pos <- which(!is.na(vals))
  key <- ifelse(is.na(tie[pos]), paste0("F:", pos), paste0("T:", as.character(tie[pos])))
  same <- vapply(split(vals[pos], key), \(v) max(v) - min(v) <= 1e-12 * max(1, abs(v)), logical(1))
  if (!all(same)) {
    stop(sprintf(paste0("jaba_model: tie() label `%s` on `%s` holds different fixed values. With fix(as_data = TRUE) a label ",
      "counts once, so its elements need one value"), sub("^T:", "", names(same)[!same][1L]), name), call. = FALSE)
  }
  pos[!duplicated(key)]
}

# A statement with fixed elements. code: the result of dsl_dist_stmt(), the last one is the prior. Returns
# list(code, data_var)
dsl_fix_stmt <- function(s, code, vals, dims, ctx, iv) {
  n_code <- length(code)
  u <- dsl_unloop(code[[n_code]])
  kind <- dsl_dist_table()[[s$dist]]$out %||% "scalar"
  K <- if (kind == "vector") dims[length(dims)] else if (kind == "scalar") 1L else length(vals)
  lead <- if (kind == "vector") dims[-length(dims)] else if (kind == "scalar") dims else integer()
  free <- matrix(is.na(vals), ncol = K)
  is_held <- !free[, 1L]
  part <- rowSums(free) %in% seq_len(K - 1L)
  if (kind != "scalar") dsl_check_fix_vector(s, matrix(vals, ncol = K), part)
  axis_of <- u$loops
  tail <- switch(kind, vector = list(call(":", 1L, K)), matrix = rep(list(call(":", 1L, dims[1L])), 2L))
  # Free rows: one statement for each pattern of free elements
  key <- apply(free, 1L, \(z) paste(which(z), collapse = ","))
  prior <- lapply(setdiff(unique(key), ""), \(g) {
    rows <- which(key == g)
    f <- which(free[rows[1L], ])
    if (length(f) == K) return(dsl_rows_at(u$stmt, s$name, "free", rows, lead, axis_of, ctx, iv, tail = tail))
    m <- dsl_mvn_margin(s, u$stmt[[3]], f)
    dsl_rows_at(u$stmt, s$name, "free", rows, lead, axis_of, ctx, iv, rhs = m$rhs, tail = list(m$slot))
  })
  data <- if (s$as_data) {
    rows <- which(is_held)
    dsl_held_data(u$stmt, s$name, switch(kind, scalar = vals[rows], vector = matrix(vals, ncol = K)[rows, , drop = FALSE],
      array(vals, dim = c(1L, dims))), rows, lead, axis_of, ctx, iv, tail)
  }
  # The statements before it (the covariance matrix built from sd and corr) serve only the prior rows: not kept when there
  # are no prior rows
  keep <- if (length(prior) > 0L || s$as_data) code[-n_code]
  list(code = c(keep, prior, if (!is.null(data)) list(data$code), list(dsl_fixed_values_stmt(s$name, vals, dims, ctx, iv))),
    data_var = data$name)
}

# Only the elements f are free in a row of multi_normal(): their prior is their own marginal distribution (sub-mean,
# sub-covariance matrix), not the conditional distribution given the fixed values.
# With only one free element it is normal; two or more must be adjacent, because the engines read the mean and the
# covariance matrix with a range a:b
dsl_mvn_margin <- function(s, rhs, f) {
  if (length(f) > 1L && any(diff(f) != 1L)) {
    stop(sprintf(paste0("jaba_model: in fix() for `%s`, a row leaves elements %s free, which are not next to each other. Order the ",
      "dimensions so that the free elements of every row are next to each other"), s$name, paste(f, collapse = " and ")), call. = FALSE)
  }
  if (!is.null(s$args$prec)) {
    stop(sprintf(paste0("jaba_model: fix() holds a part of a row of `%s`. The prior of the free elements needs their covariance matrix, ",
      "so write multi_normal(mu, cov = ) and not prec = "), s$name), call. = FALSE)
  }
  one <- length(f) == 1L
  slot <- if (one) as.integer(f) else call(":", as.integer(f[1L]), as.integer(f[length(f)]))
  mu <- dsl_replace_range_slots(rhs$mean, list(slot))
  cov <- dsl_replace_range_slots(rhs$cov, list(slot, slot))
  list(slot = slot, rhs = if (one) call("dnorm", mean = mu, sd = call("sqrt", cov)) else call("dmnorm", mean = mu, cov = cov))
}

# Multivariate distributions: fixing a whole row (for a matrix, all of it) is always allowed. When only a part is fixed,
# the free elements of multi_normal() have their own marginal distribution; the others do not have one.
# held: the fixed values, one vector per row; part: which rows are fixed only in part
dsl_check_fix_vector <- function(s, held, part) {
  fail <- function(...) stop(sprintf(paste0("jaba_model: ", ...), s$name), call. = FALSE)
  if (any(part)) {
    if (s$dist == "dirichlet") {
      fail("fix() holds a part of a row of `%s`, which is dirichlet(): the row adds up to 1, so the free elements have no prior ",
        "of their own. Fix the whole row, or write the free part as beta() or a smaller dirichlet() times what the fixed elements leave")
    }
    if (s$dist != "multi_normal") {
      fail("fix() holds a part of the matrix `%s`: its elements depend on each other, so the free ones have no prior of their own. ",
        "Fix the whole matrix, or build it from standard deviations and correlations that have their own priors")
    }
    if (s$as_data) {
      fail("fix(as_data = TRUE) holds a part of a row of `%s`. The fixed part would count for the prior and also change the prior of ",
        "the free part. Write the columns one by one, the fixed one first: `u1 ~ normal(m1, s1, dim = N) |> fix(v, as_data = TRUE)`, ",
        "then `u2 ~ normal(m2 + b * (u1 - m1), s2, dim = N)`")
    }
  }
  full <- held[!is.na(held[, 1L]) & !part, , drop = FALSE]
  if (s$dist == "dirichlet" && any(full < 0 | abs(rowSums(full) - 1) > 1e-8)) {
    fail("the fixed rows of `%s` must be probabilities that add up to 1")
  }
  if (s$dist %in% c("wishart", "inv_wishart", "lkj_corr") && nrow(full) > 0L) {
    m <- matrix(full, sqrt(length(full)))
    if (!isTRUE(all.equal(m, t(m))) || inherits(try(chol(m), silent = TRUE), "try-error")) {
      fail("the fixed value of `%s` must be a symmetric positive definite matrix")
    }
    if (s$dist == "lkj_corr" && any(abs(diag(m) - 1) > 1e-8)) fail("the fixed value of `%s` must be a correlation matrix, with 1 on the diagonal")
  }
}

# Distributions without "one prior per element (per row)": stop before the translation
dsl_check_fix_dist <- function(s) {
  if (dist_out(s$dist) == "series") {
    stop(sprintf(paste0("jaba_model: fix() is not available for %s() (`%s`): every element is the parent of the next one, so a fixed ",
      "element is also in the prior row of the next one. Fix the parameters of the series, or write each time point as its own ",
      "statement, `x2 ~ normal(rho * x1, s)`, with fix() where it is needed"), s$dist, s$name), call. = FALSE)
  }
  if (s$dist == "markov") {
    stop(sprintf(paste0("jaba_model: fix() is not available for markov() (`%s`): the states are summed over, and every state is the ",
      "parent of the next one"), s$name), call. = FALSE)
  }
  if (s$dist == "lkj_corr" && s$as_data) {
    stop(sprintf(paste0("jaba_model: fix(as_data = TRUE) is not available for lkj_corr() (`%s`). Without as_data the matrix is a constant ",
      "of the model"), s$name), call. = FALSE)
  }
}

# The variables read in expression e, keeping only those whose free elements are read: v, v[i], v[, k] are looked up by
# element in held. Indices are computed from the data; if that is not possible, count it as reading a free element.
# at: look only at these rows of the prior (the fixed positions, when there is one row per element); n is the number of
# rows
dsl_reads_free <- function(e, held, data, at = NULL, n = 0L) {
  if (is.name(e)) {
    v <- as.character(e)
    if (!v %in% names(held)) return(if (nzchar(v)) v)
    free <- is.na(held[[v]]$values)
    if (!is.null(at) && length(free) == n) free <- free[at]
    return(if (any(free)) v)
  }
  if (!is.call(e)) return(NULL)
  if (dsl_is_reducer(e) || identical(e[[1L]], as.name("%*%"))) at <- NULL
  if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
    v <- as.character(e[[2L]])
    idx <- as.list(e)[-(1:2)]
    inner <- unlist(lapply(Filter(Negate(dsl_is_empty), idx), dsl_reads_free, held = held, data = data))
    if (!v %in% names(held)) return(c(v, inner))
    free <- is.na(held[[v]]$values)
    pos <- lapply(idx, \(ix) {
      if (dsl_is_empty(ix)) return(TRUE)
      x <- tryCatch(eval(ix, data, baseenv()), error = \(err) NULL)
      if (!is.numeric(x)) return(NULL)
      if (!is.null(at) && length(x) == n) x[at] else x
    })
    if (any(vapply(pos, is.null, logical(1)))) return(c(v, inner))
    rows <- unique(do.call(cbind, lapply(pos, rep_len, max(lengths(pos)))))
    hit <- any(apply(rows, 1L, \(r) any(do.call(`[`, c(list(free), Map(\(p, i) if (isTRUE(p)) TRUE else i, pos, r))), na.rm = TRUE)))
    return(c(if (hit) v, inner))
  }
  unlist(lapply(as.list(e)[-1L], \(x) if (!dsl_is_empty(x)) dsl_reads_free(x, held, data, at, n)))
}

# The unknowns read by the prior of the fixed elements: the names in the arguments and bounds, going up through
# deterministic quantities and stopping at a random variable.
# Reading only fixed elements of another variable (s[1], when s[1] is given by fix()) reads no unknown; the variable
# itself (a chain-like prior) does not count
dsl_prior_unknowns <- function(s, stmts, held, data) {
  by_name <- stats::setNames(stmts, vapply(stmts, `[[`, "", "name"))
  vals <- held[[s$name]]$values
  by_element <- is.null(dsl_dist_table()[[s$dist]]$out) && length(dim(vals)) < 2L && length(vals) > 1L
  at <- if (by_element) which(!is.na(vals))
  todo <- unique(unlist(lapply(c(s$args, list(s$lower, s$upper)), dsl_reads_free, held = held, data = data, at = at, n = length(vals))))
  seen <- character()
  out <- character()
  while (length(todo) > 0L) {
    v <- todo[1L]
    todo <- todo[-1L]
    if (v %in% seen) next
    seen <- c(seen, v)
    p <- by_name[[v]]
    if (is.null(p)) next
    if (p$kind == "determ") {
      todo <- c(todo, dsl_reads_free(p$value, held, data))
    } else if (v != s$name && (is.null(data[[v]]) || anyNA(data[[v]]))) {
      out <- c(out, v)
    }
  }
  out
}

# One entry of $held: the line that the engine prints is also written here, so the three engines use the same words
dsl_held_entry <- function(name, h, unknown) {
  n <- length(h$values)
  n_fixed <- sum(!is.na(h$values))
  what <- if (n == 1L) sprintf("the value of `%s`", name) else sprintf("%d of the %d elements of `%s`", n_fixed, n, name)
  par <- paste0("`", unknown, "`", collapse = ", ")
  # With numbers only in the prior, as_data changes the log posterior by a constant: nothing to say
  note <- if (length(unknown) == 0L) {
    NULL
  } else if (h$as_data) {
    sprintf("fix(as_data = TRUE) holds %s, and the fixed values count as data for %s", what, par)
  } else {
    sprintf("fix() holds %s, and the fixed values do not count as data for %s. fix(as_data = TRUE) counts them", what, par)
  }
  c(h[c("values", "as_data")], list(n = n, n_fixed = n_fixed, unknown = unknown, free_var = h$free_var, data_var = h$data_var, note = note))
}

# For print(): does the fix() of a statement count as data? NULL without fix()
dsl_fix_mark <- function(st) {
  if (!is.call(st) || !identical(st[[1L]], as.name("~")) || length(st) != 3L) return(NULL)
  p <- tryCatch(dsl_peel_pipes(st[[3L]], deparse1(st[[2L]])), error = function(err) NULL)
  if (is.null(p$fix)) return(NULL)
  sprintf("`%s` (%s)", deparse1(st[[2L]]),
    if (isTRUE(p$as_data)) "data for the parameters of its prior, as_data = TRUE" else "not data for the parameters of its prior")
}
