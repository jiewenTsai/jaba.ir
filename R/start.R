#' Starting values on the scale of the data
#'
#' For engine packages. The mean and the sd of a continuous outcome place the parameters that are its mean or sd by
#' themselves: `mu[item]` in `normal(mu[item] + a[item] * theta[person], s[item])` starts at the mean of each item, and `s[item]` at
#' its sd. In `mu[item, z[person]]` with a latent class `z` all classes of an item get the same mean; the engine then spreads them.
#' Read from the expressions and the data, without fitting. Left out: parameters whose prior has unknowns, a mean with two
#' such terms, and expressions that are not a plain variable.
#' @param ir A compiled model, [ir_compile()] or the `ir` of a graph.
#' @param integrated Names of the variables that are integrated out.
#' @return A named list with `start` and `size`, one number per element of the variable. `size` is the sd of the data there.
#' @keywords internal
#' @export
start_from_data <- function(ir, integrated = character()) {
  is_prior <- \(d) d$type == "stoch" && !any(ir$row_obs[ir$gid0[d$id] + seq_len(d$n_rows)])
  priors <- Filter(is_prior, ir$decls)
  names(priors) <- vapply(priors, `[[`, "", "target")
  known <- \(d) !any(all.vars(d$rhs) %in% names(priors))
  ends <- \(v) vapply(1:2, \(j) {
    bound <- priors[[v]]$rhs[[c("lower_", "upper_")[j]]] %||% ir_dist(priors[[v]]$dist)$support[j]
    if (is.numeric(bound)) as.numeric(bound) else NA_real_
  }, 1)
  plain <- setdiff(names(Filter(known, priors)), integrated)
  free <- Filter(\(v) identical(ends(v), c(-Inf, Inf)), plain)
  positive <- Filter(\(v) identical(ends(v), c(0, Inf)), plain)
  out <- list()
  for (d in ir$decls) {
    if (d$type != "stoch" || is_prior(d)) next
    facts <- ir_dist(d$dist)
    if (is.null(facts$location) || is.null(facts$scale) || identical(facts$discrete, TRUE) || facts$out != "scalar") next
    rows <- ir$gid0[d$id] + seq_len(d$n_rows)
    y <- as.numeric(ir$values[[d$target]])[match(rows, ir$def[[d$target]])]
    if (facts$log) y <- log(y)
    args <- ir_dist_args(d)
    # A location or a scale that is not one argument, such as 1 / rate, gives no start
    arg_of <- \(e) if (is.name(e)) args[[as.character(e)]]
    mean_of <- Filter(\(e) start_var(e) %in% free, start_terms(arg_of(facts$location)))
    sd_of <- Filter(\(e) start_var(e) %in% positive, list(arg_of(facts$scale)))
    for (e in c(if (length(mean_of) == 1L) mean_of, sd_of)) {
      v <- start_var(e)
      if (!is.null(out[[v]])) next
      cell <- start_cells(ir, d, e)
      if (is.null(cell)) next
      moments <- \(f) as.numeric(tapply(y, factor(cell$row, seq_len(max(cell$element))), f, na.rm = TRUE))[cell$element]
      size <- moments(stats::sd)
      size[!is.finite(size) | size <= 0] <- stats::sd(y, na.rm = TRUE)
      start <- if (v %in% positive) size else moments(mean)
      if (all(is.finite(start)) && all(is.finite(size) & size > 0)) out[[v]] <- list(start = start, size = size)
    }
  }
  out
}

# The terms of a sum: a + b * x + c gives a, b * x and c
start_terms <- function(e) {
  if (is.call(e) && identical(e[[1L]], as.name("("))) return(start_terms(e[[2L]]))
  if (is.call(e) && identical(e[[1L]], as.name("+"))) return(unlist(lapply(as.list(e)[-1L], start_terms), recursive = FALSE))
  if (is.call(e) && identical(e[[1L]], as.name("-")) && length(e) == 3L) return(start_terms(e[[2L]]))
  list(e)
}

# The variable of v or v[...], "" for any other expression
start_var <- function(e) {
  if (is.call(e) && identical(e[[1L]], as.name("["))) e <- e[[2L]]
  if (is.name(e)) as.character(e) else ""
}

# Which rows of the data belong to which elements of the variable. An axis with a latent class is left out, so all classes of an
# element get the same rows. NULL when an index is not one known number per row
start_cells <- function(ir, d, e) {
  dims <- ir$vars[[start_var(e)]]$dims
  at <- arrayInd(seq_len(prod(dims)), dims)
  if (is.name(e)) return(if (prod(dims) == 1) list(row = rep(1L, d$n_rows), element = 1L))
  index <- as.list(e)[-(1:2)]
  unknown <- names(Filter(\(x) anyNA(x), ir$values))
  open <- vapply(index, \(a) !identical(a, quote(expr = )) && any(all.vars(a) %in% unknown), NA)
  if (length(index) != length(dims) || any(vapply(index, \(a) identical(a, quote(expr = )), NA))) return(NULL)
  env <- list2env(c(ir$values, stats::setNames(lapply(seq_along(d$index_names), \(j) d$grid[, j]), d$index_names)), parent = baseenv())
  value <- lapply(index[!open], \(a) tryCatch(rep_len(as.integer(eval(a, env)), d$n_rows), error = \(e) NULL))
  if (any(vapply(value, \(x) is.null(x) || anyNA(x), NA))) return(NULL)
  key <- \(x) if (length(x) == 0L) NULL else do.call(paste, x)
  element <- key(lapply(which(!open), \(j) at[, j])) %||% rep("", nrow(at))
  row <- key(value) %||% rep("", d$n_rows)
  cells <- unique(element)
  list(row = match(row, cells), element = match(element, cells))
}
