# Draw a data set along the graph, shared by the three engines. It does not go through an engine but draws in the
# computation order of the IR.
# Plan: all rows are grouped by topological level; rows of the same level and the same declaration do not depend on each
# other. When an expression uses only elementwise operations, the whole group is computed at once
# (x[a, b] becomes x[cbind(a, b)]); the others are computed row by row

sim_elementwise <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "expit", "ilogit", "logit", "icloglog", "cloglog", "phi",
  "iprobit", "probit", "pow", "lgamma", "gamma", "abs", "pnorm", "tanh", "atanh", "step", "sign", "ifelse")

# Can the whole group be computed at once: only elementwise functions, and no whole axis or range in an index
sim_vectorises <- function(e) {
  if (!is.call(e)) return(TRUE)
  if (identical(e[[1L]], as.name("["))) {
    return(all(vapply(as.list(e)[-(1:2)], \(i) !identical(i, quote(expr = )) && !(is.call(i) && identical(i[[1L]], as.name(":"))) && sim_vectorises(i), NA)))
  }
  is.name(e[[1L]]) && as.character(e[[1L]]) %in% sim_elementwise && all(vapply(as.list(e)[-1L], sim_vectorises, NA))
}

# x[a, b] becomes x[cbind(a, b)], so that it is elementwise and not a submatrix
sim_by_element <- function(e) {
  if (!is.call(e)) return(e)
  args <- lapply(as.list(e)[-1L], sim_by_element)
  if (identical(e[[1L]], as.name("[")) && length(args) > 2L) return(call("[", args[[1L]], as.call(c(list(as.name("cbind")), args[-1L]))))
  as.call(c(list(e[[1L]]), args))
}

sim_plan <- function(ir) {
  row <- seq_len(ir_n_rows(ir))
  level <- ir_row_levels(ir, row)
  o <- order(level, ir$row_decl)
  key <- paste(level, ir$row_decl)[o]
  elems <- vector("list", length(row))
  for (d in ir$def) {
    e <- which(!is.na(d))
    parts <- split(e, d[e])
    elems[as.integer(names(parts))] <- parts
  }
  list(groups = unname(split(o, factor(key, unique(key)))), elems = elems, targets = unique(vapply(ir$decls, `[[`, "", "target")),
    whole = vapply(ir$decls, \(d) all(vapply(if (d$type == "determ") list(d$rhs) else as.list(d$rhs)[-1L], sim_vectorises, NA)), NA))
}

# Draw again those outside the bounds
sim_within <- function(draw, n, lower, upper, v) {
  x <- draw(seq_len(n))
  for (i in 1:10000) {
    out <- which(x < lower | x > upper)
    if (length(out) == 0L) return(x)
    x[out] <- draw(out)
  }
  stop(sprintf("simulate(): no draw of `%s` falls inside its bounds", v), call. = FALSE)
}

# Walks through the graph once. values has the current value of each variable, given the variables that are neither
# drawn nor computed again.
# draw: what value a distribution gets. sim_draws for simulation, sim_means for prediction. How to draw and what the
# mean is are in the record of ir_dist(); a density with vec is done one row at a time
sim_draws <- function(dist, v) {
  r <- ir_dist(dist)
  if (is.null(r$rand)) stop(sprintf("simulate() is not available for `%s`: there is no way to draw from its distribution.", v), call. = FALSE)
  list(run = r$rand, whole = is.null(r$vec))
}

# keep: observed variables; what is computed for them is returned separately, and other expressions still read the values
# in the data.
# ordered: variables that are sorted along axis after drawing, which is exactly the prior restricted to the increasing set
sim_once <- function(ir, plan, values, given, funs_env = baseenv(), table = sim_draws, keep = character(), ordered = list()) {
  # User functions in the model are looked up in the environment of the model
  funs <- ir_fun_env()
  parent.env(funs) <- funs_env
  env <- list2env(c(ir$inputs[setdiff(names(ir$inputs), names(values))], values), parent = funs)
  made <- list()
  for (rows in plan$groups) {
    k <- ir$row_decl[rows[1L]]
    d <- ir$decls[[k]]
    v <- d$target
    if (v %in% given && !v %in% keep) next
    at <- plan$elems[rows]
    put <- if (d$type != "determ") table(d$dist, v)
    whole <- plan$whole[k] && all(lengths(at) == 1L) && (is.null(put) || put$whole)
    grid <- as.data.frame(d$grid[rows - ir$gid0[k], , drop = FALSE])
    x <- made[[v]] %||% env[[v]]
    for (i in if (whole) list(seq_along(rows)) else as.list(seq_along(rows))) {
      index <- lapply(grid, `[`, i)
      value <- \(e) if (whole) as.vector(eval(sim_by_element(e), index, env)) else eval(e, index, env)
      cell <- unlist(at[i])
      x[cell] <- if (is.null(put)) rep_len(as.vector(value(d$rhs)), length(cell)) else {
        a <- lapply(ir_dist_args(d), value)
        limits <- lapply(as.list(d$rhs)[intersect(names(d$rhs), c("lower_", "upper_"))], value)
        n <- length(cell)
        draw <- \(j) put$run(length(j), if (put$whole) lapply(a, \(p) if (length(p) == n) p[j] else p) else a)
        if (length(limits) == 0L) draw(seq_len(n)) else if (!is.null(put$inside)) put$inside(n, a, limits$lower_ %||% -Inf, limits$upper_ %||% Inf) else
          sim_within(draw, n, rep_len(limits$lower_ %||% -Inf, n), rep_len(limits$upper_ %||% Inf, n), v)
      }
    }
    if (v %in% names(ordered)) x <- sim_sort(x, ordered[[v]]$axis)
    if (v %in% keep) made[[v]] <- x else assign(v, x, envir = env)
  }
  utils::modifyList(mget(union(names(values), plan$targets), envir = env), made)
}

# The prior is the same along this axis (the expression does not read the index of that axis, and there are no fixed
# elements): only then is drawing independently and sorting the prior restricted to the increasing set
sim_can_sort <- function(ir, v, axis = NULL) {
  d <- Filter(\(d) d$target == v, ir$decls)
  if (length(d) != 1L || !is.null(ir$held[[v]]) || !is.call(d[[1L]]$lhs)) return(FALSE)
  at <- as.list(d[[1L]]$lhs)[-(1:2)]
  !any(all.vars(at[[axis %||% length(at)]]) %in% all.vars(d[[1L]]$rhs))
}

sim_sort <- function(x, axis = NULL) {
  dims <- dim(x) %||% length(x)
  axis <- axis %||% length(dims)
  at <- arrayInd(seq_along(x), dims)
  other <- lapply(setdiff(seq_along(dims), axis), \(k) at[, k])
  x[do.call(order, c(other, list(at[, axis])))] <- x[do.call(order, c(other, list(as.vector(x))))]
  x
}

#' Simulate data from a fit
#'
#' Draws new data sets from a fit of a graph. Which variables are drawn again is written in the graph, the same after every method:
#' those with `|> latent()` or `integrate_out()`, so the data have new persons. To keep the persons of the fit, leave the mark out
#' and use `nuts()` or `gibbs()`; the posterior of the other variables is the same. All other variables keep their estimates. After a sampler every data set uses one draw of
#' them, so the data include the uncertainty of the parameters. The first line says which variables are drawn again.
#'
#' Elements that are missing in the data stay missing, and elements held by `fix()` keep their value. An observed variable with
#' `censor()` gets the limit when the new value is beyond it. An observed variable that reads another one reads its new value.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param nsim Number of data sets.
#' @param seed Seed for [set.seed()].
#' @param ... Not used.
#' @return A list of `nsim` data lists. Each one goes to [jaba_graph()] with the same model. The attribute `truth` has the
#'   values that produced it.
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' new <- simulate(f, nsim = 100, seed = 1)
#' refit <- lapply(new, \(d) fit(jaba_graph(model, d) |> integrate_out(theta), ecm()))
#' }
#' @exportS3Method stats::simulate
simulate.jaba_graph_fit <- function(object, nsim = 1, seed = NULL, ...) {
  if (...length() > 0L) stop("simulate(): only `nsim` and `seed` can be given", call. = FALSE)
  g <- graph_of(object)
  sim_check(object, "simulate()")
  if (!is.null(seed)) set.seed(seed)
  ir <- graph_ir(g)
  new <- graph_with(g, "integrate_out")
  observed <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  # An observed variable with some missing values that is read by another node is also unknown, but it must still be drawn
  # again as a whole
  kept <- setdiff(graph_unknown(g), c(new, observed))
  sim_says(g, new, kept)
  plan <- sim_plan(ir)
  lapply(fit_values(object, nsim), \(at) {
    lost <- setdiff(kept, names(at))
    if (length(lost) > 0L) stop(sprintf("simulate(): the fit has no values of `%s`", lost[1L]), call. = FALSE)
    values <- ir$values
    for (v in kept) values[[v]][] <- as.numeric(at[[v]])
    now <- sim_once(ir, plan, values, kept, g$model$env %||% baseenv())
    data <- sim_fill(g, now, observed)
    # Elements fixed with fix() get their original values back
    for (v in new) if (any(ir$observed[[v]])) now[[v]][ir$observed[[v]]] <- ir$values[[v]][ir$observed[[v]]]
    structure(data, truth = now[graph_unknown(g)])
  })
}

#' Simulate data from a model
#'
#' Draws data sets from a graph before any fit, for planning a study or checking a model. `at` gives the true values. An
#' unknown that is not in `at` is drawn from its prior, so every data set has new persons and new values.
#'
#' The graph needs the response in its data, because its length is the number of rows. The values are not used:
#' `y = rep(NA, n)` is enough. When only some are missing, these stay missing.
#'
#' @param object A graph from [jaba_graph()].
#' @param nsim Number of data sets.
#' @param seed Seed for [set.seed()].
#' @param at Named list of true values. One number is used for every element.
#' @param ... Not used.
#' @return A list of `nsim` data lists. Each one goes to [jaba_graph()] with the same model. The attribute `truth` has the
#'   values that produced it.
#' @examples
#' m <- jaba_model({
#'   b     ~ normal(0, 1, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> latent()
#'   y     ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' design <- list(N = 50, J = 3, person = rep(1:50, 3), item = rep(1:3, each = 50), y = rep(NA, 150))
#' d <- simulate(jaba_graph(m, design), nsim = 2, seed = 1, at = list(b = c(-1, 0, 1)))
#' str(d[[1]]$y)
#' attr(d[[1]], "truth")$b
#' @exportS3Method stats::simulate
simulate.jaba_graph <- function(object, nsim = 1, seed = NULL, at = list(), ...) {
  if (...length() > 0L) stop("simulate(): only `nsim`, `seed` and `at` can be given", call. = FALSE)
  ir <- graph_ir(object)
  observed <- unlist(lapply(Filter(\(x) isTRUE(x$observed), object$nodes), `[[`, "vars"), use.names = FALSE)
  unknown <- setdiff(graph_unknown(object), observed)
  if (!is.list(at) || length(at) > 0L && (is.null(names(at)) || any(!nzchar(names(at))))) {
    stop("simulate(): `at` must be a named list, like list(b = c(-1, 0, 1))", call. = FALSE)
  }
  bad <- setdiff(names(at), unknown)
  if (length(bad) > 0L) {
    stop(sprintf("simulate(): the model has no unknown `%s`. The unknowns are %s", bad[1L], paste0("`", unknown, "`", collapse = ", ")), call. = FALSE)
  }
  values <- ir$values
  for (v in names(at)) {
    n <- length(values[[v]])
    if (!is.numeric(at[[v]]) || anyNA(at[[v]]) || !length(at[[v]]) %in% c(1L, n)) {
      stop(sprintf("simulate(): `at$%s` must have 1 or %d numbers, without NA", v, n), call. = FALSE)
    }
    values[[v]][] <- as.numeric(at[[v]])
  }
  ordered <- object$cache$translated$ordered
  for (v in setdiff(names(ordered), names(at))) if (!sim_can_sort(ir, v, ordered[[v]]$axis)) {
    stop(sprintf("simulate(): the elements of `%s` have different priors or fixed values, and ordered() then has no simple way to draw them. Give their values in `at`", v), call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  plan <- sim_plan(ir)
  lapply(seq_len(nsim), \(i) {
    now <- sim_once(ir, plan, values, names(at), object$model$env %||% baseenv(), ordered = ordered)
    lost <- Filter(\(v) any(!is.finite(now[[v]])), c(unknown, observed))
    if (length(lost) > 0L) {
      stop(sprintf("simulate(): a draw of `%s` is not finite; its prior is too wide. Give values in `at`", lost[1L]), call. = FALSE)
    }
    data <- sim_fill(object, now, observed)
    structure(data, truth = now[unknown])
  })
}

# Put the drawn responses into the data. What is missing in the data stays missing; if all are missing, there are no data
# yet. Values beyond the limits of censor() are recorded as the limit
sim_fill <- function(g, now, observed) {
  data <- g$data
  for (v in observed) {
    made <- now[[v]]
    limits <- graph_censor(g, v, length(made))
    if (!is.null(limits)) made <- pmin(pmax(made, limits$lower), limits$upper)
    keep <- !is.na(g$data[[v]])
    if (!any(keep)) keep[] <- TRUE
    data[[v]][keep] <- made[keep]
  }
  data
}

#' Values of a fit, for the packages of the engines
#'
#' @param f A fit.
#' @param n Number of sets of values.
#' @return A list of `n` named lists with the value of every variable that was not integrated out. After a maximum they are
#'   all the same, after a sampler they are `n` draws.
#' @keywords internal
#' @export
fit_values <- function(f, n = 1) UseMethod("fit_values")

#' @exportS3Method
fit_values.jaba_graph_fit <- function(f, n = 1) NextMethod()

#' @exportS3Method
fit_values.default <- function(f, n = 1) stop(sprintf("%s() does not give values for simulate() yet", method_of(f)$name), call. = FALSE)

# profiled: also not possible when a variable with one value per person is maximised
sim_check <- function(f, what, profiled = TRUE) {
  g <- graph_of(f)
  if (fit_maximises(f) && quantile_outcome(g)) {
    drop <- c("integrate_out", "profile_out")
    graph_stop(sprintf("%s after %s() is not available for asymmetric_laplace(): it is a working likelihood.", what, method_of(f)$name),
      sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% drop, g$actions))))
  }
  out <- graph_with(g, "condition_out")
  if (length(out) > 0L) {
    graph_stop(sprintf("`%s` was conditioned out, so %s is not available: its distribution was not estimated.", out[1L], what),
      refit_lines(g, method_of(f), "map", drop = c("condition_out", "profile_out")))
  }
  for (x in g$nodes) if (isTRUE(x$observed) && x$dist %in% c("loglik", "mixture")) {
    graph_stop(sprintf("%s is not available for `%s`: its rows are written with %s().", what, x$name, x$dist),
      more = "Register the density with register_distribution(), and use its name in the model.")
  }
  if (profiled && fit_maximises(f) && isTRUE(graph_overfit(g)$rule %in% c("unit", "discrete", "nothing"))) check_overfit(f, what)
}

# The limits of censor(), one for each value. NULL when there is no censoring
graph_censor <- function(g, v, n) {
  own <- g$nodes[[v]]$censor
  if (is.null(own)) return(NULL)
  at <- \(e, none) if (is.null(e)) rep(none, n) else rep_len(eval(e, g$data, g$model$env %||% baseenv()), n)
  list(lower = at(own$lower, -Inf), upper = at(own$upper, Inf))
}

sim_says <- function(g, new, kept) {
  cols <- graph_columns(g)
  read <- \(v) unique(unlist(cols[v]))
  unit <- if (length(new) > 0L) Reduce(intersect, Filter(length, cols[new])) else character()
  if (length(new) > 0L) {
    message(sprintf("New data: `%s` %s drawn again%s; the other variables keep their values from the fit.", paste(new, collapse = "`, `"),
      if (length(new) > 1L) "are" else "is", if (length(unit) == 1L) sprintf(", so every %s is new", unit) else ""))
  } else {
    message("New data for the same units: every variable keeps its values from the fit. For new units write |> latent() after the prior of their variable and fit again.")
  }
}
