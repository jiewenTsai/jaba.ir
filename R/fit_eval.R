# What a fit says about a computed value. A fit is a number of sets of values of all variables (fit_worlds()), and the graph
# gives a computed value at each set. predict(), its curves, and the quantities of `<-` lines all go through fit_eval().
# The sets of a maximum have all the same parameters: there the standard errors come from fit_delta()

# A function of one set of values: the values of the variables `what`, as a list. at: values that take the place of those
# of the fit, one number for the whole variable. response = TRUE gives the expected value of observed variables.
# g is the graph of the fit, or the same with new rows
fit_eval <- function(f, g, what, response = FALSE) {
  ir <- graph_ir(g)
  plan <- sim_plan(ir)
  part <- \(x) unlist(lapply(x, `[[`, "vars"), use.names = FALSE)
  seen <- part(Filter(\(x) isTRUE(x$observed), g$nodes))
  set <- intersect(graph_unknown(graph_of(f)), graph_unknown(g))
  # Variables with a distribution have the values of the fit; only the `<-` lines that `what` reads are computed again
  given <- union(part(Filter(\(x) x$op == "~", g$nodes)), set)
  own <- unlist(lapply(ir$def[what], \(r) unique(r[!is.na(r)])), use.names = FALSE)
  rows <- c(own, ir_ancestors(ir, own))
  plan$groups <- Filter(length, lapply(plan$groups, \(r) r[r %in% rows]))
  env <- g$model$env %||% baseenv()
  function(now, at = list()) {
    values <- ir$values
    for (v in intersect(set, names(now))) values[[v]][] <- as.numeric(now[[v]])
    for (v in names(at)) values[[v]][] <- at[[v]]
    sim_once(ir, plan, values, given, env, sim_means, keep = if (response) seen else character())[what]
  }
}

# The sets of values of a fit. n: how many at most; Inf for all draws, which are then in the order of the draws.
# latent = FALSE: the values of the latent variables are not needed, and variational() does not have to draw them
fit_sets <- function(f, n = NULL, latent = TRUE) {
  sets <- if (is.null(n)) fit_worlds(f) else fit_worlds(f, n = n)
  if (!latent && "latent" %in% names(formals(sets$values))) {
    every <- sets$values
    sets$values <- \(s) every(s, latent = FALSE)
  }
  sets
}

# Values computed from a maximum, and their standard errors by the delta method. compute: a function of one set of values;
# reads: the unknowns that it reads; what: its name in messages
fit_delta <- function(f, compute, reads, what) {
  g <- graph_of(f)
  ir <- graph_ir(g)
  at <- fit_values(f)[[1L]]
  centre <- compute(at)
  V <- stats::vcov(f)
  where <- do.call(rbind, lapply(reads, \(u) data.frame(var = u, elem = seq_along(at[[u]]), name = ir_elem_names(ir, u, seq_along(at[[u]])),
    held = !is.na(graph_held(g, u)))))
  where <- where[!where$held, ]  # an element held by fix() has no covariance
  if (NROW(where) == 0L) return(list(estimate = centre, sd = rep(0, length(centre))))
  k <- match(one_name(g, where$name), rownames(V))
  if (anyNA(k)) {
    stop(sprintf("%s: there is no covariance on the scale of `%s`. gibbs() gives the interval from draws", what, where$var[is.na(k)][1L]), call. = FALSE)
  }
  V <- V[k, k, drop = FALSE]
  h <- pmax(1e-4 * sqrt(pmax(diag(V), 0)), 1e-8, na.rm = TRUE)
  J <- vapply(seq_along(h), \(j) {
    move <- \(s) {
      x <- at
      x[[where$var[j]]][where$elem[j]] <- x[[where$var[j]]][where$elem[j]] + s * h[j]
      compute(x)
    }
    (move(1) - move(-1)) / (2 * h[j])
  }, numeric(length(centre)))
  J <- matrix(J, ncol = length(h))
  # An element at a bound has no variance; that matters only to the values that read it
  sd <- vapply(seq_along(centre), \(i) {
    u <- which(J[i, ] != 0)
    if (length(u) == 0L) 0 else sqrt(max(drop(J[i, u] %*% V[u, u, drop = FALSE] %*% J[i, u]), 0))
  }, 1)
  list(estimate = centre, sd = sd)
}

# Names of elements with the labels of the data, in the same order
one_name <- function(g, names) {
  x <- graph_name_elements(g, names)
  x$name[order(x$at)]
}

# ---- Quantities of `<-` lines -----------------------------------------------------

# Which of the names that a user gives are variables of `<-` lines, or their elements
is_derived <- function(g, pars) {
  if (!is.character(pars)) return(rep(FALSE, length(pars)))
  vapply(sub("\\[.*$", "", pars), \(v) identical(g$nodes[[v]]$op, "<-"), NA, USE.NAMES = FALSE)
}

# Every variable of pars once, and only the elements that were asked for
derived_rows <- function(g, pars, one) {
  out <- lapply(unique(sub("\\[.*$", "", pars)), \(v) {
    x <- one(v)
    own <- pars[sub("\\[.*$", "", pars) == v]
    if (v %in% own) return(x)
    own <- gsub(", ", ",", own, fixed = TRUE)
    names <- gsub(", ", ",", x$par, fixed = TRUE)
    lost <- setdiff(own, names)
    if (length(lost) > 0L) stop(sprintf("`%s` has no element `%s`; its elements are %s", v, lost[1L], paste(utils::head(x$par, 3L), collapse = ", ")), call. = FALSE)
    x[match(own, names), ]
  })
  do.call(rbind, out)
}

# The values of a `<-` line at every draw: one row per draw and one column per element
derived_draws <- function(f, v, what = "summary()") {
  g <- graph_of(f)
  reads <- intersect(graph_roots(g, g$nodes[[v]]$rhs), graph_unknown(g))
  sets <- fit_sets(f, Inf, latent = any(reads %in% graph_with(g, "integrate_out")))
  lost <- setdiff(reads, names(sets$values(1L)))
  if (length(lost) > 0L) derived_lost(v, lost[1L], what)
  compute <- fit_eval(f, g, v)
  n <- prod(graph_ir(g)$vars[[v]]$dims)
  x <- vapply(seq_len(sets$n), \(s) as.numeric(as.vector(compute(sets$values(s))[[1L]])), numeric(n))
  matrix(x, ncol = n, byrow = TRUE, dimnames = list(NULL, predict_names(g, graph_ir(g), v, n)))
}

derived_lost <- function(v, u, what) {
  stop(sprintf("%s: `%s` reads `%s`, which was integrated out. predict(f, type = \"%s\") gives its value for each unit", what, v, u, v), call. = FALSE)
}

# The first five columns of summary() for a `<-` line. After a sampler and variational() from all draws, so that they agree
# with the parameters in the same table; after a maximum by the delta method
derived_table <- function(f, v, level, what = "summary()") {
  side <- c((1 - level) / 2, (1 + level) / 2)
  if (!fit_maximises(f)) {
    x <- derived_draws(f, v, what)
    q <- apply(x, 2L, stats::quantile, probs = side, names = FALSE, na.rm = TRUE)
    return(data.frame(par = colnames(x), estimate = colMeans(x), sd = apply(x, 2L, stats::sd), lower = q[1L, ], upper = q[2L, ], row.names = NULL))
  }
  g <- graph_of(f)
  reads <- intersect(graph_roots(g, g$nodes[[v]]$rhs), graph_unknown(g))
  lost <- intersect(reads, graph_with(g, "integrate_out"))
  if (length(lost) > 0L) derived_lost(v, lost[1L], what)
  compute <- fit_eval(f, g, v)
  d <- fit_delta(f, \(now) as.numeric(as.vector(compute(now)[[1L]])), reads, what)
  z <- stats::qnorm(side)
  data.frame(par = predict_names(g, graph_ir(g), v, length(d$estimate)), estimate = d$estimate, sd = d$sd, lower = d$estimate + z[1L] * d$sd,
    upper = d$estimate + z[2L] * d$sd)
}

# The `<-` lines that no other statement reads, and that read no variable that was integrated out: what summary() can add
derived_open <- function(g) {
  read <- unlist(lapply(g$nodes, \(x) vapply(x$reads, `[[`, "", "var")), use.names = FALSE)
  Filter(\(v) g$nodes[[v]]$op == "<-" && !v %in% read && !any(graph_roots(g, g$nodes[[v]]$rhs) %in% graph_with(g, "integrate_out")), names(g$nodes))
}

#' @rdname graph_results
#' @param pars For `summary()`: variables (`"b"`), elements (`"b[2]"`), or variables of `<-` lines; by default all that were not integrated out.
#' @details `summary()` gives the table of [fit_table()]. It lists the same elements as `coef()`, and a line below the table names the variables
#'   that are left out; `summary(f, pars = "theta")` shows them. A quantity that the model computes, such as `ab <- a * b`, is listed when you
#'   ask for it: `summary(f, pars = c("a", "ab"))`. Its `estimate` and `sd` are the mean and the standard deviation over all draws of
#'   the fit, the same draws as those of the parameters. After a maximum the estimate is the value at the estimates and `sd` the
#'   standard error by the delta method. The other columns of the engine stay empty for it.
#' @export
summary.jaba_graph_fit <- function(object, pars = NULL, level = 0.95, ...) {
  g <- graph_of(object)
  made <- is_derived(g, pars)
  if (!any(made)) {
    ask <- if (is.null(pars)) listed_pars(object)
    out <- if (is.null(ask)) NextMethod() else NextMethod(pars = ask)
    if (!is.data.frame(out) || is.null(out$par)) return(out)
    if (is.null(pars)) out <- leave_out(object, out, if (!is.null(ask)) colnames(object$draws))
    open <- if (is.null(pars)) derived_open(g)
    if (length(open) > 0L) {
      shown <- paste(c(utils::head(open, 5L), if (length(open) > 5L) "..."), collapse = ", ")
      attr(out, "note") <- c(attr(out, "note"), sprintf("also computed: %s. summary(f, pars = \"%s\")", shown, open[1L]))
    }
  } else {
    check_level(level)
    check_errors(object, "summary()")
    new <- derived_rows(g, pars[made], \(v) derived_table(object, v, level))
    if (all(made)) {
      out <- fit_table(new, header = sprintf("Computed in the model, %g%% intervals", 100 * level))
    } else {
      out <- summary(object, pars = pars[!made], level = level, ...)
      out$label <- NULL
      out[nrow(out) + seq_len(nrow(new)), names(new)] <- new
      rownames(out) <- NULL
    }
  }
  out$label <- graph_labels(g, out$par)
  out
}

check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level > 0 && level < 1)) {
    stop("`level` must be one number between 0 and 1, for example level = 0.95", call. = FALSE)
  }
}

# ---- Curves ----------------------------------------------------------------------

# The variables in reads that have a value of their own for each person, and the index column of the person. main: the variables
# whose index is the person when nothing is marked latent(). An index that puts persons and testlets into one number counts
# as well: each of its values belongs to one person
curve_unit <- function(g, reads, main) {
  cols <- lapply(graph_columns(g), graph_unit_of(g))
  latent <- graph_with(g, "integrate_out")
  unit <- Reduce(intersect, Filter(length, cols[if (length(latent) > 0L) latent else main]))
  # u[person, testlet]: the person is the index with the most values
  unit <- unit[order(-vapply(unit, \(k) length(unique(as.vector(g$data[[k]]))), 1L))][seq_len(min(1L, length(unit)))]
  inside <- function(u, col) {
    if (u == col) return(TRUE)
    x <- g$data[[col]]
    y <- g$data[[u]]
    length(x) == length(y) && length(unique(as.vector(y))) > 1L && !anyDuplicated(unique(data.frame(x = as.vector(x), y = as.vector(y)))$x)
  }
  own <- \(v) length(unit) > 0L && any(vapply(cols[[v]], \(k) inside(unit, k), NA))
  vars <- Filter(\(v) v %in% latent || own(v), reads)
  list(vars = vars, unit = if (length(unit) > 0L) unit else unlist(cols[vars[1L]]))
}

# The unknowns that the expected answers read
curve_reads <- function(g) {
  seen <- Filter(\(x) isTRUE(x$observed), g$nodes)
  setdiff(intersect(unique(unlist(lapply(seen, \(x) graph_roots(g, x$rhs)))), graph_unknown(g)), unlist(lapply(seen, `[[`, "vars")))
}

# The number of classes of v, or NULL when v is not a class: the length of its vector of probabilities
class_count <- function(g, v) {
  ir <- graph_ir(g)
  row <- ir$def[[v]][1L]
  dist <- ir$decls[[ir$row_decl[row]]]$dist
  if (is.null(dist) || is.null(ir_dist(dist)$classes)) return(NULL)
  K <- NULL
  plan <- sim_plan(ir)
  plan$groups <- Filter(length, lapply(plan$groups, \(r) r[r %in% c(row, ir_ancestors(ir, row))]))
  given <- setdiff(unlist(lapply(Filter(\(x) x$op == "~", g$nodes), `[[`, "vars"), use.names = FALSE), v)
  look <- \(dist, v) list(whole = FALSE, run = \(n, a) {
    K <<- ir_dist(dist)$classes(a)
    rep(1, n)
  })
  sim_once(ir, plan, ir$values, given, g$model$env %||% baseenv(), look)
  K
}

#' @rdname fit_values
#' @param g A graph.
#' @details `curve_code()` is the line that gives a curve of the expected answers after a fit of `g`, for messages.
#' @export
curve_code <- function(g) {
  reads <- curve_reads(g)
  # Without latent() the persons are taken from the variable with the most values
  size <- vapply(reads, \(v) prod(graph_ir(g)$vars[[v]]$dims), 1)
  vars <- curve_unit(g, reads[order(size)], reads[which.max(size)])$vars
  if (length(vars) == 0L) vars <- reads[which.max(size)]
  grid <- \(v) if (is.null(K <- class_count(g, v))) "seq(-4, 4, 0.1)" else sprintf("1:%d", K)
  at <- sprintf("list(%s)", paste(c(sprintf("%s = %s", vars[1L], grid(vars[1L])),
    vapply(vars[-1L], \(v) sprintf("%s = %d", v, if (is.null(class_count(g, v))) 0L else 1L), "")), collapse = ", "))
  cols <- tryCatch(predict_columns(g), error = \(e) NULL)
  cell <- \(x) if (is.factor(x) || is.character(x)) deparse(as.character(x)) else format(as.numeric(x), digits = 15)
  one <- if (length(cols) > 0L && !any(vapply(g$data[cols], \(x) length(dim(x)) > 1L, NA))) {
    row <- which(stats::complete.cases(as.data.frame(lapply(g$data[cols], as.vector))))[1L]
    if (!is.na(row)) sprintf("list(%s)", paste(sprintf("%s = %s", cols, vapply(g$data[cols], \(x) cell(x[row]), "")), collapse = ", "))
  }
  sprintf("predict(f, newdata = %s, at = %s)", one %||% "<one row of the data>", at)
}

# predict(at = ): the expected answers of the new rows when whole variables are held at chosen values
predict_at <- function(f, newdata, at, level) {
  g0 <- graph_of(f)
  check_level(level)
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g0$nodes), `[[`, "vars"), use.names = FALSE)
  open <- setdiff(graph_unknown(g0), seen)
  if (!is.list(at) || length(at) == 0L || is.null(names(at)) || !all(vapply(at, \(x) is.numeric(x) && length(x) > 0L && !anyNA(x), NA))) {
    stop("predict(): `at` must be a named list of numbers, like at = list(theta = seq(-4, 4, 0.1))", call. = FALSE)
  }
  bad <- setdiff(names(at), open)
  if (length(bad) > 0L) stop(sprintf("predict(): `at` has `%s`, which is not an unknown of the model. The unknowns are %s", bad[1L], paste(open, collapse = ", ")), call. = FALSE)
  size <- max(lengths(at))
  if (!all(lengths(at) %in% c(1L, size))) {
    stop("predict(): the vectors in `at` must have the same length, one point for each place. For all combinations use at = expand.grid(...)", call. = FALSE)
  }
  if (is.null(newdata)) stop(sprintf("predict(): `at` needs `newdata` with the rows of the curve, like %s", curve_code(g0)), call. = FALSE)
  for (v in names(at)) if (!is.null(K <- class_count(g0, v)) && !all(at[[v]] %in% seq_len(K))) {
    stop(sprintf("predict(): `%s` has the classes 1 to %d, and `at` has the value %s", v, K, format(at[[v]][!at[[v]] %in% seq_len(K)][1L])), call. = FALSE)
  }
  at <- lapply(at, rep_len, size)
  g <- predict_graph(g0, newdata)
  # The answers must not read a value of the person that is neither in `at` nor a parameter
  reads <- setdiff(curve_reads(g), names(at))
  own <- curve_unit(g0, reads, names(at))
  other <- own$vars
  if (length(other) > 0L) {
    stop(sprintf("predict(): the answers also read `%s`, which has its own value for each %s. Give its value in `at` too: at = list(%s = ..., %s = 0)",
      other[1L], own$unit[1L], names(at)[1L], other[1L]), call. = FALSE)
  }
  compute <- fit_eval(f, g, seen, response = TRUE)
  rows <- length(g$data[[seen[1L]]])
  # One number for each point, row and observed variable, in this order
  value <- \(now) as.vector(aperm(array(vapply(seq_len(size), \(p) as.numeric(unlist(compute(now, lapply(at, `[`, p)))), numeric(rows * length(seen))),
    c(rows, length(seen), size)), c(3L, 1L, 2L)))
  side <- c((1 - level) / 2, (1 + level) / 2)
  if (fit_maximises(f)) {
    check_errors(f, "predict()")
    d <- fit_delta(f, value, reads, "predict()")
    m <- d$estimate
    limit <- \(p) m + stats::qnorm(p) * d$sd
    # A probability: the limits are computed on the logit scale, and stay between 0 and 1
    share <- rep(vapply(seen, \(y) isTRUE(g$nodes[[y]]$dist == "bernoulli"), NA), each = size * rows) & m > 0 & m < 1
    low <- limit(side[1L])
    high <- limit(side[2L])
    wide <- \(p) stats::plogis(stats::qlogis(m[share]) + stats::qnorm(p) * d$sd[share] / (m[share] * (1 - m[share])))
    low[share] <- wide(side[1L])
    high[share] <- wide(side[2L])
  } else {
    # The parameters only, so that variational() does not draw the latent variables. Every set costs one pass for each point
    sets <- fit_sets(f, 400, latent = FALSE)
    x <- vapply(seq_len(sets$n), \(s) value(sets$values(s)), numeric(size * rows * length(seen)))
    x <- matrix(x, ncol = sets$n)
    m <- rowMeans(x)
    q <- apply(x, 1L, stats::quantile, probs = side, names = FALSE)
    low <- q[1L, ]
    high <- q[2L, ]
  }
  base <- data.frame(lapply(at, rep, times = rows), check.names = FALSE)
  if (rows > 1L) {
    new <- Filter(\(x) length(x) == rows && is.null(dim(x)), as.list(newdata))
    base <- cbind(base, lapply(new[setdiff(names(new), c(names(at), seen))], rep, each = size))
  }
  out <- lapply(stats::setNames(seq_along(seen), seen), \(k) {
    i <- (k - 1L) * size * rows + seq_len(size * rows)
    cbind(base, mean = m[i], lower = low[i], upper = high[i])
  })
  if (length(out) == 1L) out[[1L]] else out
}
