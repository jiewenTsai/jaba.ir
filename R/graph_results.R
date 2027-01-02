# The result of fit() remembers its graph and method. Functions that read results first check whether this graph can give
# this kind of result; if it can, they hand over to the engine, and if not they stop
# and print the lines that can be run. The rules look only at the graph and the index columns, not at the numbers

graph_fit_result <- function(fit, g, method) {
  if (is.null(fit)) return(fit)
  attr(fit, "jaba_graph") <- g
  attr(fit, "jaba_method") <- method
  class(fit) <- c("jaba_graph_fit", class(fit))
  fit
}

#' Results of a fit of a graph
#'
#' A fit from [fit()] keeps its graph. These methods first check that the result means what its name says for this graph,
#' and then call the method of the engine. When it does not, they stop and print the lines you can run instead.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param ... More fits, or arguments for the method of the engine.
#' @param k Penalty for each parameter.
#' @param parm,level As in [stats::confint()]. `parm` can also name a variable that the model computes with `<-`, for example
#'   `r <- cc / sqrt(cc^2 + v)`: its limits come from the draws, or from the delta method after a maximum.
#' @return As the method of the engine.
#' @name graph_results
NULL

#' Draws of a fit for the package posterior
#'
#' `posterior::as_draws(f)` works on a fit of every method that has draws, so `posterior::summarise_draws(posterior::as_draws(f))`
#' and the plots of other packages do too. The chains stay apart; `variational()` has one.
#'
#' @param x A fit of [fit()][fit.jaba_graph].
#' @param ... Not used.
#' @return A `draws_array` of posterior.
#' @exportS3Method posterior::as_draws
as_draws.jaba_graph_fit <- function(x, ...) {
  if (NROW(x$draws) == 0L || NCOL(x$draws) == 0L) {
    stop(sprintf("as_draws(): this fit of %s() has no draws of the parameters", method_of(x)$name), call. = FALSE)
  }
  chain <- x$chain %||% rep(1L, nrow(x$draws))
  parts <- lapply(unique(chain), \(k) x$draws[chain == k, , drop = FALSE])
  a <- aperm(array(unlist(parts), c(dim(parts[[1L]]), length(parts))), c(1L, 3L, 2L))
  dimnames(a) <- list(iteration = NULL, chain = NULL, variable = colnames(x$draws))
  posterior::as_draws_array(a)
}

graph_of <- function(f) attr(f, "jaba_graph")
method_of <- function(f) attr(f, "jaba_method")
method_caps <- function(m) m$capabilities %||% graph_default_capabilities(m$name)
fit_maximises <- function(f) identical(method_caps(method_of(f))$mode, "point")

#' One set of names for the parameters, for the packages of the engines
#'
#' All methods name an element `b[2]` or `k[2,3]`, with the labels of the data where there are any (`b[item02]`), and list the
#' variables in the order of the model.
#'
#' @param g A `jaba_graph`.
#' @param names Names of an engine with numbers, `k[2,3]`.
#' @return A data frame with one row for each name, in the order of the model: `at`, its place in `names`, and `name`.
#' @keywords internal
#' @export
graph_name_elements <- function(g, names) {
  var <- sub("\\[.*$", "", names)
  vars <- unlist(lapply(g$nodes, `[[`, "vars"), use.names = FALSE)
  at <- order(match(var, vars), seq_along(names))
  out <- gsub(", ", ",", names, fixed = TRUE)
  words <- any(vapply(g$data, \(v) is.character(v) || is.factor(v), NA))
  labels <- if (words || !is.null(g$coords)) {
    graph_translated(g)$labels
  }
  for (v in intersect(unique(var), base::names(labels))) {
    here <- which(var == v & grepl("[", out, fixed = TRUE))
    if (length(here) == 0L) next
    inside <- strsplit(sub("\\]$", "", sub("^[^[]*\\[", "", out[here])), ",", fixed = TRUE)
    parts <- do.call(rbind, inside)
    for (a in seq_len(min(ncol(parts), length(labels[[v]])))) {
      i <- suppressWarnings(as.integer(parts[, a]))
      l <- labels[[v]][[a]]
      if (!is.null(l) && !anyNA(i) && max(i) <= length(l)) parts[, a] <- as.character(l)[i]
    }
    out[here] <- sprintf("%s[%s]", v, apply(parts, 1L, paste, collapse = ","))
  }
  data.frame(at = at, name = out[at])
}

# Write the method as the code that a user would type. When one item is changed, the other arguments are copied as they
# are
method_code <- function(method, ..., name = method$name) {
  call <- if (name == method$name) method$call
  args <- as.list(call)[-1L]
  new <- list(...)
  args[names(new)] <- new
  args <- Filter(Negate(is.null), args)
  if (identical(args$objective, "map") && is.null(new$objective)) args$objective <- NULL
  # variational() does not write objective; it writes whether there is a prior
  if (name == method$name && isTRUE(method_caps(method)$prior_argument)) {
    args$prior <- if (identical(args$objective, "ml")) FALSE
    args$objective <- NULL
  }
  sprintf("%s(%s)", name, paste(names(args), vapply(args, deparse1, ""), sep = " = ", collapse = ", "))
}

# How to write the refit; for every line it has been checked that the graph and the method fit together. Takes drop out
# of the original actions and adds what was forgotten to be integrated out
refit_lines <- function(g, method, objective = "ml", drop = c("profile_out", "cut_from"), name = "ecm") {
  new <- if (identical(method_caps(method)$mode, "point")) method$name else name
  base <- Filter(\(a) !a$do %in% drop, g$actions)
  start <- g
  start$actions <- list()
  start$cache <- list2env(mget(intersect("size", names(g$cache)), envir = g$cache), parent = emptyenv())
  start <- Reduce(\(h, a) graph_act(h, a$do, a$vars, a$from), base, start)
  removed <- graph_with(start, c("integrate_out", "condition_out"))
  open <- graph_undeclared(start, names(graph_treated(start)), removed)$node
  try_ <- function(v) {
    h <- start
    while (length(v) > 0L) {
      h <- graph_act(h, "integrate_out", v)
      v <- graph_undeclared(h)$node
    }
    for (o in unique(c(objective, "map"))) {
      ok <- tryCatch({
        suppressMessages(graph_check_fit(h, graph_method(new, o, capabilities = if (new == method$name) method_caps(method))))
        TRUE
      }, error = \(e) FALSE)
      if (ok) return(sprintf("fit(%s, %s)", graph_code(h$actions), method_code(method, objective = o, name = new)))
    }
  }
  sets <- if (length(removed) == 0L && length(open) > 0L) as.list(open) else list(open)
  unique(unlist(lapply(sets, try_)))
}

result_stop <- function(why, runs, wrap = "%s", more = character()) {
  if (length(runs) == 0L) graph_stop(why, more = c("No method gives this for this model.", more))
  graph_stop(why, sprintf(wrap, runs), more)
}

# Among the maximised variables, those that make AIC and standard errors unusable (rules 1 to 3 of the specification)
graph_overfit <- function(g) {
  treated <- graph_treated(g)
  removed <- names(treated)[treated %in% c("integrate_out", "condition_out")]
  cols <- graph_columns(g)
  maximised <- setdiff(graph_unknown(g), removed)
  discrete <- Filter(\(v) dist_is_discrete(g$nodes[[v]]$dist) || dist_is_chain(g$nodes[[v]]$dist), maximised)
  if (length(discrete) > 0L) return(list(rule = "discrete", vars = discrete))
  with_cols <- Filter(\(v) length(cols[[v]]) > 0L, maximised)
  if (length(removed) == 0L) {
    if (length(unique(lapply(cols[with_cols], sort))) > 1L) return(list(rule = "nothing", vars = with_cols, cols = cols[with_cols]))
    return(NULL)
  }
  unit <- graph_unit_of(g)
  held <- lapply(Filter(length, cols[removed]), unit)
  if (length(held) == 0L) return(NULL)
  bad <- Filter(\(v) any(vapply(held, \(h) all(h %in% unit(cols[[v]])), NA)), with_cols)
  if (length(bad) == 0L) return(NULL)
  same <- length(Reduce(intersect, held)) == 0L && any(vapply(held, setequal, NA, unit(cols[[bad[1L]]])))
  list(rule = if (same) "same" else "unit", vars = bad, cols = cols[bad], partner = if (same) names(held)[vapply(held, setequal, NA, unit(cols[[bad[1L]]]))][1L])
}

check_overfit <- function(f, what) {
  g <- graph_of(f)
  bad <- graph_overfit(g)
  if (is.null(bad)) return(invisible())
  likelihood <- !what %in% c("vcov()", "confint()")
  method <- method_of(f)
  wrap <- sub("()", "(%s)", what, fixed = TRUE)
  runs <- refit_lines(g, method, if (likelihood) "ml" else method$objective)
  v <- bad$vars[1L]
  if (bad$rule == "discrete") result_stop(sprintf("%s is not valid here: `%s` is discrete and was maximised.", what, v), runs, wrap)
  if (bad$rule == "same") {
    # Likelihood: change it so that b is maximised too; both are item parameters
    if (likelihood) {
      h <- g
      h$actions <- lapply(h$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, bad$partner))))
      h$actions <- Filter(\(a) length(a$vars) > 0L, h$actions)
      runs <- refit_lines(h, method)
    } else {
      runs <- sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions)))
    }
    result_stop(sprintf("%s cannot tell whether `%s` has enough data per value: `%s` has the same index and was integrated out.", what, v, bad$partner), runs, wrap)
  }
  if (bad$rule == "nothing") {
    each <- paste(sprintf("`%s` (index %s)", bad$vars, vapply(bad$cols, paste, "", collapse = ", ")), collapse = " and ")
    result_stop(sprintf("%s is not valid here: %s were both maximised.\n  Integrate out the variable that has one value per person. Run one of these:", what, each),
      runs, wrap, "If both are fixed group effects, write them as X %*% beta in the model.")
  }
  result_stop(sprintf("%s is not valid here: `%s` has one value for each %s and was maximised.", what, v, paste(bad$cols[[1L]], collapse = " and ")), runs, wrap)
}

# Is there an observed variable with quantile regression?
quantile_outcome <- function(g) {
  hit <- Filter(\(x) isTRUE(x$observed) && identical(x$dist, "asymmetric_laplace"), g$nodes)
  length(hit) > 0L
}

check_likelihood <- function(f, what, ml_only = FALSE, allow_marginal = FALSE) {
  g <- graph_of(f)
  method <- method_of(f)
  caps <- method_caps(method)
  wrap <- sub("()", "(%s)", what, fixed = TRUE)
  if (quantile_outcome(g)) result_stop(sprintf("%s is not available for asymmetric_laplace(): it is a working likelihood.", what), NULL)
  cut <- Filter(\(a) a$do == "cut_from", g$actions)
  if (length(cut) > 0L) {
    result_stop(sprintf("%s is not the likelihood of the model here: `%s` was drawn without `%s`.\n  For the model without the cut:", what, cut[[1L]]$vars, cut[[1L]]$from), refit_lines(g, method), wrap)
  }
  ok_lik <- if (isTRUE(allow_marginal)) isTRUE(caps$has_marginal_lik) || fit_maximises(f) else fit_maximises(f)
  if (!ok_lik) result_stop(sprintf("%s needs a maximum, and %s() does not give one.", what, method$name), refit_lines(g, method), wrap)
  if (fit_maximises(f)) check_overfit(f, what)
  check_converged(f, what)
  if (ml_only && !identical(method$objective, "ml")) {
    runs <- grep("objective = \"ml\"|prior = FALSE", refit_lines(g, method, "ml", drop = character()), value = TRUE)
    result_stop(sprintf("%s needs the maximum of the likelihood; the fit is a posterior mode.", what), runs, wrap)
  }
  invisible(TRUE)
}

#' @rdname graph_results
#' @export
logLik.jaba_graph_fit <- function(object, ...) {
  check_likelihood(object, "logLik()", allow_marginal = TRUE)
  out <- NextMethod()
  attr(out, "nobs") <- stats::nobs(object)
  out
}

#' @rdname graph_results
#' @details `nobs()`, `BIC()` and `anova()` use the number of independent units with data, such as persons. When a variable
#'   links all of them (persons and items both integrated out), they use the largest number of units of one integrated
#'   variable. Without integrated variables it is the number of observed values. `BIC()` prints the number. For several fits
#'   it is the smallest one, so that all use the same.
#' @export
nobs.jaba_graph_fit <- function(object, ...) graph_nobs(graph_of(object))$n

# How many independent units have data, and which column that is. Counting at the declaration level is preferred, to avoid
# eagerly expanding the row-level IR for nobs()
graph_nobs <- function(g) {
  has_censor <- any(vapply(g$nodes, \(x) !is.null(x$censor), logical(1)))
  out <- graph_with(g, c("integrate_out", "condition_out"))
  if (!has_censor && is.null(g$coords)) {
    obs_nodes <- Filter(\(x) isTRUE(x$observed), g$nodes)
    if (length(out) == 0L && length(obs_nodes) > 0L) {
      sz <- graph_size(g)
      n_tot <- sum(vapply(names(obs_nodes), \(nm) as.integer(sz[[nm]]$observed), integer(1)))
      return(list(n = as.integer(n_tot), what = "observed values"))
    }
    cols <- graph_columns(g)
    if (length(out) > 0L && length(obs_nodes) == 1L &&
        all(vapply(out, \(v) length(cols[[v]]) == 1L && cols[[v]] %in% names(g$data), logical(1)))) {
      y_nm <- names(obs_nodes)[1L]
      y_val <- g$data[[y_nm]]
      ok <- !is.na(y_val)
      counts <- vapply(out, \(v) length(unique(g$data[[cols[[v]]]][ok])), integer(1))
      best <- which.max(counts)
      if (counts[best] > 1L) {
        return(list(n = as.integer(counts[best]), what = cols[[out[best]]]))
      }
    }
  }
  ir <- graph_ir(g)
  dist <- vapply(ir$decls, `[[`, "", "dist")[ir$row_decl]
  row <- which(ir$row_obs & ir$row_stoch)
  # The censoring line is only another way to write y; it is not counted separately when y is observed
  cens <- row[dist[row] %in% "dinterval"]
  if (length(cens) > 0L) {
    seen <- vapply(cens, \(k) any(ir$row_obs[setdiff(ir_neighbours(ir, k, "up"), k)]), NA)
    row <- setdiff(row, cens[seen])
  }
  rows <- list(n = length(row), what = "observed values")
  out <- graph_with(g, c("integrate_out", "condition_out"))
  if (length(out) == 0L) return(rows)
  whole <- vapply(out, \(v) dist_is_discrete(g$nodes[[v]]$dist), NA)
  count <- function(k) {
    gid <- ir_unit_labels(ir, out[k & !whole], out[k & whole])$unit_gid[row]
    c(length(unique(gid[!is.na(gid)])), sum(is.na(gid)))
  }
  cols <- graph_columns(g)
  name <- \(j) if (length(cols[[out[j]]]) == 1L) cols[[out[j]]] else sprintf("units of `%s`", out[j])
  all <- count(rep(TRUE, length(out)))
  each <- vapply(seq_along(out), \(j) count(seq_along(out) == j)[1L], 1)
  if (all[1L] > 1L) {
    same <- which(each == all[1L])
    return(list(n = as.integer(sum(all)), what = if (all[2L] > 0L || length(same) == 0L) "independent units" else name(same[1L])))
  }
  if (max(each) > 1) list(n = as.integer(max(each)), what = name(which.max(each))) else rows
}

# Several models can be compared only with the same n: the one without integrated variables would count the rows
common_nobs <- function(fits) {
  n <- lapply(fits, \(f) graph_nobs(graph_of(f)))
  n[[which.min(vapply(n, `[[`, 1L, "n"))]]
}

#' @rdname graph_results
#' @export
AIC.jaba_graph_fit <- function(object, ..., k = 2) {
  check_information(object, ..., what = "AIC()")
  fits <- graph_fits(list(object, ...), "AIC()")
  information_table(fits, k, "AIC", substitute(list(object, ...)))
}

graph_fits <- function(fits, what) {
  if (!all(vapply(fits, inherits, NA, "jaba_graph_fit"))) stop(sprintf("%s: every fit must come from fit() of a graph", what), call. = FALSE)
  fits
}

# One model gives one number, several give a table
information_table <- function(fits, k, name, call) {
  ll <- lapply(fits, stats::logLik)
  df <- vapply(ll, \(l) as.numeric(attr(l, "df")), 1)
  value <- -2 * vapply(ll, as.numeric, 1) + k * df
  if (length(fits) == 1L) return(value)
  out <- data.frame(df = df, value, row.names = fit_labels(call, length(fits)))
  stats::setNames(out, c("df", name))
}

#' @rdname graph_results
#' @export
BIC.jaba_graph_fit <- function(object, ...) {
  check_information(object, ..., what = "BIC()")
  fits <- graph_fits(list(object, ...), "BIC()")
  n <- common_nobs(fits)
  message(sprintf("BIC uses n = %d (%s).", n$n, n$what))
  information_table(fits, log(n$n), "BIC", substitute(list(object, ...)))
}

fit_labels <- function(call, n) {
  shown <- as.list(call)[-1L]
  make.unique(vapply(seq_len(n), \(i) if (is.name(shown[[i]])) as.character(shown[[i]]) else sprintf("fit %d", i), ""))
}

check_information <- function(object, ..., what) {
  fits <- Filter(\(f) inherits(f, "jaba_graph_fit"), list(object, ...))
  for (f in fits) check_likelihood(f, what)
  if (identical(method_of(object)$objective, "map")) message(sprintf("%s at the posterior mode: the log-likelihood does not include the priors.", what))
  for (f in fits[-1L]) check_comparison(object, f, what)
  for (f in fits) graph_note_maximised(graph_of(f), what)
}

#' @rdname graph_results
#' @export
anova.jaba_graph_fit <- function(object, ...) {
  fits <- list(object, ...)
  graph_fits(fits, "anova()")
  for (f in fits) check_likelihood(f, "anova()", ml_only = TRUE)
  if (length(fits) < 2L) stop("anova(): give two or more fits, for example anova(f0, f1)", call. = FALSE)
  for (f in fits[-1L]) check_comparison(object, f, "anova()")
  label <- fit_labels(substitute(list(object, ...)), length(fits))
  ll <- lapply(fits, stats::logLik)
  npar <- vapply(ll, \(l) as.numeric(attr(l, "df")), 1)
  o <- order(npar)
  npar <- npar[o]
  label <- label[o]
  value <- vapply(ll, as.numeric, 1)[o]
  df <- c(NA, diff(npar))
  chisq <- c(NA, 2 * diff(value))
  low <- which(df > 0 & chisq < -1e-6 * (1 + abs(value)))
  for (i in low) {
    warning(sprintf("anova(): `%s` has more parameters than `%s` and a lower log-likelihood (%.4f, %.4f). One of them did not reach its maximum, or the models are not nested.",
      label[i], label[i - 1L], value[i], value[i - 1L]), call. = FALSE)
  }
  chisq[c(1L, low, which(df == 0))] <- NA
  chisq <- pmax(chisq, 0)
  n <- common_nobs(fits)
  structure(data.frame(npar = npar, logLik = value, AIC = -2 * value + 2 * npar, BIC = -2 * value + log(n$n) * npar, Chisq = chisq, Df = df,
    `Pr(>Chisq)` = stats::pchisq(chisq, ifelse(is.na(chisq), NA, df), lower.tail = FALSE), row.names = label, check.names = FALSE),
    heading = c(sprintf("Likelihood ratio tests. BIC uses n = %d (%s)", n$n, n$what),
      if (any(df == 0, na.rm = TRUE)) "Fits with the same number of parameters are not tested against each other", ""),
    class = c("anova", "data.frame"))
}

#' @rdname graph_results
#' @export
vcov.jaba_graph_fit <- function(object, ...) {
  check_errors(object, "vcov()")
  out <- NextMethod()
  keep <- not_integrated(object, rownames(out))
  out[keep, keep, drop = FALSE]
}

#' @rdname graph_results
#' @details `coef()`, `vcov()` and `confint()` do not list the variables that were integrated out. Use `predict()` for them.
#' @export
coef.jaba_graph_fit <- function(object, ...) {
  out <- NextMethod()
  if (is.null(names(out))) out else out[not_integrated(object, names(out))]
}

#' @rdname graph_results
#' @details `summary()` lists the same elements as `coef()`, and a line below the table names the variables that are left out.
#'   `summary(f, pars = "theta")` shows them.
#' @param pars Variables (`"b"`), elements (`"b[2]"`) or positions; by default all that were not integrated out.
#' @export
summary.jaba_graph_fit <- function(object, pars = NULL, ...) {
  ask <- if (is.null(pars)) listed_pars(object)
  out <- if (is.null(ask)) NextMethod() else NextMethod(pars = ask)
  if (is.null(pars)) leave_out(object, out, if (!is.null(ask)) colnames(object$draws)) else out
}

# After a sampler only the listed columns are summarised, which saves the time for thousands of persons. NULL: nothing to choose
listed_pars <- function(f) {
  all <- colnames(f$draws)
  keep <- not_integrated(f, all)
  if (!is.null(all) && any(keep) && !all(keep)) all[keep]
}

# The table `out` without the variables that were integrated out, and a line that names them. all: the elements of the fit, when `out` has
# only some of them
leave_out <- function(f, out, all = NULL) {
  if (is.null(out$par)) return(out)
  hidden <- setdiff(all %||% out$par, out$par[not_integrated(f, out$par)])
  if (length(hidden) == 0L) return(out)
  var <- sub("\\[.*$", "", hidden)
  lines <- vapply(unique(var), \(v) sprintf("`%s` (%d value%s) is not listed: %ssummary(f, pars = \"%s\").", v, sum(var == v), if (sum(var == v) == 1L) "" else "s",
    if (fit_maximises(f)) "" else sprintf("predict(f, type = \"%s\"), or ", v), v), "", USE.NAMES = FALSE)
  more <- attributes(out)
  out <- out[!out$par %in% hidden, , drop = FALSE]
  rownames(out) <- NULL
  for (a in setdiff(names(more), c("names", "row.names", "class"))) attr(out, a) <- more[[a]]
  attr(out, "note") <- c(attr(out, "note"), lines)
  out
}

# The modes of laplace() are not parameters
not_integrated <- function(f, names) {
  if (is.null(names)) return(TRUE)
  !sub("\\[.*$", "", sub("^(alr|chol)\\((.*)\\)$", "\\2", names)) %in% graph_with(graph_of(f), "integrate_out")
}

#' @rdname graph_results
#' @export
confint.jaba_graph_fit <- function(object, parm, level = 0.95, ...) {
  check_errors(object, "confint()")
  g <- graph_of(object)
  made <- if (!missing(parm) && is.character(parm)) Filter(\(v) identical(g$nodes[[v]]$op, "<-"), intersect(parm, names(g$nodes)))
  if (length(made) > 0L) {
    if (length(made) < length(parm)) stop("confint(): ask for variables of `<-` lines and other parameters in separate calls", call. = FALSE)
    return(do.call(rbind, lapply(made, \(v) derived_limits(object, v, level))))
  }
  out <- NextMethod()
  out[not_integrated(object, rownames(out)), , drop = FALSE]
}

# Quantities written with <-: for sampling, compute them draw by draw and take quantiles. For a maximum use the delta
# method, with derivatives from central differences
derived_limits <- function(f, v, level) {
  g <- graph_of(f)
  lost <- intersect(graph_all_roots(g, v), graph_with(g, "integrate_out"))
  if (length(lost) > 0L) stop(sprintf("confint(): `%s` reads `%s`, which was integrated out", v, lost[1L]), call. = FALSE)
  ir <- graph_ir(g)
  plan <- sim_plan(ir)
  given <- setdiff(graph_unknown(g), graph_with(g, "integrate_out"))
  # Recompute only the <- lines
  drawn <- unlist(lapply(Filter(\(x) x$op == "~", g$nodes), `[[`, "vars"), use.names = FALSE)
  compute <- function(at) {
    values <- ir$values
    for (u in given) values[[u]][] <- as.numeric(at[[u]])
    as.vector(sim_once(ir, plan, values, drawn, g$model$env %||% baseenv())[[v]])
  }
  side <- c((1 - level) / 2, (1 + level) / 2)
  if (fit_maximises(f)) {
    at <- fit_values(f)[[1L]]
    V <- stats::vcov(f)
    same <- \(x) gsub(" ", "", x, fixed = TRUE)
    where <- do.call(rbind, lapply(given, \(u) data.frame(var = u, elem = seq_along(at[[u]]), name = same(ir_elem_names(ir, u, seq_along(at[[u]]))))))
    where <- where[match(same(rownames(V)), where$name), ]
    if (anyNA(where$elem)) stop(sprintf("confint(): there is no covariance on the scale of the variables that `%s` reads", v), call. = FALSE)
    h <- pmax(1e-4 * sqrt(diag(V)), 1e-8, na.rm = TRUE)
    J <- vapply(seq_along(h), \(j) {
      move <- \(s) {
        x <- at
        x[[where$var[j]]][where$elem[j]] <- x[[where$var[j]]][where$elem[j]] + s * h[j]
        compute(x)
      }
      (move(1) - move(-1)) / (2 * h[j])
    }, numeric(length(compute(at))))
    J <- matrix(J, ncol = length(h))
    free <- is.na(unlist(Map(\(u, i) graph_held(g, u)[i], where$var, where$elem)))  # an element held by fix() has no covariance
    J <- J[, free, drop = FALSE]
    V <- V[free, free, drop = FALSE]
    out <- compute(at) + outer(sqrt(pmax(rowSums((J %*% V) * J), 0)), stats::qnorm(side))
  } else {
    worlds <- fit_worlds(f)
    x <- vapply(seq_len(worlds$n), \(i) compute(worlds$values(i)), numeric(prod(ir$vars[[v]]$dims)))
    out <- t(apply(matrix(x, ncol = worlds$n), 1L, stats::quantile, probs = side, names = FALSE))
  }
  dimnames(out) <- list(predict_names(ir, v, nrow(out)), sprintf("%s %%", format(100 * side, trim = TRUE, digits = 3)))
  out
}

#' Several starting points
#'
#' For engine packages. `variational(starts = )` of jaba.torch and `ecm(starts = )` of jaba.rcpp keep the fit with the highest value.
#' The fit has a table `starts` with one row per start: its `value`, whether it `converged`, and which one was `kept`.
#' `starts_text()` says how many of them reached the highest value, and `starts_report()` gives a message when only one did.
#' @param starts The table, or `NULL`.
#' @return `starts_text()` a string, or `NULL` for one start.
#' @keywords internal
#' @export
starts_text <- function(starts) {
  if (NROW(starts) < 2L) return(NULL)
  top <- starts$value[starts$kept]
  out <- sprintf("the highest value was reached by %d of %d starts", starts_at_top(starts), nrow(starts))
  lost <- sum(!starts$converged)
  if (lost == 0L) return(out)
  higher <- max(-Inf, starts$value[!starts$converged], na.rm = TRUE) > top + 0.01 && starts$converged[starts$kept]
  paste0(out, sprintf("; %d did not converge%s", lost, if (higher) ", and ended higher" else ""))
}

# Two fits are the same maximum when their values differ by less than 0.01
starts_at_top <- function(starts) sum(starts$value > starts$value[starts$kept] - 0.01 & starts$converged == starts$converged[starts$kept], na.rm = TRUE)

#' @rdname starts_text
#' @export
starts_report <- function(starts) {
  if (NROW(starts) > 1L && starts$converged[starts$kept] && starts_at_top(starts) == 1L) {
    message(sprintf("Only 1 of %d starts reached the highest value, so there may be a higher one: try starts = %d.", nrow(starts), 5L * nrow(starts)))
  }
}

# Without convergence it is not at the maximum, and neither the standard errors nor the log-likelihood mean anything
check_converged <- function(f, what) {
  ok <- f$converged %||% if (!is.null(f$convergence)) f$convergence == 0
  if (!isFALSE(ok)) return(invisible())
  m <- method_of(f)
  rounds <- f$iterations
  code <- graph_code(graph_of(f)$actions)
  # Stopped before reaching the limit: more rounds do not help
  if (m$name == "ecm" && length(rounds) == 1L && rounds < (m$args$max_iter %||% Inf) - 1) {
    classes <- Filter(\(v) dist_is_discrete(graph_of(f)$nodes[[v]]$dist), graph_with(graph_of(f), "integrate_out"))
    graph_stop(sprintf("%s needs a converged fit; this one stopped after %d rounds, and more rounds do not help.", what, as.integer(rounds)),
      more = if (length(classes) > 0L) "Give `init` with different values for each class: ecm(init = list(...)). The warning of fit() says why it stopped." else
        "The warning of fit() says why it stopped. Often integral = quadrature(), or another `init`, helps.")
  }
  graph_stop(sprintf("%s needs a converged fit%s.", what, if (length(rounds) == 1L) sprintf("; this one stopped after %d rounds", as.integer(rounds)) else ""),
    if (m$name == "ecm") sprintf("fit(%s, %s)", code, method_code(m, max_iter = max(5000, 10 * (m$args$max_iter %||% 0)), init = quote(f))) else
      sprintf("fit(%s, gibbs(draws = 8000, warmup = 4000))", code), "Here `f` is this fit.")
}

check_errors <- function(f, what) {
  if (!fit_maximises(f)) return(invisible())
  check_converged(f, what)
  if (quantile_outcome(graph_of(f))) {
    drop <- c("integrate_out", "profile_out")
    result_stop(sprintf("%s() has no standard errors for asymmetric_laplace(): the kink makes the curvature unusable.", method_of(f)$name),
      sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% drop, graph_of(f)$actions))), sub("()", "(%s)", what, fixed = TRUE))
  }
  check_overfit(f, what)
}

estfun.jaba_graph_fit <- function(x, ...) {
  check_likelihood(x, "estfun()", ml_only = TRUE)
  need_ecm(x, "estfun()")
  NextMethod()
}

bread.jaba_graph_fit <- function(x, ...) {
  check_likelihood(x, "bread()", ml_only = TRUE)
  need_ecm(x, "bread()")
  NextMethod()
}

need_ecm <- function(f, what) {
  if (method_of(f)$name == "ecm") return(invisible())
  graph_stop(sprintf("%s is not available after %s() yet.", what, method_of(f)$name), sprintf("fit(%s, ecm(objective = \"ml\"))", graph_code(graph_of(f)$actions)))
}

#' Leave-one-out cross-validation of a fit
#'
#' `loo::loo()` and `loo::waic()` need draws of the posterior: they work after `gibbs()` and after `nuts()`. Both are computed by
#' jaba.rcpp, which integrates the latent variables of the persons out at every draw; its help page `jaba-loo` has the arguments. After
#' `nuts()` the model must therefore be one that `gibbs()` takes.
#'
#' @param x A fit of [fit()][fit.jaba_graph].
#' @param ... Arguments for jaba.rcpp, such as `type` and `n_draws`, and for the package loo.
#' @return The objects of the package loo.
#' @name loo.jaba_graph_fit
#' @exportS3Method loo::loo
loo.jaba_graph_fit <- function(x, ...) {
  need_draws(x, "loo()")
  NextMethod()
}

#' @rdname loo.jaba_graph_fit
#' @exportS3Method loo::waic
waic.jaba_graph_fit <- function(x, ...) {
  need_draws(x, "waic()")
  NextMethod()
}

need_draws <- function(f, what) {
  name <- method_of(f)$name
  if (!name %in% c("gibbs", "nuts")) {
    graph_stop(sprintf("loo() and waic() are not available after %s().", name),
      sprintf("loo::%s(fit(%s, gibbs()))", sub("()", "", what, fixed = TRUE), graph_code(graph_of(f)$actions)))
  }
  # Loading jaba.rcpp registers its methods
  if (!requireNamespace("jaba.rcpp", quietly = TRUE)) {
    graph_stop(sprintf("%s after %s() needs the package jaba.rcpp, which is not installed.", what, name),
      more = "remotes::install_github(\"jiewenTsai/jaba.rcpp\") installs it.")
  }
}

# Two fits must have the same objective and the same data before their AIC can be compared or a likelihood ratio test done
check_comparison <- function(f0, f1, what) {
  g <- list(graph_of(f0), graph_of(f1))
  m <- list(method_of(f0), method_of(f1))
  if (!identical(m[[1L]]$objective, m[[2L]]$objective)) {
    graph_stop(sprintf("One fit used objective = \"%s\" and the other \"%s\", so their %s cannot be compared.",
      m[[1L]]$objective %||% "NULL", m[[2L]]$objective %||% "NULL", sub("()", "", what, fixed = TRUE)),
      more = "Fit both with the same objective.")
  }
  get_dat <- \(h) if (is.null(h$coords)) h$data else graph_data(h)
  seen <- lapply(g, \(h) Filter(\(x) isTRUE(x$observed), h$nodes))
  plain <- \(x) if (is.numeric(x) || is.logical(x)) as.numeric(x) else as.vector(x)
  y <- lapply(1:2, \(i) lapply(stats::setNames(nm = names(seen[[i]])), \(v) plain(get_dat(g[[i]])[[v]])))
  if (!identical(y[[1L]][order(names(y[[1L]]))], y[[2L]][order(names(y[[2L]]))])) {
    graph_stop("The two fits use different data, or the same rows in a different order.", more = "Fit both models to the same rows in the same order.")
  }
  # Index columns with the same name must group the same rows together. If only the numbering differs, that is fine
  cols <- lapply(g, \(h) unique(unlist(graph_columns(h))))
  for (v in intersect(cols[[1L]], cols[[2L]])) {
    x <- lapply(g, \(h) as.vector(get_dat(h)[[v]]))
    if (length(x[[1L]]) == 0L || length(x[[2L]]) == 0L) next
    if (!identical(match(x[[1L]], unique(x[[1L]])), match(x[[2L]], unique(x[[2L]])))) {
      graph_stop(sprintf("The two fits group the rows in different ways: `%s` is not the same in both.", v), more = "Fit both models to the same rows in the same order.")
    }
  }
  treated <- lapply(g, graph_treated)
  by <- \(i, do) names(treated[[i]])[treated[[i]] == do]
  if (!setequal(by(1L, "condition_out"), by(2L, "condition_out"))) {
    v <- c(setdiff(by(1L, "condition_out"), by(2L, "condition_out")), setdiff(by(2L, "condition_out"), by(1L, "condition_out")))[1L]
    graph_stop(sprintf("The two fits have different targets: `%s` is conditioned out in only one of them.", v), more = "Treat it in the same way in both graphs.")
  }
  both <- intersect(graph_unknown(g[[1L]]), graph_unknown(g[[2L]]))
  for (v in both) if (xor(v %in% by(1L, "integrate_out"), v %in% by(2L, "integrate_out"))) {
    graph_stop(sprintf("`%s` was maximised in one fit and integrated out in the other, so their %s cannot be compared.", v, sub("()", "", what, fixed = TRUE)),
      more = "Treat it in the same way in both graphs.")
  }
  lap <- lapply(1:2, \(i) Filter(\(v) identical(graph_integrals(g[[i]], m[[i]]$integral)[[v]]$name, "laplace"), intersect(both, by(i, "integrate_out"))))
  if (!setequal(lap[[1L]], lap[[2L]])) {
    v <- c(setdiff(lap[[1L]], lap[[2L]]), setdiff(lap[[2L]], lap[[1L]]))[1L]
    graph_stop(sprintf("One fit used laplace() for `%s` and the other did not. The Laplace error changes %s.", v, sub("()", "", what, fixed = TRUE)), more = "Use the same integration method in both fits.")
  }
}
