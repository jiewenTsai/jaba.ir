# Actions that change the graph: the model stays the same, and they decide how each unknown is treated. The graph records
# a sequence of actions, in the order in which the user wrote them

#' Decide how each unknown is treated
#'
#' These functions change what a fit computes, not the model. Each returns a new graph; the one you gave stays as it was.
#' The graph keeps the actions in the order you wrote them, and `print()` shows them.
#'
#' * `integrate_out()` averages over all values of the variables. A discrete variable is summed over its categories.
#' * `profile_out()` makes the variables ordinary parameters: no one integrates them out for each unit. A method that maximises puts them at
#'   their best value, together with the other parameters; `variational()` with a distribution for the parameters gives them one too. It must
#'   be the last action.
#' * `condition_out()` conditions on the sufficient statistic of the variable (conditional maximum likelihood).
#' * `cut_from()` estimates variables without the information of one outcome, whose name comes last: `cut_from(g, a, b, time)`. `gibbs()` leaves that outcome out of the step of the
#'   variable; `variational()` fits the model without the outcome first, and then the rest given that answer. The result is not
#'   the posterior of the model.
#' * `given()` holds variables at what another fit says about them, with its uncertainty, and estimates the rest. The other fit can be
#'   the measurement model of a structural model, or the calibration of an item bank. `variational()` does this.
#' * `undo()` takes back what an action, or `|> latent()` in the model, says about the variables: they are plain unknowns again.
#'   For example, `undo(g, theta)` before a sampler that is to draw `theta`.
#'
#' @section Latent classes:
#' The likelihood of a model with latent classes often has several maxima. `variational()` and `ecm()` therefore try 10 starting
#' points and say how many of them reached the highest value. When only one did, use more: `starts = 50`.
#'
#' The labels of the classes are a question of their own, and more starts do not answer it. In a cognitive diagnosis model the value
#' 1 of an attribute means mastery, but a model that gives each group of persons a success probability of its own, such as the
#' G-DINA model with the identity link, has the same likelihood when 0 and 1 change places. Write into the model what the labels
#' mean:
#' * guessing and slipping: `g ~ beta(1, 4, dim = J)` and `s ~ beta(1, 4, dim = J)`, not `beta(1, 1)`;
#' * effects of an attribute: `d ~ half_normal(2, dim = J)`, so mastery cannot lower the probability;
#' * one probability per group: `p ~ beta(1 + m, 2 - m, dim = M)`, where the data column `m` is the share of the attributes of
#'   the item that the group has.
#'
#' The first start is at the means of these priors, also with maximum likelihood, and the labels follow from it. To check them, see
#' that the probability of mastery from `predict()` goes up with the total score.
#'
#' @param g A graph from [jaba_graph()].
#' @param ... Names of variables, without quotes. For `cut_from()` the last one is the outcome.
#' @return A graph.
#' @examples
#' rasch <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' d <- list(y = c(1, 0, 1, 1), person = c(1, 1, 2, 2), item = c(1, 2, 1, 2), N = 2, J = 2)
#' jaba_graph(rasch, d) |> integrate_out(theta)
#' @name graph_actions
NULL

#' @rdname graph_actions
#' @export
integrate_out <- function(g, ...) graph_act(g, "integrate_out", graph_names(substitute(list(...))))

#' @rdname graph_actions
#' @export
profile_out <- function(g, ...) graph_act(g, "profile_out", graph_names(substitute(list(...))))

#' @rdname graph_actions
#' @export
condition_out <- function(g, v) graph_act(g, "condition_out", graph_names(substitute(list(v))))

#' @rdname graph_actions
#' @export
cut_from <- function(g, ...) {
  names <- graph_names(substitute(list(...)))
  if (length(names) < 2L) stop("cut_from(): write the variables and then the outcome that they must not learn from, for example cut_from(g, b, time)", call. = FALSE)
  from <- names[length(names)]
  for (v in names[-length(names)]) g <- graph_act(g, "cut_from", v, from = from)
  g
}

#' @rdname graph_actions
#' @param fit A fit of another model, with the same variables.
#' @export
given <- function(g, fit, ...) {
  vars <- graph_names(substitute(list(...)))
  if (!inherits(fit, "jaba_graph_fit")) stop("given(): the second argument must be a fit from fit()", call. = FALSE)
  first <- graph_of(fit)
  for (v in intersect(vars, names(g$nodes))) {
    if (!v %in% graph_unknown(first)) stop(sprintf("given(): the fit has no unknown `%s`; it has %s", v, paste(graph_unknown(first), collapse = ", ")), call. = FALSE)
    a <- graph_size(first)[[v]]$dim
    b <- graph_size(g)[[v]]$dim
    if (!identical(as.integer(a), as.integer(b))) {
      stop(sprintf("given(): `%s` has %s elements in the fit and %s in this model", v, paste(a, collapse = " x "), paste(b, collapse = " x ")), call. = FALSE)
    }
  }
  # If the item names do not match, item 3 may be another item
  for (k in intersect(names(first$coords), names(g$coords))) {
    if (!identical(as.character(first$coords[[k]]), as.character(g$coords[[k]]))) {
      stop(sprintf("given(): the names of `%s` are not the same, or not in the same order, in the fit and in this model", k), call. = FALSE)
    }
  }
  graph_act(g, "given", vars, from = deparse1(substitute(fit)), fit = fit)
}

#' @rdname graph_actions
#' @export
undo <- function(g, ...) {
  vars <- graph_names(substitute(list(...)))
  if (!inherits(g, "jaba_graph")) stop("undo(): the first argument must be a graph from jaba_graph()", call. = FALSE)
  none <- setdiff(vars, names(graph_treated(g)))
  if (length(none) > 0L) {
    done <- names(graph_treated(g))
    stop(sprintf("undo(): nothing was done with `%s`%s", none[1L], if (length(done) > 0L) paste0("; there is ", paste(done, collapse = ", ")) else ""), call. = FALSE)
  }
  for (v in vars) g$nodes[[v]]$mark <- NULL
  g$model$inference[vars] <- NULL
  g$actions <- Filter(\(a) length(a$vars) > 0L, lapply(g$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, vars)))))
  graph_fresh(g)
}

graph_verbs <- c(integrate_out = "integrated out", profile_out = "maximised", condition_out = "conditioned out", cut_from = "drawn without", given = "given")

graph_names <- function(call) {
  out <- vapply(as.list(call)[-1L], \(e) if (is.name(e) && !identical(e, quote(expr = ))) as.character(e) else "", "", USE.NAMES = FALSE)
  if (length(out) == 0L || !all(nzchar(out))) stop("jaba_graph: write the names of the variables without quotes, for example theta", call. = FALSE)
  unique(out)
}

graph_act <- function(g, do, vars, from = NULL, fit = NULL) {
  if (!inherits(g, "jaba_graph")) stop(sprintf("%s(): the first argument must be a graph from jaba_graph()", do), call. = FALSE)
  unknown <- graph_unknown(g)
  for (v in vars) {
    if (!v %in% names(g$nodes)) stop(sprintf("%s(): the model has no variable `%s`; it has %s", do, v, paste(unknown, collapse = ", ")), call. = FALSE)
    if (!v %in% unknown) stop(sprintf("%s(): `%s` is %s, not an unknown of the model", do, v,
      if (g$nodes[[v]]$op == "<-") "computed from others" else "observed"), call. = FALSE)
    done <- graph_treated(g)[v]
    # A cut is allowed before integrating out; nothing else can be repeated
    mark <- g$nodes[[v]]$mark
    if (identical(unname(done), "integrate_out") && do == "integrate_out" && !is.null(mark)) {
      stop(sprintf("integrate_out(): `%s` is already integrated out by `|> %s()` in the model. Leave integrate_out(%s) out.", v, mark, v), call. = FALSE)
    }
    if (!is.na(done)) stop(sprintf("%s(): `%s` is already %s", do, v, graph_verbs[[done]]), call. = FALSE)
  }
  if (do == "cut_from" && !isTRUE(g$nodes[[from]]$observed)) stop(sprintf("cut_from(): `%s` is not an observed variable of the model", from), call. = FALSE)
  action <- c(list(do = do, vars = vars, from = from), if (!is.null(fit)) list(fit = fit))
  last <- Filter(\(a) a$do == "profile_out", g$actions)
  if (length(last) > 0L && do != "profile_out") {
    before <- Filter(\(a) a$do != "profile_out", g$actions)
    graph_stop("profile_out() must be the last action.", graph_code(c(before, list(action), last)))
  }
  g$actions <- c(g$actions, list(action))
  g <- graph_fresh(g)
  if (do == "condition_out") {
    origin <- graph_origin_free_of(g, vars)
    say <- \(v) paste0("`", v, "`", collapse = " and ")
    if (length(origin$loose) > 0L) {
      graph_stop(sprintf("condition_out(%s) leaves the origin of %s free.", vars, say(origin$loose)),
        more = "Fix one item in the model, for example with fix() on its first element.")
    }
    if (!is.null(origin$line)) {
      warning(sprintf("Origin not checked: the line for %s cannot be read, so condition_out(%s) may leave an origin free.", say(graph_line_name(g, origin$line$node)), vars), call. = FALSE)
    }
  }
  g
}

# Sizes, plates and groups are not affected by actions and are kept. The IR must be translated again
graph_fresh <- function(g) {
  keep <- intersect(c("size", "plates", "factors", "data", grep("^groups ", names(g$cache), value = TRUE)), names(g$cache))
  g$cache <- list2env(mget(keep, envir = g$cache), parent = emptyenv())
  g
}

# Which action was used for each treated variable. An old marker in the model text (|> quadrature()) equals
# integrate_out()
graph_treated <- function(g) {
  marked <- names(g$nodes)[vapply(g$nodes, \(x) !is.null(x$mark), NA)]
  out <- stats::setNames(rep("integrate_out", length(marked)), marked)
  for (a in g$actions) out[a$vars] <- a$do
  out
}

#' @rdname graph_method
#' @param do Names of actions.
#' @export
graph_with <- function(g, do) {
  t <- graph_treated(g)
  names(t)[t %in% do]
}

# Write the actions as the code that a user would type
graph_code <- function(actions, start = "g") {
  # Adjacent actions of the same kind are written together
  actions <- Reduce(\(out, a) {
    n <- length(out)
    if (n > 0L && out[[n]]$do == a$do && a$do %in% c("integrate_out", "profile_out")) out[[n]]$vars <- c(out[[n]]$vars, a$vars) else out[[n + 1L]] <- a
    out
  }, actions, list())
  paste(c(start, vapply(actions, \(a) sprintf("%s(%s)", a$do, paste(if (a$do == "given") c(a$from, a$vars) else c(a$vars, a$from), collapse = ", ")), "")), collapse = " |> ")
}

# Message when we stop: the reason, then the lines that can be run
graph_stop <- function(why, run = character(), more = character()) {
  stop(paste(c(why, if (length(run) > 0L) paste("Run:", run), more), collapse = "\n  "), call. = FALSE)
}
