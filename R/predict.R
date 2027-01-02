# Prediction: write the fit as several sets of "values of all variables" with weights, compute the means along the graph
# under each set, and then take the weighted mean.
# For ecm() a set is one integration node, and the weights differ by person; for sampling a set is one draw, and the
# weights are equal

# The mean when truncated to (lo, hi). Computed on the side with the smaller tail, so it is also accurate when the bounds
# are far from the mean
mean_log_diff <- function(a, b) a + log1p(-exp(pmin(b - a, 0)))
mean_z_logp <- function(a, b) ifelse(a > 0, mean_log_diff(stats::pnorm(a, lower.tail = FALSE, log.p = TRUE), stats::pnorm(b, lower.tail = FALSE, log.p = TRUE)),
  mean_log_diff(stats::pnorm(b, log.p = TRUE), stats::pnorm(a, log.p = TRUE)))
mean_inside <- list(
  dnorm = \(n, a, lo, hi) {
    l <- rep_len((lo - a$mean) / a$sd, n)
    h <- rep_len((hi - a$mean) / a$sd, n)
    p <- mean_z_logp(l, h)
    z <- exp(stats::dnorm(l, log = TRUE) - p) - exp(stats::dnorm(h, log = TRUE) - p)
    pmin(pmax(rep_len(a$mean, n) + a$sd * z, lo), hi)
  },
  dlnorm = \(n, a, lo, hi) {
    l <- rep_len((log(pmax(lo, 0)) - a$meanlog) / a$sdlog, n)
    h <- rep_len((log(hi) - a$meanlog) / a$sdlog, n)
    pmin(pmax(exp(a$meanlog + a$sdlog^2 / 2 + mean_z_logp(l - a$sdlog, h - a$sdlog) - mean_z_logp(l, h)), lo), hi)
  }
)

sim_means <- function(dist, v) {
  inside <- mean_inside[[dist]] %||% \(...) stop(sprintf("predict() is not available for `%s`: the mean of its truncated distribution is not known.", v), call. = FALSE)
  r <- ir_dist(dist)
  # Categories 1 to K: the mean is the mean of the category numbers
  if (!is.null(r$prob)) return(list(run = \(n, a) sum(seq_along(p <- r$prob(a)) * p), whole = FALSE))
  if (is.null(r$mean)) {
    stop(sprintf("predict() is not available for `%s`: the mean of its distribution is not known.%s", v,
      if (startsWith(dist, "d_")) " Give it with register_distribution(mean = )." else ""), call. = FALSE)
  }
  if (is.null(r$vec)) list(run = \(n, a) rep_len(r$mean(n, a), n), whole = TRUE, inside = inside) else list(run = r$mean, whole = FALSE)
}

#' Predictions of a fit
#'
#' `type = "response"` gives the expected value of every answer, averaged over the posterior of each person. The name of a
#' variable gives its posterior mean and SD: `predict(f, type = "theta")` are the scores of the persons.
#'
#' After [fit()] with a maximum the parameters are held at their estimates, so `sd` does not include their uncertainty. After
#' a sampler it does. A variable that was maximised has no SD. For an ordered or unordered answer the expected value is the
#' mean of the category numbers. An answer that is missing in the data also gets a prediction.
#'
#' An observed variable that reads another observed variable is predicted given the observed value of that one. After `censor()`
#' the prediction is the mean without the limits. With `lower =` or `upper =` it is the mean inside the bounds.
#'
#' `newdata` holds the columns that the model reads, for the persons and items of the fit. When an observed variable is read
#' by another one, `newdata` needs its values too. For new persons use [simulate()].
#'
#' @param object A fit from `fit(graph, method)`.
#' @param newdata Named list or data frame with new rows, or `NULL` for the rows of the data.
#' @param type `"response"`, or the name of a variable of the model.
#' @param method Which score of a person `type = "theta"` gives after [fit()] with `ecm()`: the posterior mean (`"mean"`), Warm's
#'   weighted likelihood estimate (`"wle"`), the mode under the Jeffreys prior (`"jeffreys"`), or the posterior mode
#'   (`"map"`). The last three need one latent variable with one value per person.
#' @param ... Not used.
#' @return For `"response"` a vector, or a named list of them when the model has several observed variables. For a variable a
#'   data frame with one row per value: `mean` and `sd` (`estimate` and `se` for another `method`), or the probability of each
#'   class when it is a class (`p1`, `p2`, ...).
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' predict(f, type = "theta")
#' predict(f, newdata = list(person = c(1, 1), item = c(3, 4)))
#' }
#' @export
predict.jaba_graph_fit <- function(object, newdata = NULL, type = "response", method = c("mean", "wle", "jeffreys", "map"), ...) {
  if (...length() > 0L) stop("predict(): only `newdata`, `type` and `method` can be given", call. = FALSE)
  method <- match.arg(method)
  g <- graph_of(object)
  sim_check(object, "predict()", profiled = type != "response" || !is.null(newdata))
  known <- names(g$nodes)
  if (!is.character(type) || length(type) != 1L || !type %in% c("response", known)) {
    stop(sprintf("predict(): `type` must be \"response\" or a variable of the model: %s", paste(known, collapse = ", ")), call. = FALSE)
  }
  if (type != "response" && isTRUE(g$nodes[[type]]$observed)) stop(sprintf("predict(): `%s` is observed; use type = \"response\"", type), call. = FALSE)
  if (method != "mean") {
    scores <- if (type %in% graph_with(g, "integrate_out") && is.null(newdata)) fit_scores(object, type, method)
    if (is.null(scores)) {
      stop(sprintf("predict(): method = \"%s\" needs a variable with one value for each person that ecm() integrated out", method), call. = FALSE)
    }
    return(data.frame(scores, row.names = predict_names(graph_ir(g), type, nrow(scores))))
  }
  worlds <- fit_worlds(object)
  if (!is.null(newdata)) g <- predict_graph(g, newdata)
  ir <- graph_ir(g)
  plan <- sim_plan(ir)
  given <- intersect(graph_unknown(graph_of(object)), names(g$nodes))
  out <- if (type == "response") unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE) else type
  # Variables integrated out before sampling: the engine directly records the mean and standard deviation of each person
  scores <- if (type %in% given) fit_scores(object, type)
  if (!is.null(scores)) {
    if (!is.data.frame(scores) && is.list(scores) && all(c("mean", "sd") %in% names(scores))) {
      scores <- data.frame(mean = as.numeric(scores$mean), sd = as.numeric(scores$sd))
    }
    return(data.frame(scores, row.names = predict_names(ir, type, nrow(scores))))
  }
  lost <- setdiff(given, names(worlds$values(1L)))
  if (length(lost) > 0L) {
    graph_stop(sprintf("predict() needs draws of `%s`, and it was integrated out before the draws.", lost[1L]), graph_without(object, lost, "predict(%s)"))
  }
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  # The values come directly from the fit, without computing along the graph
  direct <- type %in% given
  # A variable of the model does not read the outcomes, so their rows are not computed
  if (type != "response") plan$groups <- Filter(\(r) !ir$decls[[ir$row_decl[r[1L]]]]$target %in% seen, plan$groups)
  table <- if (type == "response") sim_means else \(dist, v) list(run = \(n, a) rep(NA_real_, n), whole = FALSE)
  at <- \(s) {
    now <- worlds$values(s)
    if (direct) return(now[out])
    values <- ir$values
    for (v in given) values[[v]][] <- as.numeric(now[[v]])
    sim_once(ir, plan, values, given, g$model$env %||% baseenv(), table, keep = seen)[out]
  }
  first <- at(1L)
  if (direct && g$nodes[[type]]$dist %in% c("categorical", "markov")) return(predict_classes(g, type, worlds))
  weight <- lapply(stats::setNames(nm = out), \(v) predict_weight(ir, v, worlds))
  total <- square <- lapply(first, \(x) x * 0)
  for (s in seq_len(worlds$n)) {
    now <- if (s == 1L) first else at(s)
    for (v in out) {
      w <- if (is.matrix(weight[[v]])) weight[[v]][, s] else weight[[v]][s]
      total[[v]] <- total[[v]] + w * now[[v]]
      square[[v]] <- square[[v]] + w * now[[v]]^2
    }
  }
  if (type == "response") return(if (length(out) == 1L) as.vector(total[[1L]]) else lapply(total, as.vector))
  m <- total[[1L]]
  sd <- sqrt(pmax(square[[1L]] - m^2, 0))
  moves <- if (fit_maximises(object)) any(c(type, graph_all_roots(g, type)) %in% graph_with(g, "integrate_out")) && !is.null(dim(weight[[1L]])) else TRUE
  data.frame(mean = as.vector(m), sd = if (moves) as.vector(sd) else NA_real_, row.names = predict_names(ir, type, length(m)))
}

# The mean of a categorical variable has no meaning; give the probability of each class
predict_classes <- function(g, v, worlds) {
  first <- worlds$values(1L)[[v]]
  weight <- predict_weight(graph_ir(g), v, worlds)
  sets <- lapply(seq_len(worlds$n), \(s) as.vector(worlds$values(s)[[v]]))
  p <- matrix(0, length(first), max(unlist(sets)))
  for (s in seq_len(worlds$n)) {
    at <- cbind(seq_along(first), sets[[s]])
    p[at] <- p[at] + if (is.matrix(weight)) weight[, s] else weight[s]
  }
  colnames(p) <- paste0("p", seq_len(ncol(p)))
  data.frame(p, row.names = predict_names(graph_ir(g), v, length(first)))
}

predict_names <- function(ir, v, n) {
  d <- ir$vars[[v]]$dims
  if (n == 1L) return(v)
  sprintf("%s[%s]", v, if (length(d) > 1L) apply(arrayInd(seq_len(n), d), 1L, paste, collapse = ", ") else seq_len(n))
}

# Which person's weights each value uses. For sampling they are the same for everybody. For ecm() this is read from the
# graph: going upward from each row, to which person the integrated elements that it reads belong.
# worlds$unit: for each integrated variable, which row of the weights each element uses
predict_weight <- function(ir, v, worlds) {
  if (is.null(worlds$weight)) return(rep(1 / worlds$n, worlds$n))
  at <- fit_who(ir, v, worlds)
  out <- worlds$weight[at, , drop = FALSE]
  # Not related to integrated variables: the same in every set
  out[is.na(at), ] <- 0
  out[is.na(at), 1L] <- 1
  out
}

# Which row of the weights each element of variable v belongs to. NA when it is not related to integrated variables
fit_who <- function(ir, v, worlds) {
  who <- rep(NA_integer_, ir_n_rows(ir))
  for (u in names(worlds$unit)) who[ir$def[[u]]] <- worlds$unit[[u]]
  own <- ir$def[[v]]
  open <- !ir$row_stoch
  open[own] <- is.na(who[own])
  link <- ir$edges[open[ir$edges$to], ]
  repeat {
    go <- !is.na(who[link$from]) & is.na(who[link$to])
    if (!any(go)) break
    who[link$to[go]] <- who[link$from[go]]
  }
  both <- !is.na(who[link$from]) & who[link$from] != who[link$to]
  if (any(both)) {
    # Only v itself and the rows upstream of it matter
    up <- c(own, ir_ancestors(ir, own))
    if (any(link$to[both] %in% up)) stop(sprintf("a value of `%s` reads several persons or groups at once, and this result needs one for each row", v), call. = FALSE)
  }
  who[own]
}

# Which axis of node v is read with the index column col. integer(0) when it is never read directly with it
graph_axis <- function(g, v, col) {
  hit <- unlist(lapply(g$nodes, \(x) lapply(Filter(\(r) r$var == v, x$reads), \(r) as.integer(names(r$cols)[r$cols == col]))), use.names = FALSE)
  unique(hit)
}

# Put in the new rows. The sizes (N, J) and the numbers of persons and items stay as before
predict_graph <- function(g, newdata) {
  if (!is.list(newdata) || is.null(names(newdata))) stop("predict(): `newdata` must be a data frame or a list with names", call. = FALSE)
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  n <- unique(lengths(g$data[seen]))
  if (length(n) != 1L || any(vapply(g$data[seen], \(y) length(dim(y)) > 1L, NA))) {
    stop("predict(): `newdata` needs a model in which all observed variables have the same rows", call. = FALSE)
  }
  reads <- unique(unlist(lapply(g$nodes, \(x) c(all.vars(x$rhs), all.vars(x$lhs)))))
  # Columns with one value per row are read directly (x). Those read with an index (x[person]) have one value per person or
  # per item and stay as in the fit
  cols <- unlist(lapply(g$nodes, \(x) lapply(c(x$lhs, x$rhs), graph_reads, names(g$data))), recursive = FALSE)
  cols <- unlist(cols, recursive = FALSE)
  bare <- unique(unlist(lapply(cols, \(r) if (length(r$index) == 0L) r$var)))
  by_row <- setdiff(intersect(names(Filter(\(x) NROW(x) == n, g$data)), intersect(reads, bare)), seen)
  for (r in cols) if (!r$var %in% c(by_row, seen) && length(r$cols) > 0L && !is.null(newdata[[r$var]]) &&
    !isTRUE(all.equal(as.vector(newdata[[r$var]]), as.vector(g$data[[r$var]])))) {
    stop(sprintf("predict(): the model reads `%s` with the index %s, so it has the values of the fit. Leave it out of `newdata`", r$var, r$cols[1L]), call. = FALSE)
  }
  # Observed variables that other nodes read need new values
  read <- intersect(seen, unlist(lapply(g$nodes, \(x) vapply(x$reads, `[[`, "", "var"))))
  for (v in read) if (is.null(newdata[[v]]) || anyNA(newdata[[v]])) {
    stop(sprintf("predict(): `newdata` needs the values of `%s`, because another variable of the model reads it", v), call. = FALSE)
  }
  by_row <- c(by_row, read)
  lost <- setdiff(by_row, names(newdata))
  if (length(lost) > 0L) stop(sprintf("predict(): `newdata` has no column `%s`, which the model reads for every row", lost[1L]), call. = FALSE)
  m <- unique(vapply(newdata[by_row], NROW, 1L))
  if (length(m) != 1L) stop("predict(): the columns of `newdata` must have the same number of rows", call. = FALSE)
  data <- g$data
  index <- unique(unlist(lapply(g$nodes, \(x) lapply(x$reads, `[[`, "cols")), use.names = FALSE))
  for (v in by_row) {
    if (v %in% index) {
      new <- setdiff(unique(as.vector(newdata[[v]])), unique(as.vector(g$data[[v]])))
      if (length(new) > 0L) {
        if (any(seen %in% names(newdata)) && any(!is.na(unlist(as.list(newdata)[intersect(seen, names(newdata))])))) {
          graph_stop(sprintf("`newdata` has answers of new units (%s = %s), and predict() would ignore them.", v, new[1L]),
            more = sprintf("Fit the model to data that include %s %s.", v, new[1L]))
        }
        graph_stop(sprintf("`newdata` has %s = %s, which is not in the fit.", v, new[1L]), more = "For new units use simulate().")
      }
    }
    data[[v]] <- predict_coded(newdata[[v]], g$data[[v]], v)
  }
  # The responses are not used; they only need legal values so that the graph can be built
  for (y in setdiff(seen, read)) data[[y]] <- rep_len(g$data[[y]][!is.na(g$data[[y]])], m)
  out <- jaba_graph(g$model, data, g$coords)
  out$actions <- g$actions
  out
}

# The new columns keep the original coding. Factors and character columns are matched by label, not by their own numbers
predict_coded <- function(new, old, v) {
  if (is.character(old)) return(as.character(new))
  text <- is.factor(new) || is.character(new)
  if (!is.factor(old) && !text) return(new)
  out <- if (is.factor(old)) factor(as.character(new), levels = levels(old)) else suppressWarnings(as.numeric(as.character(new)))
  bad <- is.na(out) & !is.na(new)
  if (any(bad)) stop(sprintf("predict(): `newdata$%s` has the value %s, which is not in the data of the fit", v, as.character(new)[which(bad)[1L]]), call. = FALSE)
  out
}

# The same fit, but without integrating v out first
graph_without <- function(f, v, wrap) {
  a <- lapply(graph_of(f)$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, v))))
  sprintf(wrap, sprintf("fit(%s, %s)", graph_code(Filter(\(a) length(a$vars) > 0L, a)), method_code(method_of(f))))
}

#' @rdname fit_values
#' @param v Name of a latent variable, in quotes: `"theta"`.
#' @details `fit_scores()` gives a data frame with `mean` and `sd` of every element of `v`, when the engine kept them without
#'   draws of `v`, and `NULL` otherwise. For another `method` of `predict()` it has `estimate` and `se`.
#' @export
fit_scores <- function(f, v, method = "mean") UseMethod("fit_scores")

#' @exportS3Method
fit_scores.jaba_graph_fit <- function(f, v, method = "mean") {
  if (missing(v) || !is.character(v) || length(v) != 1L || !v %in% names(graph_of(f)$nodes)) {
    stop("fit_scores(): `v` is the name of a latent variable in quotes, such as \"theta\". predict(f, type = \"theta\") gives the scores ",
      "of every kind of fit.", call. = FALSE)
  }
  NextMethod()
}

#' @exportS3Method
fit_scores.default <- function(f, v, method = "mean") NULL

#' @rdname fit_values
#' @details `fit_worlds()` gives the fit as sets of values of all variables: a list with `n`, the function `values(s)` for
#'   set `s`, and `weight`, a matrix with one row per person and one column per set, or `NULL` when all sets have the same
#'   weight for everybody. `unit` is a named list: for every variable that was integrated out, the row of `weight` that each of
#'   its elements uses.
#' @export
fit_worlds <- function(f) UseMethod("fit_worlds")

#' @exportS3Method
fit_worlds.jaba_graph_fit <- function(f) NextMethod()

#' @exportS3Method
fit_worlds.default <- function(f) {
  g <- graph_of(f)
  m <- method_of(f)
  graph_stop(sprintf("predict(), person_fit() and reliability() are not available after %s() yet.", m$name),
    if (fit_maximises(f)) sprintf("fit(%s, ecm(%s))", graph_code(g$actions), if (identical(m$objective, "ml")) "objective = \"ml\"" else "") else
      sprintf("fit(%s, gibbs())", graph_code(g$actions)))
}
