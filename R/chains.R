# What the samplers share (gibbs() of jaba.rcpp and nuts() of jaba.nuts): do the chains agree, and starting values from a fit

#' Chains of a sampler, for the packages of the engines
#'
#' `chains_report()` looks at the element with the largest rank-normalized R-hat (Vehtari et al., 2021). From 1.05 on the chains do
#' not agree. They are in different places when, for this element, the central 95% ranges of the chains fall into groups with an empty gap
#' between them, and the split R-hat inside each chain is below 1.2. More draws do not help then, and the text says what does. A chain in
#' which a continuous element kept one value has not found a place: its step does not move, and the text says so.
#'
#' `start_from_fit()` gives the values of a fit as starting values, one list for each chain, without the variables that the fit
#' integrated out. `check_same_source()` stops when a fit is of another model or of other data.
#'
#' @param draws Matrix of draws, one column per element, chain after chain.
#' @param chain The chain of each row; `NULL` for one chain.
#' @param method `"gibbs"` or `"nuts"`.
#' @param graph The graph of the fit, for the lines to run.
#' @param rhat R-hat of each column, when it is already known.
#' @param near Did the chains start from a fit?
#' @return `chains_report()`: `NULL` when there is nothing to say, else a list: `text`, the message; `element`, the name of the element when
#'   the chains do not agree; `places`, when they are in different places, a data frame with the `chain`, its `place` (1 is the one with
#'   the most chains) and its `mean`.
#' @keywords internal
#' @export
chains_report <- function(draws, chain, method, graph = NULL, rhat = NULL, near = FALSE) {
  chain <- chain %||% rep(1L, nrow(draws))
  rhat <- rhat %||% chains_rhat(draws, chain)
  near <- if (isTRUE(near)) "The chains started near a fit, so R-hat cannot show other solutions."
  worst <- which.max(rhat)
  if (length(worst) == 0L || rhat[[worst]] < 1.05) {
    return(if (!is.null(near)) list(text = sprintf("%s(): %s", method, near)))
  }
  element <- colnames(draws)[worst]
  by_chain <- split(draws[, worst], chain)
  # A class can have one value in all draws. A continuous element cannot: its step does not move
  whole <- isTRUE(dist_is_discrete(graph$nodes[[sub("\\[.*$", "", element)]]$dist))
  stuck <- if (!whole) names(by_chain)[vapply(by_chain, \(x) min(x) == max(x), NA)]
  places <- if (length(stuck) == 0L) chains_places(by_chain)
  text <- if (length(stuck) > 0L) {
    sprintf("%s(): `%s` did not move in chain%s %s: every draw there has the same value, and says nothing about the posterior. More draws do not help.%s",
      method, element, if (length(stuck) > 1L) "s" else "", paste(stuck, collapse = ", "),
      if (method == "gibbs") " `f$accept` has the acceptance rates of the steps." else "")
  } else if (is.null(places)) {
    sprintf("%s(): %s: R-hat of `%s` is %.2f. Try a longer `warmup` and more `draws`.", method,
      if (length(by_chain) > 1L) "the chains do not agree" else "the two halves of the chain do not agree", element, rhat[[worst]])
  } else {
    at <- vapply(split(places, places$place), function(p) {
      sprintf("%s in chain%s %s", format(signif(mean(unlist(by_chain[as.character(p$chain)])), 3)), if (nrow(p) > 1L) "s" else "",
        paste(p$chain, collapse = ", "))
    }, "")
    at <- paste(c(at[seq_len(length(at) - 2L)], paste(utils::tail(at, 2L), collapse = " and ")), collapse = "; ")
    # The lines have been checked against the graph: they integrate out what ecm() needs. Without a mark the graph can leave two ways
    run <- if (is.null(graph)) "fit(g, ecm())" else refit_lines(graph, graph_method(method), "map")
    run <- sub("ecm(objective = \"map\")", "ecm()", run, fixed = TRUE)
    again <- sprintf("fit(%s, %s(init = f))", if (is.null(graph)) "g" else graph_code(graph$actions), method)
    advice <- if (length(run) == 0L) sprintf("Start all chains in one place, with values of your own: %s(init = list(...))", method) else
      c(sprintf("Start all chains from a maximum: f <- %s; %s", paste(run, collapse = " or f <- "), again), "(variational() can take the place of ecm().)")
    text <- sprintf("%s(): the chains are in different places: `%s` is about %s. More draws do not help, and the pooled means describe %s.",
      method, element, at, if (max(places$place) == 2L) "neither place" else "none of them")
    paste(c(text, advice), collapse = "\n  ")
  }
  # Chains in two places have shown that there are other solutions
  list(text = paste(c(text, if (is.null(places)) near), collapse = "\n  "), element = element, places = places)
}

chains_rhat <- function(draws, chain) {
  n <- length(unique(chain))
  # A column that never changes has none
  out <- vapply(seq_len(ncol(draws)), \(j) suppressWarnings(as.numeric(posterior::rhat(matrix(draws[, j], ncol = n)))), 1)
  stats::setNames(out, colnames(draws))
}

# x: the draws of one element, a vector for each chain. NULL when the chains are not in separate places
chains_places <- function(x) {
  if (length(x) < 2L) return(NULL)
  range <- vapply(x, stats::quantile, c(0, 0), probs = c(0.025, 0.975), names = FALSE)
  o <- order(range[1L, ])
  reached <- cummax(range[2L, o])
  group <- integer(length(x))
  group[o] <- cumsum(c(1L, range[1L, o][-1L] > reached[-length(x)]))
  if (max(group) == 1L) return(NULL)
  # A chain that still moves has not found a place yet. A class that stands still has no R-hat, and neither have two or three draws
  inside <- vapply(x, \(v) suppressWarnings(as.numeric(posterior::rhat(matrix(v)))), 1)
  still <- range[1L, ] == range[2L, ]
  if (!all(still | (!is.na(inside) & inside < 1.2))) return(NULL)
  size <- tabulate(group)
  rank <- order(order(-size, match(seq_along(size), group)))
  data.frame(chain = as.integer(names(x)), place = rank[group], mean = vapply(x, mean, 1), row.names = NULL)
}

#' @rdname chains_report
#' @param f A fit of a graph, of any method.
#' @param g The graph to start.
#' @param chains Number of chains.
#' @param seed Seed for the draws that are taken from `f`; `NULL` goes on with the generator of R.
#' @export
start_from_fit <- function(f, g, chains, seed = NULL) {
  check_same_source(g, graph_of(f))
  if (!is.null(seed)) {
    old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
  }
  out <- graph_with(graph_of(f), "integrate_out")
  lapply(fit_values(f, chains), \(v) v[setdiff(names(v), out)])
}

#' @rdname chains_report
#' @param new,old Two lists with a `model` and its `data`, such as graphs.
#' @export
check_same_source <- function(new, old) {
  differs <- Filter(\(v) !isTRUE(all.equal(new$data[[v]], old$data[[v]], check.attributes = FALSE)), union(names(new$data), names(old$data)))
  what <- if (length(differs) > 0L) sprintf("its data are different (`%s`)", differs[1L]) else
    if (!identical(deparse(new$model$expr), deparse(old$model$expr))) "it is from another model"
  if (is.null(what)) return(invisible())
  stop(sprintf("this fit cannot be used as `init`: %s. Values can be given by name: init = list(b = ...)", what), call. = FALSE)
}
