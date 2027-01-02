# Quantile regression with latent variables, when the quantile is not .5:
#   the ability is also measured by other responses: its slope in the quantile line is biased, so stop
#   exception: that line also has a variable with one value per person that only this line reads, added directly to the
#         mean, with a fixed number in front and a standard deviation to be estimated,
#         and the coefficient of the ability is one shared by all items. Then run, and print a warning
#   also stop when a coefficient to be estimated for each item stands in front of the person variable
# Several lines with the same quantile are treated as one line

graph_check_quantile <- function(g) {
  graph_note_loglik(g)
  lines <- Filter(\(x) isTRUE(x$observed) && identical(x$dist, "asymmetric_laplace"), g$nodes)
  if (length(lines) == 0L) return(invisible())
  p <- vapply(lines, \(x) graph_number(g, x$args$p), 1)
  for (q in unique(p[is.na(p) | p != .5])) graph_check_quantile_at(g, names(lines)[p %in% q], q)
}

# The probability of each row was written by the user: say what was not checked
graph_note_loglik <- function(g) {
  for (x in Filter(\(x) isTRUE(x$observed) && identical(x$dist, "loglik"), g$nodes)) {
    y <- (x$vars %||% x$name)[1L]
    held <- Filter(\(v) length(graph_columns(g)[[v]]) > 0L && !dist_is_discrete(g$nodes[[v]]$dist), graph_with(g, c("integrate_out", "condition_out")))
    warning(sprintf("Each row probability of `%s` is written by hand with loglik(). It was not checked.", y),
      if (length(intersect(graph_roots(g, x$rhs), held)) > 0L) "\n  If it is an asymmetric Laplace density, the slopes can be biased, and this was not checked.", call. = FALSE)
  }
}

# The value of an expression. NA when it contains unknowns or differs by row
graph_number <- function(g, e) {
  if (is.null(e) || length(graph_roots(g, e)) > 0L) return(NA_real_)
  v <- tryCatch(unique(as.numeric(eval(graph_inliner(g)(e), graph_data(g), g$model$env))), error = \(e) NA_real_)
  if (length(v) == 1L) v else NA_real_
}

graph_check_quantile_at <- function(g, lines, p) {
  cols <- graph_columns(g)
  unknown <- graph_unknown(g)
  # Continuous variables with one value per person (per group): they have their own distribution and are read with an index
  # column. Item parameters have an index column too, so look only at the integrated ones, or at all of them if none is
  # integrated
  held <- graph_with(g, c("integrate_out", "condition_out"))
  latent <- Filter(\(v) length(cols[[v]]) > 0L && !dist_is_discrete(g$nodes[[v]]$dist) && (length(held) == 0L || v %in% held), unknown)
  terms <- unlist(lapply(lines, \(y) graph_products(graph_inliner(g)(g$nodes[[y]]$args$mu))), recursive = FALSE, use.names = FALSE)
  reads <- lapply(terms, \(f) lapply(f, \(e) unique(graph_roots(g, e))))
  here <- intersect(unique(unlist(reads)), latent)
  # When the distribution of a random intercept reads the ability, this line also counts as reading the ability
  above <- lapply(stats::setNames(nm = here), \(v) intersect(graph_all_roots(g, v), latent))
  others <- Filter(\(x) x$op == "~" && isTRUE(x$observed) && !x$name %in% lines, g$nodes)
  elsewhere <- unique(unlist(lapply(others, \(x) graph_roots(g, x$rhs))))
  elsewhere <- intersect(unique(c(elsewhere, unlist(lapply(elsewhere, \(v) graph_all_roots(g, v))))), latent)
  ability <- intersect(unique(c(here, unlist(above))), elsewhere)
  own <- setdiff(here, elsewhere)
  y <- lines[1L]
  at <- if (is.na(p)) "a quantile other than 0.5" else sprintf("quantile %s", format(p))
  other_way <- "Change the quantile in asymmetric_laplace() to 0.5, or model the mean of `%s`."
  # In each term, the factors other than v
  beside <- function(v) {
    k <- which(vapply(reads, \(r) v %in% unlist(r), NA))
    lapply(k, \(i) terms[[i]][!vapply(reads[[i]], \(r) v %in% r, NA)])
  }
  indexed <- \(fs) any(vapply(unlist(fs, recursive = FALSE), \(e) any(vapply(graph_roots(g, e), \(w) length(cols[[w]]) > 0L, NA)), NA))
  unit_of <- graph_unit_of(g)
  same_unit <- \(v, a) length(cols[[v]]) > 0L && all(unit_of(cols[[a]]) %in% unit_of(cols[[v]]))
  # When no variable is integrated out, the coefficient of each item also looks like a person variable. What is multiplied
  # with the ability is a slope, not a person variable
  slope <- \(v) length(ability) > 0L && !any(vapply(ability, \(a) same_unit(v, a), NA))
  loaded <- Filter(\(v) !slope(v) && indexed(beside(v)), own)
  if (length(loaded) > 1L) {
    # Of two that are multiplied with each other, the one whose standard deviation is to be estimated is the person variable
    free <- Filter(\(v) length(graph_scale_of(g, v)) > 0L, loaded)
    if (length(free) != 1L) {
      graph_stop(sprintf("`%s` has a product of `%s` and `%s` at %s: their size and their ratios are biased.", y, loaded[1L], loaded[2L], at),
        more = "Change the quantile to 0.5, or put a fixed number in front of the variable that has one value per person and estimate its SD.")
    }
    loaded <- free
  }
  for (v in loaded) {
    graph_stop(sprintf("The coefficients of `%s` in `%s` are biased at %s: their size and their ratios are wrong.", v, y, at),
      more = sprintf("Change the quantile to 0.5, or put a fixed number in front of `%s` and estimate its SD.", v))
  }
  if (length(ability) > 0L) {
    # The ability is the one that has a person variable with the same unit; if there is none, it is the first one
    near <- lapply(stats::setNames(nm = ability), \(a) Filter(\(v) same_unit(v, a), own))
    a <- ability[order(lengths(near) == 0L)[1L]]
    own <- unique(unlist(near, use.names = FALSE))
    if (length(own) == 0L) {
      graph_stop(sprintf("The slope of `%s` in `%s` is biased at %s, because `%s` is measured by other outcomes.", a, y, at, a), more = sprintf(other_way, y))
    }
    plain <- \(v) all(vapply(unlist(beside(v), recursive = FALSE), \(e) !is.na(graph_number(g, e)), NA))
    takes_up <- Filter(\(v) plain(v) && length(setdiff(graph_scale_of(g, v), character())) > 0L, own)
    if (length(takes_up) == 0L) {
      z <- own[1L]
      graph_stop(sprintf("The slope of `%s` in `%s` is biased at %s, because the person effect `%s` does not take up the misfit.", a, y, at, z),
        more = sprintf("Add `%s` to the location with a fixed number in front and estimate its SD, or change the quantile to 0.5.", z))
    }
    if (any(vapply(ability, \(v) indexed(beside(v)), NA))) {
      graph_stop(sprintf("The slopes of `%s` in `%s` differ too much between items at %s.", a, y, at),
        more = sprintf("Change the quantile to 0.5, use one slope for all items, or model the mean of `%s`.", y))
    }
    own <- takes_up
  }
  if (length(own) > 0L) {
    # Before anything is integrated out, item parameters are in `own` too: the person effect is the one whose SD is estimated
    own <- c(Filter(\(v) length(graph_scale_of(g, v)) > 0L, own), own)
    warning(sprintf(paste0("`%s` is modelled at %s with the person effect `%s`.\n  The SD of `%s` can be too large, most of all with few rows of `%s` per person.\n",
      "  If the spread of `%s` changes with a predictor, its slope is pulled toward the slope of the mean.\n",
      "  With one row per person, slopes at different quantiles come out nearly the same, even when they differ."), y, at, own[1L], own[1L], y, y), call. = FALSE)
  }
}

# All random nodes that the distribution of a variable reads, going upward
graph_all_roots <- function(g, v) {
  seen <- character()
  walk <- function(v) for (w in graph_roots(g, g$nodes[[v]]$rhs)) if (!w %in% seen) {
    seen <<- c(seen, w)
    walk(w)
  }
  walk(v)
  seen
}
