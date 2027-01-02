# Which unknowns have no stated treatment yet (integrate out, maximise, condition). Looks only at the structure and the
# names of the index columns; does not compare counts and does not plug in values.
# Rules (set on 2026-12-27): listed when any of them holds
#   1. It is discrete, or a chain in which each follows the previous one, or it has several elements and a prior with an
#      unknown mean or standard deviation. sr * r[rater], written outside, counts too
#   2. Nothing has been treated yet and it is read with an index column, for example theta[person], b[item].
#      X %*% beta and beta[1] do not count
#   3. It belongs to the same person as the variables already integrated out: it contains the index columns shared by all
#      integrated variables
# This only makes the list; fit() stops with it for methods that do not sample (graph_check_maximised())

# handled: the nodes already treated. By default those written in the graph
graph_undeclared <- function(g, handled = graph_handled(g), integrated = intersect(handled, setdiff(handled, graph_with(g, "profile_out")))) {
  size <- graph_size(g)
  open <- setdiff(graph_unknown(g), handled)
  many <- function(v) prod(size[[v]]$dim) > 1
  cols <- graph_columns(g)
  outside <- graph_outer_scale(g, cols, handled)
  same <- graph_unit_of(g)
  unit <- if (length(integrated) > 0L) {
    held <- Filter(length, cols[integrated])
    if (length(held) > 0L) Reduce(intersect, lapply(held, same))
  }
  why <- lapply(stats::setNames(open, open), \(v) {
    x <- g$nodes[[v]]
    c(if (dist_is_discrete(x$dist)) "discrete", if (dist_is_chain(x$dist)) "a chain",
      if (many(v) && length(intersect(graph_roots(g, x$rhs), graph_unknown(g))) > 0L) "its prior has unknown parameters",
      if (v %in% outside) "it is multiplied by an unknown scale",
      if (length(handled) == 0L && length(cols[[v]]) > 0L) sprintf("it is read by %s", paste(cols[[v]], collapse = ", ")),
      if (length(unit) > 0L && all(unit %in% same(cols[[v]]))) sprintf("it belongs to the same %s", paste(unit, collapse = ", ")))
  })
  why <- Filter(length, why)
  data.frame(node = names(why) %||% character(), index = vapply(names(why), \(v) paste(cols[[v]], collapse = ", "), "", USE.NAMES = FALSE),
    why = vapply(why, paste, "", collapse = "; ", USE.NAMES = FALSE))
}

graph_handled <- function(g) graph_with(g, c("integrate_out", "profile_out", "condition_out"))

# Random nodes still unknown: not completely observed. When some values of a response are missing and no other node reads
# it, those rows are only left out and do not count as unknown
graph_unknown <- function(g) {
  size <- graph_size(g)
  read <- unlist(lapply(g$nodes, \(x) vapply(x$reads, `[[`, "", "var")), use.names = FALSE)
  names(g$nodes)[vapply(g$nodes, \(x) x$op == "~" && size[[x$name]]$observed < prod(size[[x$name]]$dim) && (!x$observed || x$name %in% read), NA)]
}

# The random nodes that an expression reads; also counted when read through computed nodes
graph_roots <- function(g, e) {
  out <- character()
  seen <- character()
  walk <- function(e) for (r in graph_reads(e, names(g$nodes))) {
    if (r$var %in% seen) next
    seen <<- c(seen, r$var)
    x <- g$nodes[[r$var]]
    if (x$op == "~") out <<- c(out, r$var) else walk(x$rhs)
  }
  walk(e)
  out
}

# Which index columns each node is read with. When another node reads all of it without an index (rr <- sr * r, or u in
# the prior of theta), it follows the columns of that node.
# When it matches only one axis of that node (theta one per person, alpha one per person and attribute), it takes only the
# columns of that axis
graph_columns <- function(g) {
  dims <- graph_dims(g)
  add <- function(old, new) {
    all <- c(old, new)
    all[!duplicated(paste(names(all), all))]
  }
  follow <- function(v, x) {
    if (prod(dims[[v]]) == 1) return(character())
    if (graph_same_size(g, v, x)) return(cols[[x]])
    axis <- which(dims[[x]] == prod(dims[[v]]))
    if (length(axis) != 1L) return(character())
    on <- cols[[x]][names(cols[[x]]) == axis]
    stats::setNames(on, rep("1", length(on)))
  }
  cols <- lapply(g$nodes, \(x) character())
  repeat {
    old <- cols
    for (x in g$nodes) for (r in x$reads) {
      cols[[r$var]] <- add(cols[[r$var]], if (length(r$index) > 0L) r$cols else follow(r$var, x$name))
    }
    if (identical(old, cols)) return(lapply(cols, \(x) unique(unname(x))))
  }
}

# Columns that read the same axis of the same variable are the same kind of unit (theta[person] and theta[p2]). Returns a
# function that replaces a column name by the first one of its set
graph_unit_of <- function(g) {
  sets <- list()
  for (v in names(g$nodes)) for (x in g$nodes) {
    for (r in x$reads) if (r$var == v) for (a in names(r$cols)) {
      key <- paste(v, a)
      sets[[key]] <- union(sets[[key]], r$cols[[a]])
    }
  }
  first <- character()
  for (s in Filter(\(s) length(s) > 1L, sets)) {
    to <- ifelse(s %in% names(first), first[s], s)
    first[s] <- to[1L]
    first[first %in% to] <- to[1L]
  }
  function(cols) unname(unique(ifelse(cols %in% names(first), first[cols], cols)))
}

# The variables that belong to the same unit as vars
graph_same_unit <- function(g, vars) {
  cols <- lapply(graph_columns(g), graph_unit_of(g))
  held <- Filter(length, cols[vars])
  unit <- if (length(held) > 0L) Reduce(intersect, held)
  if (length(unit) == 0L) return(names(cols))
  names(Filter(\(x) all(unit %in% x), cols))
}

graph_same_size <- function(g, a, b) identical(prod(graph_size(g)[[a]]$dim), prod(graph_size(g)[[b]]$dim))

# Nodes multiplied by an unknown scale; written outside the prior counts too: some term is v times another unknown, and
# the index columns of that other unknown are all among those of v and fewer than those of v.
# That term contains no node already treated, and the multiplier does not multiply a treated node anywhere else (the a of
# a * (theta - b) is the unit of theta)
graph_outer_scale <- function(g, cols, handled) {
  unknown <- graph_unknown(g)
  inline <- graph_inliner(g)
  # Only the lines of the model: a computed line is inside its readers, and one without readers is a result, such as a reliability
  terms <- unlist(lapply(Filter(\(x) x$op == "~", g$nodes), \(x) graph_products(inline(x$rhs))), recursive = FALSE, use.names = FALSE)
  with_handled <- character()
  pairs <- list()
  for (factors in terms) {
    reads <- lapply(factors, \(f) Filter(\(r) r$var %in% unknown, graph_reads(f, names(g$nodes))))
    vars <- unique(unlist(lapply(reads, \(rs) vapply(rs, `[[`, "", "var"))))
    if (any(vars %in% handled)) {
      with_handled <- union(with_handled, vars)
      next
    }
    for (i in seq_along(factors)) for (v in reads[[i]]) {
      vc <- if (length(v$index) > 0L) v$cols else cols[[v$var]]
      if (length(vc) == 0L) next
      for (j in setdiff(seq_along(factors), i)) for (w in reads[[j]]) {
        wc <- if (length(w$index) > 0L) w$cols else cols[[w$var]]
        if (w$var != v$var && all(wc %in% vc) && length(wc) < length(vc)) pairs[[length(pairs) + 1L]] <- c(v$var, w$var)
      }
    }
  }
  pairs <- unique(Filter(\(p) !any(p %in% with_handled), pairs))
  v <- vapply(pairs, `[`, "", 1L)
  # by: which one is the scale of each variable
  structure(unique(v), by = split(vapply(pairs, `[`, "", 2L), factor(v, unique(v))))
}

# The factors of every product term in an expression: sums and differences are expanded, products are distributed, and the
# inside of a function is handled separately
graph_products <- function(e) {
  out <- list()
  expand <- function(e) {
    if (is.call(e) && is.name(e[[1L]])) {
      op <- as.character(e[[1L]])
      if (op == "(") return(expand(e[[2L]]))
      if (op %in% c("+", "-")) return(unlist(lapply(as.list(e)[-1L], expand), recursive = FALSE))
      if (op == "*" && length(e) == 3L) {
        a <- expand(e[[2L]])
        b <- expand(e[[3L]])
        return(unlist(lapply(a, \(x) lapply(b, \(y) c(x, y))), recursive = FALSE))
      }
      if (op == "/" && length(e) == 3L) return(lapply(expand(e[[2L]]), \(x) c(x, list(e[[3L]]))))
    }
    list(list(e))
  }
  walk <- function(e) {
    if (missing(e) || !is.call(e)) return()
    if (is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("(", "+", "-", "*", "/")) {
      terms <- expand(e)
      out <<- c(out, terms)
      for (t in terms) for (f in t) walk(f)
    } else {
      for (p in as.list(e)[-1L]) if (!missing(p)) walk(p)
    }
  }
  walk(e)
  out
}
