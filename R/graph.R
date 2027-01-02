# The graph: the statements of the model plus the data. First layer: it says only what the model is, not how to compute
# it.
#
# The graph stores the statements (the expressions as the user wrote them), the data, the coordinates and a sequence of
# actions. There is only this one copy of the data, neither expanded nor converted.
# Each statement records which nodes it reads and with which index columns. Row-level things (size, IR) are computed only
# when needed; they are kept in cache and can be thrown away.
#   node: name (name of the left-hand side), lhs (expression of the left-hand side), op ("~" or "<-"), rhs (right-hand
#         side, without dim, manifest() and algorithm markers),
#         dist, observed, mark (algorithm marker of the old notation), reads (the nodes it reads, see graph_reads())

#' Build the graph of a model and its data
#'
#' `jaba_graph()` puts a model and its data together. The graph holds the statements as you wrote them and one copy of
#' the data; nothing is expanded to rows until it is needed. `print()` shows it as a tree, `as.data.frame()` and
#' `summary()` as a table. `by person` in the tree means that the variable is read with the index column `person`.
#'
#' @param model A model from [jaba_model()].
#' @param data Named list of data.
#' @param coords Optional named list of labels. The names are those of dimensions, `dim = c(item = J)`, and the elements are then
#'   called `a[Item.2]`; or those of index columns, and the labels then stand in the column `label` of the results.
#' @return An object of class `jaba_graph`.
#' @examples
#' rasch <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' d <- list(y = c(1, 0, 1, 1), person = c(1, 1, 2, 2), item = c(1, 2, 1, 2), N = 2, J = 2)
#' g <- jaba_graph(rasch, d)
#' g
#' print(g, operations = TRUE)
#' as.data.frame(g)
#' @export
jaba_graph <- function(model, data, coords = NULL) {
  if (!inherits(model, "jaba_dsl")) stop("jaba_graph: `model` must come from jaba_model()", call. = FALSE)
  if (!is.list(data) || (length(data) > 0L && (is.null(names(data)) || any(!nzchar(names(data)))))) {
    stop("jaba_graph: `data` must be a list with names", call. = FALSE)
  }
  body <- model$expr
  if (!is.call(body) || !identical(body[[1L]], as.name("{")) || length(body) < 2L) {
    stop("jaba_graph: the model has no statements", call. = FALSE)
  }
  nodes <- lapply(as.list(body)[-1L], graph_node)
  names(nodes) <- vapply(nodes, `[[`, "", "name")
  for (v in intersect(names(model$inference), names(nodes))) {
    nodes[[v]]$mark <- if (!isTRUE(model$inference[[v]]$clear)) model$inference[[v]]$name
  }
  nodes <- lapply(nodes, \(x) c(x, list(reads = graph_reads(x$rhs, names(nodes)))))
  g <- structure(list(model = model, data = data, coords = coords, nodes = nodes, actions = list(),
    cache = new.env(parent = emptyenv())), class = "jaba_graph")
  graph_size(g)
  graph_check_lengths(g)
  # The rules of the language are in the translation. A copy is translated, so that a warning comes once, from fit()
  suppressWarnings(graph_translated(graph_fresh(g)))
  g
}

# x[person] and theta[person] use the same numbers, so a data vector x and an unknown theta have the same length on that axis.
# When persons were left out and numbered again and x was not, every x after them belongs to another person. An index
# that is too large stops in the translation; here the lengths of the two are compared
graph_check_lengths <- function(g) {
  dims <- graph_dims(g)
  long <- list()
  walk <- function(e, see) {
    if (!is.call(e)) return()
    if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
      ix <- as.list(e)[-(1:2)]
      for (a in seq_along(ix)) if (is.name(ix[[a]]) && nzchar(as.character(ix[[a]]))) see(as.character(e[[2L]]), as.character(ix[[a]]), a, length(ix))
    }
    for (p in as.list(e)[-1L]) if (!missing(p)) walk(p, see)
  }
  unknown <- graph_unknown(g)
  for (x in g$nodes) walk(x$rhs, \(v, i, a, n) {
    if (v %in% unknown && i %in% names(g$data) && length(dims[[v]]) == n) long[[i]] <<- c(long[[i]], stats::setNames(dims[[v]][a], v))
  })
  for (x in g$nodes) walk(x$rhs, \(v, i, a, n) {
    size <- dim(g$data[[v]]) %||% length(g$data[[v]])
    if (v %in% names(g$data) && !v %in% names(g$nodes) && length(size) == n && !is.null(long[[i]]) && !size[a] %in% long[[i]]) {
      stop(sprintf("jaba_graph: `%s` has %d values and `%s` has %d, but `%s` is the index of both. Give `%s` one value for each element of `%s`, in the same order.",
        v, size[a], names(long[[i]])[1L], long[[i]][[1L]], i, v, names(long[[i]])[1L]), call. = FALSE)
    }
  })
}

# One statement. The expression stays as the user wrote it; only dim, manifest() and the algorithm markers are taken out
# (they are recorded separately)
graph_node <- function(s) {
  parsed <- dsl_statement(s)
  lhs <- s[[2L]]
  rhs <- s[[3L]]
  verbs <- c(names(dsl_methods), "integrate", "manifest")
  strip <- function(e) {
    if (is.call(e) && is.name(e[[1L]])) {
      fn <- as.character(e[[1L]])
      if (fn %in% verbs) return(strip(e[[2L]]))
      if (fn %in% c("fix", "tie", "ordered", "censor")) {
        e[[2L]] <- strip(e[[2L]])
        return(e)
      }
      drop <- (names(e) %||% rep("", length(e))) %in% "dim"
      if (any(drop)) e <- e[!drop]
    }
    e
  }
  stoch <- identical(s[[1L]], as.name("~"))
  vars <- dsl_parse_lhs_vars(lhs)
  dist <- if (stoch) if (!is.null(parsed$mixture)) "mixture" else parsed$dist
  find_dim <- function(e) {
    if (!is.call(e)) return(NULL)
    nms <- names(e)
    if (!is.null(nms) && "dim" %in% nms) return(e[["dim"]])
    if (length(e) >= 2L) return(find_dim(e[[2L]]))
    NULL
  }
  dim_expr <- if (stoch) find_dim(rhs) else NULL
  list(name = paste(vars, collapse = ", "), vars = vars, lhs = lhs, op = if (stoch) "~" else "<-",
    rhs = if (stoch) strip(rhs) else rhs, dim_expr = dim_expr, dist = dist, args = if (stoch) parsed$args,
    mixture = parsed$mixture, observed = isTRUE(parsed$observed), mark = parsed$method$name,
    censor = parsed$censor, fixed = !is.null(parsed$fix), fix = parsed$fix, as_data = parsed$as_data, ordered = parsed$ordered,
    lower = parsed$lower, upper = parsed$upper)
}

# The nodes that an expression reads, one entry per reference: var, index (one string per axis; character(0) for the
# whole variable), cols (index columns, whose names are the number of the axis).
# When the index itself is a node (for example z[person] used as an index), it is not an index column, and neither are
# the columns inside it; that node has its own entry.
# Only data columns are index columns; ranges (1:K) and whole axes (empty) are not
graph_reads <- function(e, nodes) {
  out <- list()
  walk <- function(e) {
    if (missing(e) || is.null(e)) return()
    if (is.name(e)) {
      v <- as.character(e)
      if (v %in% nodes) out[[length(out) + 1L]] <<- list(var = v, index = character(), cols = character())
      return()
    }
    if (!is.call(e)) return()
    if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% nodes) {
      ix <- as.list(e)[-(1:2)]
      ix <- ix[!(names(ix) %||% rep("", length(ix))) %in% "drop"]
      cols <- unlist(lapply(seq_along(ix), \(a) {
        i <- ix[[a]]
        used <- if (missing(i)) character() else all.vars(i)
        if (length(used) > 0L && !dsl_is_range(i) && !any(used %in% nodes)) stats::setNames(deparse1(i), a)
      }))
      out[[length(out) + 1L]] <<- list(var = as.character(e[[2L]]),
        index = vapply(ix, \(i) if (missing(i)) "" else deparse1(i), ""), cols = cols %||% character())
      for (i in ix) if (!missing(i)) walk(i)
      return()
    }
    parts <- as.list(e)
    if (is.call(parts[[1L]])) walk(parts[[1L]])
    for (p in parts[-1L]) if (!missing(p)) walk(p)
  }
  walk(e)
  out
}

graph_kids <- function(g, x) setdiff(unique(vapply(x$reads, `[[`, "", "var")), x$name)

# The shape of each node and how many of its values are observed. Reads only statements and data, without expanding
# to rows; NA where it cannot be read.
# Stochastic node: the shape of the data if there are data. Otherwise the written dim plus the shape of one draw (out
# of the word), as batch shape and event shape in torch.distributions: a vector adds one axis of length K, a matrix
# is K x K; K is the width of the first vector or matrix argument.
# In lkj_corr(eta, dim = K) dim is K itself. With a single vector (dim is 1) the first axis is absent, as in the
# translation.
# Computed node: the largest of the variables that it reads. This is an estimate only, so K is never read from a computed
# node (NA)
graph_shapes <- function(g, data = g$data) {
  env <- list2env(data, parent = g$model$env %||% baseenv())
  of_data <- \(v) as.integer(dim(data[[v]]) %||% length(data[[v]]))
  dims <- list()
  computed <- names(Filter(\(x) x$op == "<-", g$nodes))
  written <- function(x) {
    d <- tryCatch(eval(x$dim_expr, envir = env), error = \(e) NULL)
    if (is.character(d) && all(d %in% names(g$coords))) d <- lengths(g$coords[d], use.names = FALSE)
    if (is.numeric(d) && length(d) > 0L && !anyNA(d) && all(d >= 1L)) as.integer(d) else NA_integer_
  }
  shape <- function(x) {
    if (!is.null(dims[[x$name]])) return()
    dims[[x$name]] <<- NA_integer_  # a placeholder: not computed again when the path comes back to itself
    if (x$vars[1L] %in% names(data)) return(dims[[x$name]] <<- of_data(x$vars[1L]))
    for (v in graph_kids(g, x)) shape(g$nodes[[v]])
    dims[[x$name]] <<- if (x$op == "~") {
      w <- dsl_dist_table()[[x$dist]]
      out <- w$out %||% "scalar"
      dim <- if (is.null(x$dim_expr)) integer() else written(x)
      if (out == "corr") c(dim, dim) else if (out %in% c("vector", "matrix")) {
        k <- graph_width(x$args[[intersect(names(x$args), c(w$vec, w$mat))[1L]]], dims[!names(dims) %in% computed], data)
        c(if (!identical(dim, 1L)) dim, k, if (out == "matrix") k)
      } else if (length(dim) == 0L) 1L else dim
    } else {
      seen <- lapply(all.vars(x$rhs), \(v) if (!anyNA(dims[[v]] %||% NA)) dims[[v]] else if (v %in% names(data)) of_data(v) else 1L)
      if (length(seen) > 0L) seen[[which.max(vapply(seen, prod, 1))]] else 1L
    }
  }
  # A column that is used as an index must be in the data or a node
  for (x in g$nodes) for (rd in x$reads) for (cl in rd$cols) {
    miss <- setdiff(all.vars(str2lang(cl)), c(names(data), names(g$nodes)))
    if (length(miss) > 0L) stop(sprintf("jaba_graph: `%s` (used to index `%s` in `%s`) is not in `data`", miss[1L], rd$var, x$name), call. = FALSE)
  }
  for (x in g$nodes) shape(x)
  lapply(g$nodes, \(x) list(dim = dims[[x$name]], observed = if (x$vars[1L] %in% names(data)) sum(!is.na(data[[x$vars[1L]]])) else 0L))
}

# How wide the vector of an expression is: the length of its last axis. Goes through the expression term by term; NA
# when it cannot be read (no guess). n is the number of units: a variable with one value per unit counts as 1
graph_width <- function(e, dims, data, n = -1L) {
  shape <- \(x) {
    v <- as.character(x)
    as.integer(if (v %in% names(dims)) dims[[v]] else dim(data[[v]]) %||% length(data[[v]]))
  }
  known <- \(x) is.name(x) && as.character(x) %in% c(names(dims), names(data))
  if (is.numeric(e)) return(length(e))
  if (is.name(e)) return(if (!known(e)) NA_integer_ else if (length(shape(e)) == 1L && shape(e) == n) 1L else utils::tail(shape(e), 1L))
  if (!is.call(e)) return(NA_integer_)
  f <- deparse1(e[[1L]])
  if (f == "[") {
    # The last index: empty is the whole row, 1:K is K values, anything else is one
    whole <- identical(e[[length(e)]], quote(expr = ))
    if (whole) return(if (known(e[[2L]])) utils::tail(shape(e[[2L]]), 1L) else NA_integer_)
    k <- e[[length(e)]]
    # A name can hold several indices (x[, cols]); one per unit counts as 1
    if (is.name(k) && known(k)) return(if (shape(k)[1L] == n) 1L else shape(k)[1L])
    if (!is.call(k) || !identical(k[[1L]], as.name(":"))) return(1L)
    return(tryCatch(length(eval(k, data, baseenv())), error = \(e) NA_integer_))
  }
  args <- as.list(e)[-1L]
  if (f == "%*%") return(if (known(args[[1L]])) shape(args[[1L]])[1L] else NA_integer_)
  size <- vapply(args, graph_width, 1L, dims = dims, data = data, n = n)
  if (f == "c") return(sum(size))
  if (f %in% c("(", "+", "-", "*", "/", "^", "exp", "log", "softmax")) return(max(size))
  # An expression of data only, for example rep(1 / C, C) or diag(K)
  tryCatch(utils::tail(dim(v <- eval(e, data, baseenv())) %||% length(v), 1L), error = \(e) NA_integer_)
}

# How many values each node has and how many are observed. Expands to rows and looks at the IR only when the
# statements do not give the shape
graph_size <- function(g) {
  if (is.null(g$cache$size)) {
    size <- graph_shapes(g)
    if (any(vapply(size, \(s) anyNA(s$dim) || length(s$dim) == 0L, NA))) {
      ir <- graph_ir(g)
      size <- lapply(g$nodes, \(x) {
        v <- x$vars[1L]
        if (v %in% names(g$data)) {
          val <- g$data[[v]]
          return(list(dim = as.integer(dim(val) %||% length(val)), observed = sum(!is.na(val))))
        }
        list(dim = ir$vars[[v]]$dims, observed = 0L)
      })
    }
    g$cache$size <- size
  }
  g$cache$size
}
graph_dims <- function(g) lapply(graph_size(g), `[[`, "dim")

# The values at which fix() holds the elements of v, NA where it holds none
graph_held <- function(g, v) {
  at <- if (is.null(g$nodes[[v]]$fix)) NA_real_ else as.numeric(eval(g$nodes[[v]]$fix, g$data, g$model$env %||% baseenv()))
  rep_len(at, prod(graph_size(g)[[v]]$dim))
}

# The unit is the statement: nothing is expanded to the rows of the data. The data with numbers for the names of the coordinates are
# graph_data()
#' @rdname graph_method
#' @details `graph_translated()` gives the model with its names, sizes, index columns and outcomes checked, as [dsl_translate()] writes it;
#'   `graph_ir()` the same with one entry for each row of the data. Both are kept with the graph, so that a method does not repeat them.
#' @export
graph_translated <- function(g) {
  if (is.null(g$cache$translated)) {
    graph_check_predictions(g)
    tr <- dsl_translate(graph_marked_model(g), g$data, coords = g$coords)
    data <- g$data
    data[names(tr$data)] <- tr$data
    data[names(tr$constants)] <- tr$constants
    g$cache$data <- data
    g$cache$translated <- tr
  }
  g$cache$translated
}

#' @rdname graph_method
#' @export
graph_ir <- function(g) {
  if (is.null(g$cache$ir)) {
    tr <- graph_translated(g)
    g$cache$ir <- ir_compile(tr$code, g$cache$data)
  }
  g$cache$ir
}

# The data as the engine sees them: the names of the coordinates have been replaced by numbers
graph_data <- function(g) {
  graph_translated(g)
  g$cache$data
}

# The note after a node: how many values, observed or not, how it is treated
graph_tag <- function(g, x) {
  s <- graph_size(g)[[x$name]]
  n <- prod(s$dim)
  shape <- if (length(s$dim) > 1L) sprintf("%s values", paste(s$dim, collapse = " x ")) else sprintf("%d value%s", n, if (n == 1) "" else "s")
  seen <- if (x$observed || s$observed > 0L) if (s$observed == n) "observed" else sprintf("%d observed", s$observed)
  by <- graph_columns(g)[[x$name]]
  sprintf("  [%s]", paste(c(shape, if (length(by) > 0L) paste("by", paste(by, collapse = ", ")), seen, graph_treatment(g, x$name)), collapse = ", "))
}

# How the actions that change the graph treat this variable, printed on the tree
graph_treatment <- function(g, v) {
  do <- graph_treated(g)[v]
  if (is.na(do)) return()
  if (do == "given") return(paste("given", Filter(\(a) a$do == do && v %in% a$vars, g$actions)[[1L]]$from))
  if (do == "cut_from") return(paste("drawn without", Filter(\(a) a$do == do && v %in% a$vars, g$actions)[[1L]]$from))
  graph_verbs[[do]]
}

#' @param x A graph from `jaba_graph()`.
#' @param operations `FALSE` (default) prints one line per statement, as you wrote it, with the nodes it reads as
#'   branches. `TRUE` prints one branch per operation.
#' @param width Line width; long formulas continue on the next line.
#' @param ... Not used.
#' @rdname jaba_graph
#' @export
print.jaba_graph <- function(x, operations = FALSE, width = getOption("width"), ...) {
  cat(graph_tree(x, operations, width), sep = "\n")
  invisible(x)
}

# One tree per observed variable, in the order of the model. The same node is expanded only once. A node not connected to
# data is a tree of its own
graph_tree <- function(g, operations = FALSE, width = 80L) {
  out <- character()
  seen <- character()
  # head: the lines drawn before this row; pre: the lines drawn before the rows below it
  line <- function(head, pre, text, more, tag = "") {
    room <- max(20L, width - nchar(head))
    parts <- if (nchar(text) <= room) text else strwrap(text, room, exdent = 2L)
    n <- length(parts)
    if (nchar(parts[n]) + nchar(tag) <= room) parts[n] <- paste0(parts[n], tag) else parts <- c(parts, tag)
    rest <- paste0(pre, if (more) "\u2502  " else "   ")
    out <<- c(out, paste0(head, parts[1L]), if (length(parts) > 1L) paste0(rest, parts[-1L]))
  }
  branch <- function(items, pre, draw) {
    for (i in seq_along(items)) {
      last <- i == length(items)
      draw(items[[i]], names(items)[i], paste0(pre, if (last) "\u2514\u2500 " else "\u251c\u2500 "),
        paste0(pre, if (last) "   " else "\u2502  "))
    }
  }
  node <- function(v, head, pre, label = "") {
    if (v %in% seen) return(line(paste0(head, label), pre, paste0(v, "  (see above)"), FALSE))
    seen <<- c(seen, v)
    x <- g$nodes[[v]]
    left <- paste(deparse1(x$lhs), x$op, "")
    if (!operations) {
      kids <- graph_kids(g, x)
      line(head, pre, paste0(left, paste(trimws(deparse(x$rhs, width.cutoff = 500L)), collapse = " ")), length(kids) > 0L, graph_tag(g, x))
      return(branch(stats::setNames(as.list(kids), kids), pre, \(k, nm, h, p) node(k, h, p)))
    }
    args <- if (is.call(x$rhs)) as.list(x$rhs)[-1L] else list()
    top <- if (!is.call(x$rhs) || length(args) == 0L) deparse1(x$rhs) else graph_op(x$rhs)
    line(paste0(head, label), pre, paste0(left, top), length(args) > 0L, graph_tag(g, x))
    branch(args, pre, operation)
  }
  operation <- function(e, nm, head, pre) {
    label <- if (length(nm) == 1L && !is.na(nm) && nzchar(nm)) paste0(nm, " = ") else ""
    if (missing(e)) return(line(paste0(head, label), pre, "(all)", FALSE))
    ref <- is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]])
    v <- if (is.name(e)) as.character(e) else if (ref) as.character(e[[2L]]) else ""
    if (is.name(e) && v %in% names(g$nodes)) return(node(v, head, pre, label))
    if (ref) {
      # Reading some elements of a node: first print how it is read, then that node and the nodes in the index
      kids <- unique(vapply(graph_reads(e, names(g$nodes)), `[[`, "", "var"))
      line(paste0(head, label), pre, deparse1(e), length(kids) > 0L)
      return(branch(stats::setNames(as.list(kids), rep("", length(kids))), pre, \(k, nm, h, p) node(k, h, p)))
    }
    if (!is.call(e) || length(e) < 2L) return(line(paste0(head, label), pre, deparse1(e), FALSE))
    line(paste0(head, label), pre, graph_op(e), TRUE)
    branch(as.list(e)[-1L], pre, operation)
  }
  roots <- names(g$nodes)[vapply(g$nodes, \(x) x$observed, NA)]
  for (v in c(roots, names(g$nodes))) if (!v %in% seen) node(v, "", "")
  out
}

graph_op <- function(e) if (is.name(e[[1L]])) as.character(e[[1L]]) else deparse1(e[[1L]])

#' @param object A graph from `jaba_graph()`.
#' @param row.names,optional Not used.
#' @rdname jaba_graph
#' @export
summary.jaba_graph <- function(object, ...) as.data.frame(object)

#' @rdname jaba_graph
#' @export
as.data.frame.jaba_graph <- function(x, row.names = NULL, optional = FALSE, ...) {
  size <- graph_size(x)
  cell <- function(f) vapply(x$nodes, f, "", USE.NAMES = FALSE)
  data.frame(node = names(x$nodes), type = cell(\(n) if (n$op == "~") "random" else "computed"),
    distribution = cell(\(n) n$dist %||% NA_character_),
    values = vapply(size, \(s) as.integer(prod(s$dim)), 1L, USE.NAMES = FALSE),
    observed = vapply(size, \(s) as.integer(s$observed), 1L, USE.NAMES = FALSE),
    treatment = cell(\(n) graph_treatment(x, n$name) %||% ""),
    index = cell(\(n) paste(unique(unlist(lapply(n$reads, `[[`, "cols"), use.names = FALSE)), collapse = ", ")),
    reads = cell(\(n) paste(graph_kids(x, n), collapse = ", ")),
    formula = cell(\(n) paste(trimws(deparse(n$rhs, width.cutoff = 500L)), collapse = " ")))
}
