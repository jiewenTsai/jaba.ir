# Intermediate representation (IR): the description of a model that the engines read
#
# ir_compile() makes it, straight from the syntax tree of BUGS code. The standard names of the arguments of univariate
# distributions and lower_ / upper_ of T() follow nimble
#
# One declaration (a line with ~ or <-, with its for loops) is one entry of the IR; it is not expanded to a graph of
# single nodes. The fields of an entry:
#   id, type ("stoch" / "determ"), kind ("lik" / "prior" / "det"), target (the variable on the left),
#   lhs (the expression on the left), rhs (the standardized call dnorm(mean = , sd = ), or a deterministic expression),
#   dist (name of the distribution), truncated, code (the original statement, for messages), index_names,
#   grid (the loop indices, an integer matrix with one set of loop values per row), n_rows,
#   refs (for each reference v[...] the index of every axis over the grid, see ir_ref())
# The whole model: decls, vars (table of variables: dims, data, defined), order (the order in which the declarations are
#   computed), the graph at the level of rows (gid0, def, reads, edges, see ir_assemble())
#
# Multivariate distributions (dmnorm, dwish, dinvwish) take matrices as arguments, always by name (see standardize_dist()).

# base R has %||% from 4.4 on. A copy is kept here for use inside the package; it is not exported (an export would mask
# the operator of the same name in base)
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Compile declaration-level metadata without row expansion
#'
#' Extracts declaration ASTs, resolved shapes, and topological structure in O(#decls) time without
#' expanding O(N * J) row grids. Call [ir_expand_rows()] when row-level IR tables are required.
#'
#' @param code A `quote({ ... })` BUGS AST block, a `jaba_dsl` model, or a `jaba_graph`.
#' @param data Named list of data and constants.
#' @param inits Optional named list of starting values.
#' @return A `jaba_decl_ir` object holding declaration-level metadata.
#' @export
ir_compile_decls <- function(code, data = list(), inits = list()) {
  if (inherits(code, "jaba_graph")) {
    # A graph: the shapes come from graph_shapes() (R/graph.R)
    g <- code
    if (length(data) == 0L) data <- g$data
    size <- graph_shapes(g, data)
    return(structure(list(kind = "graph", nodes = g$nodes, dims = lapply(size, `[[`, "dim"), observed = vapply(size, `[[`, 1L, "observed"),
      data = data, inits = inits, model = g$model, coords = g$coords), class = "jaba_decl_ir"))
  }
  if (is.call(code) && identical(code[[1]], as.name("model"))) code <- code[[2]]
  flat <- ir_flatten(code)
  targets <- unique(vapply(flat, \(item) ir_lhs_var(item$stmt), character(1)))
  structure(list(
    kind = "code",
    code = code,
    flat = flat,
    targets = targets,
    data = data,
    inits = inits
  ), class = "jaba_decl_ir")
}

#' Expand declaration-level IR into row-level IR tables
#'
#' @param decl_ir A `jaba_decl_ir` object from [ir_compile_decls()].
#' @param data Optional data override.
#' @param inits Optional initial values override.
#' @return A compiled row-level `jaba_ir` object identical to [ir_compile()].
#' @export
ir_expand_rows <- function(decl_ir, data = NULL, inits = NULL) {
  if (!inherits(decl_ir, "jaba_decl_ir")) {
    stop("ir_expand_rows: `decl_ir` must come from ir_compile_decls()", call. = FALSE)
  }
  data <- data %||% decl_ir$data
  inits <- inits %||% decl_ir$inits
  if (!identical(decl_ir$kind, "code")) stop("ir_expand_rows: give the result of ir_compile_decls(code); the IR of a graph is graph_ir(g)", call. = FALSE)
  env <- list2env(data, parent = baseenv())
  flat <- decl_ir$flat
  targets <- decl_ir$targets
  decls <- lapply(seq_along(flat), \(k) ir_read_decl(flat[[k]], k, env, targets))
  vars <- ir_var_table(decls, data, inits)
  ir <- ir_assemble(decls, vars)
  ir <- ir_set_values(ir, lapply(vars, ir_fill_value, data = data, inits = inits), data)
  ir_check_scalar_rows(ir)
  ir_check_cycles(ir)
  ir_check_defined(ir, inits)
  ir_check_graph(ir, reads = FALSE)
  ir_check_data_cuts(ir, env, targets)
  ir <- ir_fill_held(ir)
  ir$held <- ir_find_held(ir)
  ir_graph_checked(ir)
  ir
}

#' Compile an AST block into the jaba IR
#'
#' @param code A `quote({ ... })` object (a `{` call).
#' @param data Named list of data and constants (both are read the same way).
#' @param inits Named list of starting values; only used for the dimensions of variables that are neither
#'   data nor defined in the code (parameters without a prior).
#' @return The IR (see the top of R/ir.R).
#' @export
ir_compile <- function(code, data = list(), inits = list()) {
  ir_expand_rows(ir_compile_decls(code, data = data, inits = inits), data = data, inits = inits)
}

# When the cutpoints of an ordinal response are all data, look row by row whether the values increase. If they do not,
# some category probabilities are negative, and the likelihood becomes 0 or NaN
ir_check_data_cuts <- function(ir, env, targets) {
  for (k in seq_along(ir$decls)) {
    d <- ir$decls[[k]]
    if (!isTRUE(d$dist %in% c("dordlogit", "dordprobit"))) next
    cut <- ir_dist_args(d)$cut
    if (length(intersect(all.vars(cut), targets)) > 0L) next
    grid <- as.data.frame(d$grid)
    e <- list2env(list(), parent = list2env(as.list(env, all.names = TRUE), parent = ir_fun_env()))
    bad <- vapply(seq_len(nrow(grid)), \(i) {
      x <- tryCatch(as.numeric(eval(cut, grid[i, , drop = FALSE], e)), error = \(err) NULL)
      length(x) > 1L && !anyNA(x) && any(diff(x) <= 0)
    }, NA)
    if (any(bad)) {
      i <- which(bad)[1L]
      x <- as.numeric(eval(cut, grid[i, , drop = FALSE], e))
      stop(sprintf("jaba_model: the cutpoints of `%s` must increase, but in row %d they are %s", d$target, i, paste(format(x, trim = TRUE), collapse = ", ")),
        call. = FALSE)
    }
  }
}

# One declaration. env: data and constants (to evaluate indices); targets: the left-hand variables of all declarations
# (used as an index, they are dynamic indices)
ir_decl <- function(id, type, lhs, rhs, dist, truncated, code, grid, env, targets) {
  n_rows <- nrow(grid)
  idx_names <- colnames(grid) %||% character()
  # Parameter expressions: for a stochastic declaration the arguments of the distribution, for a deterministic one the
  # whole expression
  rhs_args <- if (type == "stoch") {
    a <- as.list(rhs)[-1]
    a[!startsWith(names(a) %||% character(), ".")]
  } else {
    list(value = rhs)
  }
  static_names <- c(idx_names, setdiff(ls(env), targets))
  # Index expressions are evaluated row by row over the grid: sid[i, k - 1] means one value per row, not the cross product
  # of R's matrix subsetting
  # (compare-kits: with P 500 the cross product has n_rows² elements, and building the object took more than 40 GB)
  grid_env <- c(as.list(as.data.frame(grid)), list(`[` = ir_elementwise_bracket))
  lhs_ref <- ir_ref(lhs, grid_env, env, static_names, n_rows)
  rhs_refs <- lapply(unlist(lapply(rhs_args, ir_index_refs), recursive = FALSE),
    ir_ref, grid_env = grid_env, env = env, static_names = static_names, n_rows = n_rows)
  bare <- setdiff(ir_bare_names(rhs_args), c(idx_names, vapply(rhs_refs, `[[`, character(1), "var")))
  bare_refs <- lapply(bare, \(v) list(var = v, bare = TRUE, axes = list()))
  list(id = id, type = type, kind = NA_character_, target = lhs_ref$var, lhs = lhs,
    rhs = rhs, dist = dist, truncated = truncated, code = code,
    index_names = idx_names, grid = grid, n_rows = n_rows, refs = c(list(lhs_ref), rhs_refs, bare_refs))
}

# x[i, j] over the grid: when x is an array, every axis has an index, and the lengths are 1 or the same n (n > 1), take
# x[cbind(i, j)] elementwise;
# in all other cases (a vector, an empty axis, different lengths) it is R's [
ir_elementwise_bracket <- function(x, ...) {
  idx <- tryCatch(list(...), error = function(e) NULL)
  d <- dim(x)
  if (!is.null(idx) && !is.null(d) && length(d) > 1 && length(idx) == length(d) &&
    all(vapply(idx, is.numeric, logical(1)))) {
    n <- max(lengths(idx))
    if (n > 1 && all(lengths(idx) %in% c(1, n))) return(x[do.call(cbind, lapply(idx, rep_len, n))])
  }
  base::`[`(x, ...)
}

# The index of one reference (v or v[...]) on each axis over the grid. Each axis is:
# - an integer vector (one value per row);
# - a list of integer vectors (a range a:b in the index, one segment per row);
# - NULL (a dynamic index: it depends on an unknown, for example mu[z[i]], and is taken to use the whole axis)
ir_ref <- function(e, grid_env, env, static_names, n_rows) {
  if (is.name(e)) return(list(var = as.character(e), bare = TRUE, axes = list()))
  idx <- as.list(e)[-(1:2)]
  axes <- lapply(idx, \(ix) {
    if (identical(ix, quote(expr = ))) return(NULL)
    if (!all(all.vars(ix) %in% static_names)) return(NULL)
    if (is.call(ix) && identical(ix[[1]], as.name(":"))) {
      end <- lapply(as.list(ix)[-1], \(en) {
        v <- eval(en, grid_env, env)
        ir_check_index(v, Inf, deparse1(en), as.character(e[[2]]))
        rep_len(as.integer(v), n_rows)
      })
      lo <- end[[1]]
      hi <- end[[2]]
      if (any(lo > hi)) {
        r <- which(lo > hi)[1]
        stop(sprintf("jaba: the range %s in %s runs backwards (%d:%d in row %d)", deparse1(ix), deparse1(e), lo[r], hi[r], r),
          call. = FALSE)
      }
      # Rows with the same range share one vector (most often every row is 1:K): the list only gets one more pointer, not one
      # copy per row
      key <- lo * (max(hi) + 1) + hi
      first <- which(!duplicated(key))
      segs <- mapply(seq.int, lo[first], hi[first], SIMPLIFY = FALSE)
      return(segs[match(key, key[first])])
    }
    v <- eval(ix, grid_env, env)
    ir_check_index(v, Inf, deparse1(ix), as.character(e[[2]]))
    if (length(v) > 1 && length(v) != n_rows) return(rep(list(as.integer(v)), n_rows))
    rep_len(as.integer(v), n_rows)
  })
  list(var = as.character(e[[2]]), bare = FALSE, axes = axes)
}

# The values of an index must be integers in 1..size. label: the index expression; var: the indexed variable; axis: the
# number of the axis (NULL when there is only one)
ir_check_index <- function(v, size, label, var, axis = NULL, where = NULL, allow_na = FALSE) {
  fail <- function(what, bad) {
    r <- which(bad)
    stop(sprintf("jaba: the index `%s` of `%s`%s%s %s (%d %s, first at position %d)", label, var,
      if (is.null(axis)) "" else sprintf(" (axis %d)", axis), if (is.null(where)) "" else sprintf(" in `%s`", where), what,
      length(r), if (length(r) == 1L) "case" else "cases", r[1]), call. = FALSE)
  }
  if (is.factor(v)) v <- as.integer(v)
  if (!is.numeric(v)) {
    stop(sprintf("jaba: the index `%s` of `%s` must be whole numbers from 1 up, not %s", label, var, class(v)[1]), call. = FALSE)
  }
  v <- as.vector(v)
  na <- is.na(v)
  if (any(na) && !allow_na) fail("has missing values; drop those rows or fill them in", na)
  if (any(na)) v <- v[!na]
  if (length(v) == 0L) return(invisible(TRUE))
  if (!is.integer(v) && any(v != floor(v))) fail("is not a whole number", v != floor(v))
  if (min(v) < 1) fail(sprintf("is %s, but elements are numbered from 1", format(min(v))), v < 1)
  if (max(v) > size) fail(sprintf("is %s, but `%s` has only %d elements%s", format(max(v)), var, as.integer(size),
    if (is.null(axis)) "" else " on that axis"), v > size)
  invisible(TRUE)
}

# The elements that a reference uses: list(row, elem), where elem is the column-major linear position in the variable
ir_ref_elems <- function(ref, dims, n_rows) {
  n_elem <- prod(dims)
  if (ref$bare) {
    return(list(row = rep(seq_len(n_rows), each = n_elem), elem = rep(seq_len(n_elem), n_rows)))
  }
  # When all rows have the same length on every axis (most often a whole range d[item, ], or ranges equally long in every
  # row), each axis is arranged as a "length × rows" matrix and expanded at once with one set of positions, not row by row
  mats <- lapply(seq_along(ref$axes), \(a) {
    ax <- ref$axes[[a]]
    if (is.null(ax)) return(list(full = seq_len(dims[a])))
    if (!is.list(ax)) return(matrix(ax, 1L))
    len <- lengths(ax)
    if (length(len) != n_rows || any(len != len[1L])) return(NULL)
    matrix(unlist(ax, use.names = FALSE), len[1L])
  })
  if (!any(vapply(mats, is.null, logical(1)))) {
    L <- vapply(mats, \(m) if (is.matrix(m)) nrow(m) else length(m$full), integer(1))
    P <- prod(L)
    if (P == 1L) {
      return(list(row = seq_len(n_rows), elem = ir_linear_index(lapply(mats, as.vector), dims)))
    }
    j <- seq_len(P) - 1L
    rep_each <- cumprod(c(1L, L))[seq_along(L)]
    cols <- lapply(seq_along(mats), \(a) {
      at <- (j %/% rep_each[a]) %% L[a] + 1L
      m <- mats[[a]]
      if (!is.matrix(m)) return(rep(m$full[at], n_rows))
      as.vector(m[at, , drop = FALSE])
    })
    return(list(row = rep(seq_len(n_rows), each = P), elem = ir_linear_index(cols, dims)))
  }
  axes <- lapply(seq_along(ref$axes), \(a) ref$axes[[a]] %||% rep(list(seq_len(dims[a])), n_rows))
  if (!any(vapply(axes, is.list, logical(1)))) {
    return(list(row = seq_len(n_rows), elem = ir_linear_index(axes, dims)))
  }
  # With ranges or dynamic axes: each row expands to the Cartesian product of the axes (the first axis varies fastest, as
  # in column-major order)
  axes <- lapply(axes, \(ax) if (is.list(ax)) ax else as.list(ax))
  len <- Reduce(`*`, lapply(axes, lengths))
  rep_each <- rep(1L, n_rows)
  cols <- vector("list", length(axes))
  for (a in seq_along(axes)) {
    cols[[a]] <- unlist(lapply(seq_len(n_rows), \(r) rep(rep(axes[[a]][[r]], each = rep_each[r]), length.out = len[r])))
    rep_each <- rep_each * lengths(axes[[a]])
  }
  list(row = rep(seq_len(n_rows), len), elem = ir_linear_index(cols, dims))
}

# Join the declarations into the whole model: kind, order of computation, row-level graph.
# Row r of a declaration is one "row" with the global number gid = gid0[k] + r. Everything is computed with vectorized
# index columns, without expanding node by node:
# - def[[v]]: which row defines each element of variable v (column-major linear position); NA for data and for elements
#   that are not defined
# - reads: data.frame(var, elem, row): row number row reads element number elem of v (without data used only as constants)
# - edges: data.frame(from, to): row -> row edges (the value defined by from is read by to), duplicates removed
ir_assemble <- function(decls, vars) {
  decls <- lapply(decls, \(d) {
    d$kind <- if (d$type == "determ") "det" else if (vars[[d$target]]$data) "lik" else "prior"
    d
  })
  n_rows <- vapply(decls, `[[`, integer(1), "n_rows")
  gid0 <- c(0L, cumsum(n_rows))[seq_along(decls)]
  def <- list()
  for (k in seq_along(decls)) {
    d <- decls[[k]]
    v <- d$target
    if (is.null(def[[v]])) def[[v]] <- rep(NA_integer_, prod(vars[[v]]$dims))
    el <- ir_ref_elems(d$refs[[1]], vars[[v]]$dims, d$n_rows)
    if (anyDuplicated(el$elem) || any(!is.na(def[[v]][el$elem]))) {
      stop(sprintf("jaba: some elements of `%s` are defined more than once", v), call. = FALSE)
    }
    def[[v]][el$elem] <- gid0[k] + el$row
  }
  reads <- ir_collect_reads(decls, vars, gid0)
  n_total <- sum(n_rows) + 1
  from <- unlist(lapply(split(seq_along(reads$var), factor(reads$var, levels = unique(reads$var))), \(at) {
    v <- reads$var[at[1L]]
    if (is.null(def[[v]])) rep(NA_integer_, length(at)) else def[[v]][reads$elem[at]]
  }), use.names = FALSE)
  has_from <- !is.na(from)
  from <- from[has_from]
  to <- reads$row[has_from]
  keep <- !duplicated(as.numeric(from) * n_total + to)
  edges <- list2DF(list(from = as.integer(from[keep]), to = as.integer(to[keep])))
  order <- ir_decl_order(decls, gid0, edges)
  row_decl <- rep(seq_along(decls), n_rows)
  row_stoch <- vapply(decls, \(d) d$type == "stoch", logical(1))[row_decl]
  list(decls = decls, vars = vars, order = order, gid0 = gid0, def = def, reads = reads, edges = edges,
    row_decl = row_decl, row_stoch = row_stoch, cache = new.env(parent = emptyenv()))
}

# The elements that each row reads: data.frame(var, elem, row)
ir_collect_reads <- function(decls, vars, gid0) {
  # Data used only as constants (covariates, indices) need not be recorded
  tracked <- names(vars)[vapply(vars, \(x) x$defined || !x$data, logical(1))]
  # One segment (elem, row) per variable; within a variable, duplicates are removed with a numeric key (unique() on a
  # data.frame first pastes to strings, ten times slower with a hundred thousand rows)
  n_total <- sum(vapply(decls, `[[`, integer(1), "n_rows")) + 1
  parts <- unlist(lapply(seq_along(decls), \(k) {
    d <- decls[[k]]
    lapply(Filter(\(r) r$var %in% tracked, d$refs[-1]), \(r) {
      el <- ir_ref_elems(r, vars[[r$var]]$dims, d$n_rows)
      list(var = r$var, elem = el$elem, row = gid0[k] + el$row)
    })
  }), recursive = FALSE)
  part_var <- vapply(parts, `[[`, character(1), "var")
  by_var <- lapply(split(parts, factor(part_var, levels = unique(part_var))), \(ps) {
    elem <- unlist(lapply(ps, `[[`, "elem"), use.names = FALSE)
    row <- unlist(lapply(ps, `[[`, "row"), use.names = FALSE)
    keep <- !duplicated(as.numeric(elem) * n_total + row)
    list(var = ps[[1]]$var, elem = elem[keep], row = row[keep])
  })
  n_by_var <- vapply(by_var, \(p) length(p$elem), integer(1))
  list2DF(list(var = rep(names(by_var), n_by_var),
    elem = as.integer(unlist(lapply(by_var, `[[`, "elem"), use.names = FALSE)),
    row = as.integer(unlist(lapply(by_var, `[[`, "row"), use.names = FALSE))))
}

# The order in which declarations are computed: deterministic ones in the topological order of their mutual dependencies
# (strongly connected components are flattened), stochastic ones last
ir_decl_order <- function(decls, gid0, edges) {
  e_from <- findInterval(edges$from - 1L, gid0)
  e_to <- findInterval(edges$to - 1L, gid0)
  keep <- e_from != e_to & !duplicated(e_from * (length(decls) + 1) + e_to)
  comps <- scc_topo(length(decls), e_from[keep], e_to[keep])
  ordered <- unlist(comps)
  is_det <- vapply(decls, \(d) d$type == "determ", logical(1))
  c(ordered[is_det[ordered]], which(!is_det))
}

# The variable names in an expression that do not stand in front of [ ] (function names do not count)
ir_bare_names <- function(e) {
  if (is.list(e)) return(unique(unlist(lapply(e, ir_bare_names))))
  if (is.name(e)) return(setdiff(as.character(e), ""))
  if (!is.call(e)) return(character())
  parts <- if (identical(e[[1]], as.name("["))) as.list(e)[-(1:2)] else as.list(e)[-1]
  unique(unlist(lapply(parts, ir_bare_names)))
}

# Flatten { } and for: each statement carries the list of (variable, range expression) of its outer loops
ir_flatten <- function(code, loops = list()) {
  if (is.call(code) && identical(code[[1]], as.name("{"))) {
    return(unlist(lapply(as.list(code)[-1], ir_flatten, loops = loops), recursive = FALSE))
  }
  if (is.call(code) && identical(code[[1]], as.name("for"))) {
    loop <- list(var = as.character(code[[2]]), range = code[[3]])
    return(ir_flatten(code[[4]], c(loops, list(loop))))
  }
  list(list(stmt = code, loops = loops))
}

# Loop grid: each row is one set of values of the loop variables; when an inner range depends on an outer variable, it is
# evaluated row by row
ir_loop_grid <- function(loops, env) {
  # Work on vectors, column by column: row indexing of a data.frame creates unique row names for every row, which is slow
  # and takes a lot of memory with large data
  n <- 1L
  cols <- list()
  for (lp in loops) {
    uses_outer <- any(all.vars(lp$range) %in% names(cols))
    if (!uses_outer) {
      vals <- eval(lp$range, env)
      cols <- lapply(cols, rep, each = length(vals))
      cols[[lp$var]] <- rep(vals, times = n)
      n <- n * length(vals)
    } else {
      vals <- lapply(seq_len(n), \(r) eval(lp$range, lapply(cols, `[`, r), env))
      len <- lengths(vals)
      cols <- lapply(cols, rep, times = len)
      cols[[lp$var]] <- as.integer(unlist(vals))
      n <- sum(len)
    }
  }
  if (length(cols) == 0) return(matrix(integer(0), 1, 0))
  matrix(as.integer(unlist(cols, use.names = FALSE)), n, length(cols), dimnames = list(NULL, names(cols)))
}

# All v[...] references in an expression (including nested references inside an index, such as the item[k] of a[item[k]])
ir_index_refs <- function(e) {
  if (!is.call(e)) return(list())
  if (identical(e[[1]], as.name("["))) {
    idx <- Filter(\(ix) !identical(ix, quote(expr = )), as.list(e)[-(1:2)])
    inner <- unlist(lapply(idx, ir_index_refs), recursive = FALSE)
    return(c(list(e), inner))
  }
  unlist(lapply(as.list(e)[-1], ir_index_refs), recursive = FALSE)
}

# The name of the variable on the left of a statement
ir_lhs_var <- function(st) {
  if (!is.call(st)) return("")
  lhs <- st[[2]]
  if (is.call(lhs) && !identical(lhs[[1]], as.name("["))) {
    stop(sprintf("jaba: the left side must be a variable, without a function: %s", deparse1(st)), call. = FALSE)
  }
  if (is.call(lhs)) as.character(lhs[[2]]) else as.character(lhs)
}

ir_read_decl <- function(item, k, env, targets) {
  st <- item$stmt
  op <- if (is.call(st)) as.character(st[[1]]) else ""
  if (!op %in% c("~", "<-")) stop(sprintf("jaba: not a BUGS declaration: %s", deparse1(st)), call. = FALSE)
  lhs <- st[[2]]
  rhs <- st[[3]]
  # Truncation T(distribution, lower, upper): standardized as in nimble to the distribution plus the two arguments lower_
  # and upper_; a missing bound is -Inf or Inf
  truncated <- op == "~" && is.call(rhs) && identical(rhs[[1]], as.name("T"))
  bounds <- NULL
  if (truncated) {
    if (length(rhs) != 4) stop(sprintf("jaba: T() needs a distribution and two bounds: %s", deparse1(st)), call. = FALSE)
    missing_bound <- \(b) identical(b, quote(expr = ))
    bounds <- list(lower_ = if (missing_bound(rhs[[3]])) -Inf else rhs[[3]],
      upper_ = if (missing_bound(rhs[[4]])) Inf else rhs[[4]])
    rhs <- rhs[[2]]
  }
  type <- if (op == "~") "stoch" else "determ"
  dist <- NA_character_
  if (type == "stoch") {
    sd <- standardize_dist(rhs)
    dist <- sd$dist
    rhs <- as.call(c(list(as.name(dist)), sd$args, bounds))
  }
  grid <- ir_loop_grid(item$loops, env)
  ir_decl(k, type, lhs, rhs, dist, truncated, st, grid, env, targets)
}

# The variable table: data (in data) or unknowns. Dimensions of an unknown: those of inits if given, otherwise the largest
# index used on each axis
ir_var_table <- function(decls, data, inits = list()) {
  targets <- unique(vapply(decls, `[[`, character(1), "target"))
  all_refs <- unlist(lapply(decls, `[[`, "refs"), recursive = FALSE)
  all_vars <- unique(c(targets, vapply(all_refs, `[[`, character(1), "var")))
  rows <- lapply(all_vars, \(v) {
    is_data <- v %in% names(data)
    src <- if (is_data) data[[v]] else inits[[v]]
    dims <- if (!is.null(src)) {
      dim(src) %||% length(src)
    } else {
      refs <- Filter(\(r) r$var == v && !r$bare, all_refs)
      n_axis <- if (length(refs) == 0) 0 else max(lengths(lapply(refs, `[[`, "axes")))
      if (n_axis == 0) 1L else {
        vapply(seq_len(n_axis), \(a) {
          # Take the maximum of each reference separately, without joining the indices of all rows into one vector
          vals <- unlist(lapply(refs, \(r) {
            ax <- if (length(r$axes) >= a) r$axes[[a]]
            if (length(ax) > 0) max(if (is.list(ax)) unlist(ax, use.names = FALSE) else ax)
          }))
          if (length(vals) == 0) NA_integer_ else as.integer(max(vals))
        }, integer(1))
      }
    }
    # The dimensions of data are fixed, so stop when an index goes beyond them; when the starting values are smaller than what
    # the model uses, the dimensions follow the model
    if (!is.null(src)) {
      refs <- Filter(\(r) r$var == v && !r$bare, all_refs)
      for (r in refs) {
        if (length(r$axes) != length(dims)) {
          stop(sprintf("jaba: `%s` has %d dimension(s) but the model gives it %d index(es)", v, length(dims), length(r$axes)), call. = FALSE)
        }
        for (a in seq_along(dims)) {
          ax <- r$axes[[a]]
          if (length(ax) == 0L) next
          top <- max(if (is.list(ax)) unlist(ax[!duplicated(ax)], use.names = FALSE) else ax)
          if (top <= dims[a]) next
          if (is_data) {
            stop(sprintf("jaba: the model reads element %d of `%s`%s, but it has only %d", top, v,
              if (length(dims) > 1L) sprintf(" (axis %d)", a) else "", dims[a]), call. = FALSE)
          }
          dims[a] <- top
        }
      }
    }
    if (anyNA(dims)) stop(sprintf("jaba: cannot tell the dimensions of `%s`; give it in `inits`", v), call. = FALSE)
    list(name = v, data = is_data, defined = v %in% targets, dims = as.integer(dims))
  })
  stats::setNames(rows, all_vars)
}

# Index columns of the axes -> column-major linear position (as in R arrays)
ir_linear_index <- function(cols, dims) {
  if (length(cols) == 0) return(NULL)
  lin <- cols[[1]]
  stride <- 1L
  for (a in seq_along(cols)[-1]) {
    stride <- stride * dims[a - 1]
    lin <- lin + (cols[[a]] - 1L) * stride
  }
  lin
}

# The node names of one declaration, written as in nimble ("y[3, 2]", "v[1, 1:2]", "alpha0")
ir_node_names <- function(decl) {
  axes <- decl$refs[[1]]$axes
  if (length(axes) == 0) return(rep(decl$target, decl$n_rows))
  txt <- lapply(axes, \(ax) {
    if (!is.list(ax)) return(as.character(ax))
    vapply(ax, \(s) if (length(s) == 1) as.character(s) else paste0(min(s), ":", max(s)), character(1))
  })
  sprintf("%s[%s]", decl$target, do.call(paste, c(txt, sep = ", ")))
}

# The standardized parameters of a stochastic declaration (the arguments of the distribution, without nimble's copies
# that start with . and without the truncation bounds)
ir_dist_args <- function(decl) {
  a <- as.list(decl$rhs)[-1]
  nm <- names(a) %||% character()
  a[!startsWith(nm, ".") & !nm %in% c("lower_", "upper_")]
}

# ---- Values: data, starting values, and which elements are observed ----

# The values of the variables (data and inits together), which elements of each variable are observed, and whether each
# row is data (stochastic, with all elements on the left observed).
# values: a named list with one array per variable (shaped by the dims of vars)
ir_set_values <- function(ir, values, data) {
  ir$values <- values
  ir$inputs <- data
  ir$observed <- lapply(ir$vars, \(x) {
    n <- prod(x$dims)
    if (!x$data) return(rep(FALSE, n))
    rep_len(!is.na(as.vector(data[[x$name]])), n)
  })
  row_obs <- ir$row_stoch
  for (v in names(ir$def)) {
    d <- ir$def[[v]]
    defined <- !is.na(d)
    unobserved <- if (ir$vars[[v]]$data) defined & !ir$observed[[v]] else defined
    row_obs[d[unobserved]] <- FALSE
  }
  ir$row_obs <- row_obs
  ir
}

# Variables in which some elements are constants and others have a prior (elements fixed by fix(), mi[1] <- 0): the values
# of the constants are put into $values first, so that an engine that reads values directly (without going through the
# deterministic rows) also gets them
ir_held_rows <- function(ir) {
  rows <- unlist(lapply(ir$def, \(d) {
    d <- unique(d[!is.na(d)])
    if (any(ir$row_stoch[d])) d[!ir$row_stoch[d]]
  }), use.names = FALSE)
  rows <- as.integer(rows)
  setdiff(rows, ir$edges$to[ir$edges$to %in% rows])
}

# The elements fixed by fix(): a list with the element positions of each variable. dsl_translate() writes them as
# x[...] <- x_fix_val[...], and when an engine gives the code and the constants to ir_compile(), only this name is left
ir_find_held <- function(ir) {
  out <- list()
  for (k in seq_along(ir$decls)) {
    d <- ir$decls[[k]]
    if (!identical(d$type, "determ")) next
    src <- if (is.call(d$rhs) && identical(d$rhs[[1L]], as.name("["))) d$rhs[[2L]] else d$rhs
    if (!is.name(src) || sub("_+$", "", as.character(src)) != paste0(sub("_+$", "", d$target), "_fix_val")) next
    if (is.null(ir$inputs[[as.character(src)]])) next
    out[[d$target]] <- sort(c(out[[d$target]], which(ir$def[[d$target]] %in% (ir$gid0[k] + seq_len(d$n_rows)))))
  }
  out
}

ir_fill_held <- function(ir) {
  rows <- ir_held_rows(ir)
  for (k in unique(ir$row_decl[rows])) {
    d <- ir$decls[[k]]
    r <- rows[ir$row_decl[rows] == k]
    env <- list2env(ir$inputs, parent = ir_fun_env())
    for (g in r) {
      index <- as.list(as.data.frame(d$grid[g - ir$gid0[k], , drop = FALSE]))
      val <- tryCatch(as.numeric(eval(d$rhs, index, env)), error = function(err) NA_real_)
      el <- which(ir$def[[d$target]] == g)
      if (length(val) == length(el) && !anyNA(val)) ir$values[[d$target]][el] <- val
    }
  }
  ir
}

# Fill data and inits into an array with the shape of the variable; data come first, everything else is NA
ir_fill_value <- function(x, data, inits) {
  dims <- x$dims
  out <- if (length(dims) > 1) array(NA_real_, dims) else rep(NA_real_, dims)
  put <- function(out, src) {
    if (is.null(src)) return(out)
    src_dims <- dim(src) %||% length(src)
    vals <- as.numeric(src)
    if (length(vals) == length(out)) {
      keep <- !is.na(vals)
      out[keep] <- vals[keep]
      return(out)
    }
    # An array smaller than the variable goes into the leading block (for example inits gives only b[1:3] and the model uses
    # b[1:5])
    if (length(src_dims) == length(dims) && all(src_dims <= dims)) {
      pos <- if (length(dims) == 1) seq_along(vals) else arrayInd(seq_along(vals), src_dims)
      keep <- !is.na(vals)
      if (is.matrix(pos)) out[pos[keep, , drop = FALSE]] <- vals[keep] else out[pos[keep]] <- vals[keep]
      return(out)
    }
    stop(sprintf("jaba: `%s` has %d values but the model uses %s", x$name, length(vals),
      paste(dims, collapse = " x ")), call. = FALSE)
  }
  out <- put(out, inits[[x$name]])
  put(out, data[[x$name]])
}

# ---- Queries on the graph ----

ir_n_rows <- function(ir) length(ir$row_decl)

# The rows of declaration k
ir_decl_rows <- function(ir, k) ir$gid0[k] + seq_len(ir$decls[[k]]$n_rows)

# The rows that define some elements of the variables vars (only those elements when elems is given)
ir_var_rows <- function(ir, vars, elems = NULL) {
  out <- unlist(lapply(vars, \(v) {
    d <- ir$def[[v]]
    if (is.null(d)) return(integer())
    if (!is.null(elems)) d <- d[elems]
    d[!is.na(d)]
  }), use.names = FALSE)
  sort(unique(out))
}

# The rows that read the variables vars (some of their elements)
ir_var_readers <- function(ir, vars, elems = NULL) {
  sel <- ir$reads$var %in% vars
  if (!is.null(elems)) sel <- sel & ir$reads$elem %in% elems
  unique(ir$reads$row[sel])
}

# The neighbours of each row: dir = "down" are the rows that read it, "up" the rows that it reads. Stored as two integer
# vectors, not as a list with one vector per row:
# the neighbours of row g are to[(at[g] + 1):at[g + 1]], in the same order as ir$edges
ir_neighbour_index <- function(ir, dir) {
  if (is.null(ir$cache[[dir]])) {
    from <- if (dir == "down") ir$edges$from else ir$edges$to
    to <- if (dir == "down") ir$edges$to else ir$edges$from
    ir$cache[[dir]] <- list(at = c(0L, cumsum(tabulate(from, ir_n_rows(ir)))),
      to = if (is.unsorted(from)) to[order(from, method = "radix")] else to)
  }
  ir$cache[[dir]]
}

# The neighbours of the rows in rows, joined in the order of rows. from is the row that each neighbour comes from, n the
# number of neighbours of each row
ir_neighbours <- function(ir, rows, dir = "down", with_from = FALSE) {
  x <- ir_neighbour_index(ir, dir)
  first <- x$at[rows]
  n <- x$at[rows + 1L] - first
  to <- x$to[sequence(n, first + 1L)]
  if (with_from) list(from = rep(rows, n), to = to, n = n) else to
}

# Downstream (like getDependencies of nimble): start from the rows seed, go down through deterministic rows, and stop at
# stochastic rows (the stochastic row itself counts).
# first: the rows that read the starting point directly (used when the starting point is an element of a variable without
# a declaration, for example a parameter without a prior)
# through_stoch = TRUE: continue downward through stochastic rows too (everything downstream)
ir_dependents <- function(ir, seed, first = integer(), self = TRUE, stoch_only = FALSE, through_stoch = FALSE) {
  go <- if (through_stoch) rep(TRUE, ir_n_rows(ir)) else !ir$row_stoch
  seen <- logical(ir_n_rows(ir))
  seen[seed] <- TRUE
  seen[first] <- TRUE
  frontier <- unique(c(seed, first[go[first]]))
  while (length(frontier) > 0) {
    kids <- ir_neighbours(ir, frontier)
    kids <- unique(kids[!seen[kids]])
    seen[kids] <- TRUE
    frontier <- kids[go[kids]]
  }
  out <- which(seen)
  if (!self) out <- setdiff(out, seed)
  if (stoch_only) out <- out[ir$row_stoch[out]]
  out
}

# Depth of the dependencies within a set of rows: rows without a parent in the set are level 1; the others are the deepest
# level among their parents in the set + 1 (longest path)
ir_row_levels <- function(ir, gids) {
  sel <- ir$edges$from %in% gids & ir$edges$to %in% gids & ir$edges$from != ir$edges$to
  pos_f <- match(ir$edges$from[sel], gids)
  pos_t <- match(ir$edges$to[sel], gids)
  n <- length(gids)
  indeg <- tabulate(pos_t, n)
  kids <- split(pos_t, factor(pos_f, levels = seq_len(n)))
  lev <- integer(n)
  frontier <- which(indeg == 0)
  depth <- 1L
  while (length(frontier) > 0) {
    lev[frontier] <- depth
    k <- unlist(kids[frontier], use.names = FALSE)
    if (length(k) > 0) {
      cnt <- tabulate(k, n)
      indeg <- indeg - cnt
      frontier <- which(cnt > 0 & indeg == 0)
    } else {
      frontier <- integer()
    }
    depth <- depth + 1L
  }
  if (any(lev == 0)) stop("jaba: the model has a cycle between elements", call. = FALSE)
  lev
}

# The order in which a set of rows is computed (topological order; by row number within a level)
ir_topo_order <- function(ir, gids) order(ir_row_levels(ir, gids), gids)

# The element positions of each node of variable v: one node per row that defines it; without any declaration the whole
# variable is one node (like expandNodeNames(v) of nimble). stoch_only: only stochastic rows
ir_node_elems <- function(ir, v, stoch_only = FALSE) {
  d <- ir$def[[v]]
  if (is.null(d) || all(is.na(d))) return(if (stoch_only) list() else list(seq_len(prod(ir$vars[[v]]$dims))))
  by_row <- split(seq_along(d), d)
  rows <- as.integer(names(by_row))
  keep <- if (stoch_only) ir$row_stoch[rows] else rep(TRUE, length(rows))
  unname(by_row[keep])
}

# Elements to be estimated: those defined by a stochastic declaration and not observed (for a partly observed variable
# only the missing ones).
# Parameters without a prior declaration: all elements except those with a deterministic declaration (for example with
# mi[1] <- 0, mi[2] is estimated)
ir_est_elems <- function(ir, v) {
  n <- prod(ir$vars[[v]]$dims)
  d <- ir$def[[v]] %||% rep(NA_integer_, n)
  defined <- !is.na(d)
  stoch <- rep(FALSE, n)
  stoch[defined] <- ir$row_stoch[d[defined]]
  est <- which(stoch & !ir$observed[[v]])
  if (length(est) > 0) return(est)
  which(!(defined & !stoch))
}

# The stochastic rows of variable v that are not observed (like expandNodeNames(v) of nimble, then isStoch and not isData)
ir_latent_rows <- function(ir, v) {
  rows <- ir_var_rows(ir, v)
  rows[ir$row_stoch[rows] & !ir$row_obs[rows]]
}

# The name of the distribution of a row (NA for a deterministic row)
ir_row_dist <- function(ir, g) {
  vapply(ir$decls, `[[`, character(1), "dist")[ir$row_decl[g]]
}

# The elements that a row defines (positions in the variable on the left)
ir_row_elems <- function(ir, g) {
  d <- ir$decls[[ir$row_decl[g]]]
  which(ir$def[[d$target]] == g)
}

ir_builtin_funs <- list(
  ilogit = stats::plogis,
  expit = stats::plogis,
  logit = stats::qlogis,
  iprobit = stats::pnorm,
  phi = stats::pnorm,
  probit = stats::qnorm,
  icloglog = function(x) -expm1(-exp(x)),
  cloglog = function(p) log(-log1p(-p)),
  inprod = function(a, b) sum(a * b),
  pow = function(a, b) a^b,
  equals = function(a, b) as.numeric(a == b),
  step = function(x) as.numeric(x >= 0),
  logfact = function(x) lgamma(x + 1),
  loggam = lgamma,
  inverse = solve,
  softmax = function(x) { m <- max(x); ex <- exp(x - m); ex / sum(ex) },
  log_mix = function(p, lp1, lp2) {
    a <- log(p) + lp1
    b <- log1p(-p) + lp2
    m <- pmax(a, b)
    m + log(exp(a - m) + exp(b - m))
  },
  log_mix_k = function(w, ...) {
    lps <- list(...)
    K <- length(lps)
    w <- as.numeric(w)
    terms <- lapply(seq_len(K), \(k) log(w[k]) + lps[[k]])
    m <- Reduce(pmax, terms)
    m + log(Reduce(`+`, lapply(terms, \(t) exp(t - m))))
  },
  stukel = function(eta, a1, a2) {
    up <- pmax(eta, 0)
    lo <- pmin(eta, 0)
    h <- ifelse(eta >= 0,
      if (abs(a1) < 1e-8) up else if (a1 > 0) (exp(a1 * up) - 1) / a1 else -log1p(-a1 * up) / a1,
      if (abs(a2) < 1e-8) lo else if (a2 > 0) -(exp(-a2 * lo) - 1) / a2 else log1p(a2 * lo) / a2
    )
    stats::plogis(h)
  },
  softplus = function(x) pmax(x, 0) + log1p(exp(-abs(x))),
  log_cosh = function(x) { ax <- abs(x); ax + log1p(exp(-2 * ax)) - log(2) },
  nn_monotone = function(x, w1, b1, w2, b2 = 0) {
    sp <- function(v) log1p(exp(v))  # without pmax() the engines see that it is smooth; a weight is never near 700
    sum(sp(w2) * tanh(sp(w1) * x + b1)) + b2
  },
  nn_mlp = function(x, w1, b1, w2, b2 = 0) {
    sum(w2 * tanh(w1 * x + b1)) + b2
  }
)

ir_fun_env <- function() {
  list2env(utils::modifyList(ir_builtin_funs, getOption("jaba.graph.custom_funs", list())), parent = baseenv())
}

# All upstream rows (also continuing upward through stochastic rows), without rows themselves
ir_ancestors <- function(ir, rows) {
  seen <- logical(ir_n_rows(ir))
  frontier <- unique(rows)
  while (length(frontier) > 0) {
    ups <- ir_neighbours(ir, frontier, "up")
    ups <- unique(ups[!seen[ups]])
    seen[ups] <- TRUE
    frontier <- ups
  }
  setdiff(which(seen), rows)
}

# The node name of a row (for error messages)
ir_row_name <- function(ir, g) {
  k <- ir$row_decl[g]
  ir_node_names(ir$decls[[k]])[g - ir$gid0[k]]
}

# The names of elements ("b[2]", "S[1,2]", a scalar is "a")
ir_elem_names <- function(ir, v, elems) {
  dims <- ir$vars[[v]]$dims
  if (prod(dims) == 1 && length(dims) == 1) return(rep(v, length(elems)))
  sub <- arrayInd(elems, dims)
  sprintf("%s[%s]", v, apply(sub, 1, paste, collapse = ","))
}

