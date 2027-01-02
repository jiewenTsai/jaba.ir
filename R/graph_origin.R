# Check of the origin and the scale with "ml": read from the graph, without fitting and without values for the unknowns.
#
# An integrated variable is written as mean + standard deviation * z, where z is the standardized variable. Look for a
# change that changes the parameters to be estimated but leaves every line, and every power of z, as it is.
# If there is one, the origin or the scale is not fixed. A maximised variable has no prior with "ml", so its prior does
# not count.
#   1 Read: each declaration of the IR becomes a polynomial; every index and all data are already in the columns of the IR
#   2 Equations: take the derivative with respect to each parameter element, see R/graph_origin_algebra.R
#   3 Solve: if a parameter is still not fixed after the elimination, say which others it moves with
# Rows are handled group by group: rows that read the same parameters are one group, within which only the data values
# differ. Start with one group and split only when different elements are read

# Returns list(status, moves, latent, kind, fix, line, note)
#   status: "fixed", "not fixed", "not read"
#   moves: the parameters that move together (node, element, change). kind: "level", "scale", "trade" (only parameters
#   move), "centring" (the centring is written in the expression)
#   latent: the integrated variables that move along. fix: one way to fix it (lines of the model). line: the line that
#   cannot be read. note: variables that the user centred
graph_origin <- function(g) {
  o <- NULL
  # When the check itself cannot finish (the expression is too long), it is "not read" and does not block the user's model
  tryCatch({
    g <- origin_rows(g)
    o <- origin_of_graph(g)
    origin_answer(g, o)
  }, error = \(e) {
    seen <- Filter(\(x) isTRUE(x$observed), g$nodes)
    line <- if (length(o$unread) > 0L) o$unread[[1L]] else list(node = seen[[1L]]$vars[1L], why = conditionMessage(e))
    list(status = "not read", latent = graph_with(g, "integrate_out"), line = line)
  })
}

# The graph with the rows of the data that say something new to the check. Two rows give the same equations when they agree in all columns
# that the lines read. Persons count as equal when their variables are integrated out and have the same distribution: in a 2PL of 50,000
# persons and 40 items the 40 rows of one person are left. Read from the statements; where that is not enough all rows stay
origin_rows <- function(g) {
  if (length(graph_with(g, "condition_out")) > 0L) return(g)
  lines <- lapply(g$nodes, `[[`, "rhs")
  used <- unique(unlist(lapply(lines, all.vars)))
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"))
  width <- vapply(g$data, \(x) if (is.null(dim(x))) length(x) else nrow(x), 1L)
  for (n in setdiff(unique(width[intersect(seen, names(g$data))]), 1L)) {
    own <- intersect(names(g$data)[width == n], c(used, seen))
    hidden <- Filter(\(x) !isTRUE(x$observed) && x$op == "~" && !isTRUE(graph_size(g)[[x$name]]$dim[1L] != n), g$nodes)
    counted <- any(vapply(g$data[intersect(used, names(g$data))], \(x) identical(as.numeric(x)[1L], as.numeric(n)) && length(x) == 1L, NA))  # rep(0, M)
    if (length(hidden) > 0L || counted || any(vapply(g$data[own], \(x) !is.null(dim(x)) || !is.atomic(x), NA))) next
    how <- origin_row_use(lines, own)
    if (is.null(how)) next
    code <- lapply(stats::setNames(nm = own), \(v) {
      x <- g$data[[v]]
      if (v %in% setdiff(seen, used) && is.null(g$nodes[[v]]$censor)) return(is.na(x))
      law <- origin_unit_law(g, how[[v]], v, lines)
      if (is.null(law)) x else if (length(law) == 1L) rep(x[1L], n) else if (is.numeric(x)) law[x] else x
    })
    key <- rep(1, n)
    for (x in code) {
      x <- match(x, unique(x))
      key <- key + max(key) * (x - 1)
      key <- match(key, unique(key))
    }
    keep <- !duplicated(key)
    units <- setdiff(names(Filter(\(h) !is.null(h) && !"" %in% h, how)), seen)
    for (v in own) g$data[[v]] <- (if (v %in% units) code else g$data)[[v]][keep]
    g$cache <- new.env(parent = emptyenv())
  }
  g
}

# How the lines read the columns `own`: "" as a value, or the names of the variables that the column is the first index of. NULL when a
# line reads a whole column at once, as in mean(x)
origin_row_use <- function(lines, own) {
  by_row <- c("(", "+", "-", "*", "/", "^", "[", "ifelse", "==", "!=", "<", ">", "<=", ">=", "&", "|", "!", "exp", "log", "sqrt", "plogis", "ilogit", "pnorm", "phi",
    "mixture", "loglik", "censor", names(dsl_dist_table()))
  how <- list()
  whole <- FALSE
  walk <- function(e, rowwise) {
    if (is.name(e) && as.character(e) %in% own) {
      how[[as.character(e)]] <<- union(how[[as.character(e)]], "")
      if (!rowwise) whole <<- TRUE
    }
    if (!is.call(e)) return()
    f <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    rest <- as.list(e)[-1L]
    if (f == "[" && is.name(e[[2L]])) {
      if (as.character(e[[2L]]) %in% own) whole <<- TRUE
      rest <- rest[-1L]
      if (is.name(rest[[1L]]) && as.character(rest[[1L]]) %in% own) {
        how[[as.character(rest[[1L]])]] <<- union(how[[as.character(rest[[1L]])]], as.character(e[[2L]]))
        rest <- rest[-1L]
      }
    }
    for (x in Filter(Negate(dsl_is_empty), rest)) walk(x, rowwise && f %in% by_row)
  }
  for (e in lines) walk(e, TRUE)
  if (!whole) how
}

# The units that a column points to: for each unit the first one with the same distribution, or 1 when all have the same. NULL when the
# column is read in another way too, or when the distribution of a unit is not that of its own row
origin_unit_law <- function(g, vars, column, lines) {
  if (length(vars) == 0L || !all(vars %in% names(g$nodes))) return()
  dims <- graph_dims(g)
  n <- dims[[vars[1L]]][1L]
  groups <- character()
  ok <- TRUE
  see <- function(v) {
    x <- g$nodes[[v]]
    if (v %in% names(g$data) || isTRUE(x$fixed) || !isTRUE(dims[[v]][1L] == n) || (x$op == "~" && (dist_is_chain(x$dist) || !v %in% graph_with(g, "integrate_out")))) return(ok <<- FALSE)
    if (any(vapply(graph_reads(x$rhs, names(g$nodes)), \(r) length(r$index) > 0L && isTRUE(dims[[r$var]][1L] == n), NA))) return(ok <<- FALSE)
    for (u in all.vars(x$rhs)) {
      if (u %in% names(g$nodes)) {
        if (!isTRUE(dims[[u]][1L] != n)) see(u)
      } else if (NROW(g$data[[u]]) == n) {
        if (is.null(dim(g$data[[u]]))) groups <<- union(groups, u) else ok <<- FALSE
      }
    }
  }
  for (v in vars) see(v)
  # Read by this column only: theta[p1] - theta[p2] compares two persons
  reads <- unlist(lapply(lines, graph_reads, nodes = vars), recursive = FALSE)
  if (!ok || !all(vapply(reads, \(r) length(r$index) == 0L || identical(r$index[1L], column), NA))) return()
  if (length(groups) == 0L) return(1L)
  key <- do.call(paste, c(g$data[groups], sep = "\r"))
  match(key, key)
}

origin_answer <- function(g, o) {
  moved <- lapply(origin_free(o), \(f) origin_describe(o, f))
  centred <- lapply(moved, \(m) origin_centring(g, o, m))
  note <- unlist(centred)
  moved <- moved[lengths(centred) == 0L]
  # When all parameters in a line that cannot be read are already fixed, it cannot change anything
  unread <- if (length(moved) > 0L) o$unread else Filter(\(x) length(setdiff(x$params, o$settled)) > 0L, o$unread)
  if (length(unread) > 0L) return(list(status = "not read", latent = o$integrated, line = unread[[1L]]))
  if (length(moved) == 0L) return(list(status = "fixed", latent = o$integrated, note = note))
  # Report those with shifts only first
  m <- moved[[order(vapply(moved, \(m) m$kind == "scale", NA), vapply(moved, \(m) nrow(m$moves), 1L))[1L]]]
  c(list(status = "not fixed"), m[c("kind", "latent", "moves")], list(fix = if (m$kind != "centring") origin_fix(g, o, m)))
}

# integrated: the integrated variables, by default those written in the graph
origin_of_graph <- function(g, integrated = graph_with(g, "integrate_out")) {
  vars <- \(keep) unlist(lapply(Filter(keep, g$nodes), `[[`, "vars"), use.names = FALSE)
  origin_solve(graph_ir(g), integrated = vars(\(x) x$name %in% integrated), corr = vars(\(x) x$dist %in% "lkj_corr"),
    conditioned = vars(\(x) x$name %in% graph_with(g, "condition_out")))
}

# When the parameter free can move by itself: what moves with it, and how
origin_describe <- function(o, free) {
  d <- origin_direction(o, free)
  ids <- as.integer(names(d))
  at <- o$place[names(d)]
  # A change proportional to the parameter itself is a scaling
  scales <- vapply(seq_along(ids), \(i) all(origin_power_of(o, names(d[[i]]), ids[i]) >= 1), NA)
  moves <- data.frame(node = vapply(at, `[[`, "", "v"), element = o$name[ids], change = ifelse(scales, "scale", "shift"),
    at = vapply(at, `[[`, 1L, "el"), row.names = NULL)
  moves <- moves[order(moves$node, moves$at), ]
  # Do the integrated variables move? If the coefficient in front of z changes, it is a scaling
  moved <- lapply(o$form, \(ps) unlist(lapply(ps, \(p) names(origin_move(o, p, d)))))
  latent <- names(Filter(length, moved))
  z <- any(vapply(moved, \(k) any(o$z[origin_ids(o, k)]), NA))
  kind <- if (length(latent) > 0L) if (z) "scale" else "level" else if (length(unique(moves$node)) == 1L && !any(scales)) "centring" else "trade"
  list(kind = kind, latent = latent, moves = moves, direction = d)
}

# Centring written by the user (b <- b0 - mean(b0)): everything that moves belongs to one variable, which is read only by
# one `<-` line; that line has only parameters, and the value it computes does not move.
# If so, returns c(b = "b0")
origin_centring <- function(g, o, m) {
  v <- unique(m$moves$node)
  if (length(v) != 1L || length(m$latent) > 0L) return()
  reads <- \(x) unique(vapply(x$reads, `[[`, "", "var"))
  readers <- Filter(\(x) v %in% reads(x), g$nodes)
  if (length(readers) != 1L || readers[[1L]]$op != "<-") return()
  x <- readers[[1L]]
  params <- setdiff(graph_unknown(g), graph_with(g, "integrate_out"))
  if (!all(reads(x) %in% params) || any(setdiff(all.vars(x$rhs), names(g$nodes)) %in% names(g$data))) return()
  o$n <- 1L
  o$dat <- integer()
  o$z_at <- list()
  still <- vapply(seq_len(prod(o$ir$vars[[x$name]]$dims)), \(el) length(origin_move(o, origin_element(o, x$name, el), m$direction)) == 0L, NA)
  if (all(still)) stats::setNames(v, x$name)
}

# One way to fix it. Fix one element, check again, and fix one more if another direction is left. Returns lines of the
# model, named by node
origin_fix <- function(g, o, m) {
  ir <- o$ir
  put <- NULL
  for (round in 1:8) {
    dist <- vapply(m$moves$node, \(v) g$nodes[[v]]$dist %||% "", "")
    positive <- dist_is_positive(dist)
    scalar <- vapply(m$moves$node, \(v) prod(ir$vars[[v]]$dims) == 1, NA)
    whole <- dist_out(dist) %in% c("corr", "vector", "matrix")
    scale <- m$moves$change == "scale"
    pick <- order(whole, if (m$kind == "level") scale else !scale, if (m$kind == "scale") !positive else positive, !scalar)[1L]
    put <- rbind(put, data.frame(m$moves[pick, ], value = if (scale[pick] || positive[pick]) 1 else 0))
    o <- origin_solve(ir, o$integrated, o$corr, o$conditioned, set = stats::setNames(put$value, put$element))
    left <- Filter(\(m) is.null(origin_centring(g, o, m)), lapply(origin_free(o), \(f) origin_describe(o, f)))
    if (length(left) == 0L) break
    m <- left[[1L]]
  }
  vapply(split(put, put$node), \(p) origin_fix_line(g, p$node[1L], ir$vars[[p$node[1L]]]$dims, p$at, p$value), "")
}

# mu <- 0, or b ~ normal(0, 1, dim = J) |> fix(replace(rep(NA, 6), 1, 0))
origin_fix_line <- function(g, v, dims, at, value) {
  if (prod(dims) == 1) return(sprintf("%s <- %g", v, value))
  line <- Filter(\(s) identical(s[[1L]], as.name("~")) && v %in% dsl_parse_lhs_vars(s[[2L]]), as.list(g$model$expr)[-1L])[[1L]]
  rhs <- line[[3L]]
  held <- is.call(rhs) && identical(rhs[[1L]], as.name("fix"))
  old <- if (held) deparse1(rhs[[3L]]) else if (length(dims) == 1L) sprintf("rep(NA, %d)", dims) else sprintf("array(NA, c(%s))", paste(dims, collapse = ", "))
  many <- \(x) if (length(x) == 1L) format(x) else sprintf("c(%s)", paste(x, collapse = ", "))
  sprintf("%s ~ %s |> fix(replace(%s, %s, %s))", deparse1(line[[2L]]), deparse1(if (held) rhs[[2L]] else rhs), old, many(at), many(unique(value)))
}

# One check. conditioned: the variables that are conditioned on, see R/graph_origin_condition.R.
# set: elements that are also treated as numbers (a named numeric vector with names from origin_name()), used to see
# whether a change would be enough
origin_solve <- function(ir, integrated, corr = character(), conditioned = character(), set = numeric()) {
  o <- origin_new()
  o$ir <- ir
  o$integrated <- integrated
  o$corr <- corr
  o$conditioned <- conditioned
  o$set <- set
  o$pivot <- o$unread <- o$code <- o$form <- o$place <- list()
  o$known <- new.env(hash = TRUE)
  o$seen <- character()
  o$reads <- 0L
  o$reached <- logical(ir_n_rows(ir))
  observed <- which(ir$row_obs)
  # A censored value is not observed, but its own line must be included
  dist <- vapply(ir$decls, `[[`, "", "dist")
  interval <- dist[ir$row_decl[observed]] %in% "dinterval"
  if (any(interval)) {
    up <- ir_neighbours(ir, observed[interval], "up")
    observed <- union(observed[!interval], up[ir$row_stoch[up]])
  }
  o$all <- origin_params_of(o, observed)
  o$block <- lapply(stats::setNames(nm = conditioned), \(v) origin_blocks(o, v, observed))
  origin_simplex(o)
  todo <- observed
  done <- logical(ir_n_rows(ir))
  # The observed lines, then the integrated variables that they read: the class probabilities and the shape of the
  # distribution must not change either
  while (length(todo) > 0L && !origin_settled(o)) {
    done[todo] <- TRUE
    for (k in unique(ir$row_decl[todo])) {
      rows <- todo[ir$row_decl[todo] == k] - ir$gid0[k]
      # An error of the check itself also counts as "not read" and does not block the user's model
      tryCatch(origin_line(o, k, rows), error = \(e) {
        o$unread[[length(o$unread) + 1L]] <- list(node = ir$decls[[k]]$target, why = conditionMessage(e), params = origin_params_of(o, ir$gid0[k] + rows))
      })
    }
    todo <- which(o$reached & !done)
  }
  o$settled <- o$name[as.integer(setdiff(o$seen, origin_free(o)))]
  o
}

# The elements of dirichlet() add up to 1, so the changes add up to 0
origin_simplex <- function(o) {
  for (k in which(vapply(o$ir$decls, \(d) d$dist %in% "ddirch" && !d$target %in% o$integrated, NA))) {
    v <- o$ir$decls[[k]]$target
    if (any(o$ir$observed[[v]])) next
    o$n <- 1L
    for (el in split(seq_along(o$ir$def[[v]]), o$ir$def[[v]])) {
      if (!any(origin_name(o$ir, v, el) %in% o$all)) next
      p <- lapply(el, \(i) origin_parameter(o, v, i))
      origin_push(o, origin_grad(o, Reduce(origin_sum, Filter(Negate(origin_is_data), p), numeric())))
    }
  }
}

origin_free <- function(o) setdiff(o$seen, names(o$pivot))

# All parameters in the objective are fixed; the remaining rows will not change the answer
origin_settled <- function(o) length(o$conditioned) == 0L && length(o$pivot) >= length(o$all)

origin_name <- function(ir, v, el) ir_elem_names(ir, v, el)

# The parameter elements that these rows read, through computed and integrated variables
origin_params_of <- function(o, rows) {
  ir <- o$ir
  if (is.null(o$read_by)) o$read_by <- split(seq_along(ir$reads$row), factor(ir$reads$row, levels = seq_len(ir_n_rows(ir))))
  seen <- logical(ir_n_rows(ir))
  out <- character()
  while (length(rows) > 0L) {
    seen[rows] <- TRUE
    at <- unlist(o$read_by[rows], use.names = FALSE)
    by_var <- split(ir$reads$elem[at], ir$reads$var[at])
    rows <- integer()
    for (v in names(by_var)) {
      el <- unique(by_var[[v]])
      el <- el[!ir$observed[[v]][el]]
      if (length(el) == 0L) next
      g <- if (v %in% o$corr) rep(NA_integer_, length(el)) else (ir$def[[v]] %||% rep(NA_integer_, max(el)))[el]
      up <- !is.na(g) & (!ir$row_stoch[g] | v %in% o$integrated)
      rows <- c(rows, g[up])
      if (any(!up) && !v %in% o$conditioned) out <- c(out, origin_name(ir, v, origin_same(o, v, el[!up])))
    }
    rows <- unique(rows)
    rows <- rows[!seen[rows]]
  }
  # The diagonal of a correlation matrix is 1
  diagonal <- unlist(lapply(o$corr, \(v) origin_name(ir, v, (seq_len(ir$vars[[v]]$dims[1L]) - 1L) * (ir$vars[[v]]$dims[1L] + 1L) + 1L)))
  setdiff(unique(out), c(diagonal, names(o$set)))
}

# The upper and lower triangles of a symmetric matrix are the same parameters
origin_same <- function(o, v, el) {
  if (!origin_is_symmetric(o, v)) return(el)
  n <- o$ir$vars[[v]]$dims[1L]
  row <- (el - 1L) %% n
  col <- (el - 1L) %/% n
  as.integer(pmin(row, col) * n + pmax(row, col) + 1L)
}

origin_is_symmetric <- function(o, v) {
  if (v %in% o$corr) return(TRUE)
  g <- o$ir$def[[v]]
  !is.null(g) && !is.na(g[1L]) && o$ir$row_stoch[g[1L]] && o$ir$decls[[o$ir$row_decl[g[1L]]]]$dist %in% c("dwish", "dinvwish")
}

# ---- Some rows of one declaration ----

# Start as one group. Split when different parameters are read; when a categorical latent variable is read, compute once
# for each class
origin_line <- function(o, k, rows, classes = list()) {
  if (origin_settled(o)) return(invisible())
  o$n <- length(rows)
  o$dat <- o$mixed <- integer()
  o$touched <- FALSE
  o$bound <- list()
  o$z_at <- o$class_at <- list()
  o$class_order <- character()
  o$classes <- classes
  o$depth <- 0L
  again <- tryCatch({
    eqs <- unlist(lapply(origin_held(o, k, rows), \(p) origin_equations(o, p)), recursive = FALSE)
    if (length(o$conditioned) > 0L) origin_check_conditioned(o, eqs)
    # The simple ones first
    for (g in eqs[order(vapply(eqs, \(g) sum(lengths(g)), 1L))]) origin_push(o, g)
    if (length(o$mixed) > 0L) list(key = origin_value_key(o, o$mixed), bound = o$bound)
  }, origin_split = identity, origin_class = identity)
  if (inherits(again, "origin_class")) for (value in again$values) origin_line(o, k, rows, c(classes, list(value)))
  if (is.null(again$key)) return(invisible())
  for (part in split(rows, again$key)) {
    # The equation of every row is a combination of bound. When all of bound is already satisfied, the remaining values add
    # nothing
    if (!is.null(again$bound) && all(vapply(again$bound, \(g) length(origin_reduce(o, g)) == 0L, NA))) return(invisible())
    origin_line(o, k, part, classes)
  }
}

# The quantities of a line that must not change
origin_held <- function(o, k, rows) {
  d <- o$ir$decls[[k]]
  if (!d$target %in% o$integrated || o$ir$row_obs[o$ir$gid0[k] + rows[1L]]) return(origin_held_observed(o, d, k, rows))
  if (ir_dist_listed(d$dist)) return(origin_held_observed(o, d, k, rows))
  origin_latent_parts(o, d, k, rows)$shape
}

origin_held_observed <- function(o, d, k, rows) {
  code <- origin_code(o, k)
  arg <- \(n) if (!is.null(code[[n]])) origin_value(o, code[[n]], k, rows)
  args <- \(n) unlist(lapply(n, \(x) origin_list(arg(x))), recursive = FALSE)
  ends <- args(intersect(c("lower_", "upper_"), names(code)))
  ends <- Filter(\(x) !origin_is_data(x), ends)
  minus <- \(a, b) origin_each(o, "-", a, b)
  times <- \(a, b) origin_each(o, "*", a, b)
  held <- switch(d$dist,
    dordlogit = , dordprobit = minus(arg("cut"), arg("eta")),
    dpcm = , dtppcm = times(arg("disc"), minus(arg("eta"), arg("cut"))),
    dcatlogit = {
      z <- origin_list(arg("z"))
      lapply(z[-1L], minus, z[[1L]])
    },
    dcat = {
      # The probabilities are normalized, so only ratios count
      p <- origin_list(arg("prob"))
      zero <- vapply(p, \(x) origin_is_data(x) && all(x == 0), NA)
      if (any(vapply(p, \(x) origin_is_data(x) && any(x == 0) && !all(x == 0), NA))) origin_split(do.call(paste, lapply(Filter(origin_is_data, p), \(x) rep_len(x == 0, o$n))))
      p <- p[!zero]
      base <- which.min(lengths(p))
      lapply(p[-base], \(x) origin_each(o, "/", x, p[[base]]))
    },
    dmnorm = {
      cov <- code$cov
      if (is.call(cov) && identical(cov[[1L]], as.name("inverse"))) cov <- cov[[2L]]
      c(origin_list(arg("mean")), origin_list(origin_value(o, cov, k, rows)))
    },
    dloglik = origin_unread("the terms inside loglik() are not read"),
    dbern = , dbin = , dnegbin = , dpois = , ddirch = , dzipois = args(setdiff(names(code), c("lower_", "upper_"))),
    # Densities with a stated location and scale (registered ones too): no argument may change
    if (is.null(ir_dist(d$dist)$scale)) origin_unread("%s() is not read", d$dist) else args(setdiff(names(code), c("lower_", "upper_"))))
  c(origin_list(held), ends)
}

# A variable that is integrated out: its mean and standard deviation (or another location and scale) and the shapes that
# cannot move. Location and scale are the expressions in the record of ir_dist() (registered ones too), and the other
# arguments are shapes; the scale of dmnorm is in its covariance matrix and is computed separately
origin_latent_parts <- function(o, d, k, rows, at = 1L) {
  code <- origin_code(o, k)
  arg <- \(n) origin_value(o, code[[n]], k, rows)
  over <- \(x) origin_each(o, "/", 1, x)
  half <- \(x) origin_each(o, "^", x, .5)
  r <- ir_dist(d$dist)
  part <- \(e) origin_value(o, do.call(substitute, list(e, as.list(code))), k, rows)
  out <- if (d$dist == "dmnorm") {
    cov <- code$cov
    # When the inverse matrix is given, the scale of an element is the diagonal to the power -1/2
    prec <- is.call(cov) && identical(cov[[1L]], as.name("inverse"))
    C <- origin_value(o, if (prec) cov[[2L]] else cov, k, rows)
    if (is.null(dim(C))) origin_unread("the covariance of `%s` is not a matrix", d$target)
    m <- origin_list(arg("mean"))
    n <- nrow(C)
    sd <- lapply(seq_len(n), \(j) half(C[[j, j]]))
    low <- which(lower.tri(diag(n)))
    shape <- lapply(low, \(j) origin_each(o, "/", C[[j]], origin_each(o, "*", sd[[(j - 1L) %% n + 1L]], sd[[(j - 1L) %/% n + 1L]])))
    list(m[[if (length(m) == 1L) 1L else at]], if (prec) over(sd[[at]]) else sd[[at]], shape = shape)
  } else if (is.null(r$location) || is.null(r$scale)) {
    origin_unread("%s() is not read for an integrated variable", d$dist)
  } else {
    list(part(r$location), part(r$scale), shape = lapply(setdiff(r$args, all.vars(call("c", r$location, r$scale))), arg), exp = r$log)
  }
  names(out)[1:2] <- c("mean", "sd")
  # Truncation bounds, in standardized units
  for (b in intersect(c("lower_", "upper_"), names(code))) {
    end <- arg(b)
    if (origin_is_data(end) && all(is.infinite(end))) next
    if (isTRUE(out$exp)) origin_unread("a truncated lognormal() is not read for an integrated variable")
    out$shape <- c(out$shape, list(origin_each(o, "/", origin_each(o, "-", end, out$mean), out$sd)))
  }
  out
}

# ---- The value of an expression ----

# The arguments of one declaration, each v[...] replaced by .ref(number of the reference, indices...); the index columns
# are those already computed by the IR
origin_code <- function(o, k) {
  if (length(o$code) >= k && !is.null(o$code[[k]])) return(o$code[[k]])
  d <- o$ir$decls[[k]]
  n <- 1L
  mark <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("["))) {
      n <<- n + 1L
      at <- n
      for (i in seq_along(e)[-(1:2)]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- mark(e[[i]])
      return(as.call(c(list(as.name(".ref"), at), as.list(e)[-(1:2)])))
    }
    for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- mark(e[[i]])
    e
  }
  args <- if (d$type == "stoch") {
    a <- as.list(d$rhs)[-1L]
    a[!startsWith(names(a) %||% character(), ".")]
  } else list(value = d$rhs)
  code <- lapply(args, mark)
  # Range columns are stored as "which kind of range", so that grouping need not compare row by row
  refs <- lapply(d$refs, \(r) {
    r$axes <- lapply(r$axes, \(a) if (is.list(a)) list(sets = unique(a), which = match(a, unique(a))) else a)
    r
  })
  attr(code, "refs") <- refs
  o$code[[k]] <- code
  code
}

origin_list <- function(x) if (is.list(x)) x else if (is.null(x)) list() else list(x)

origin_value <- function(o, e, k, rows) {
  if (is.numeric(e) || is.logical(e)) return(as.numeric(e))
  if (is.name(e)) {
    v <- as.character(e)
    d <- o$ir$decls[[k]]
    if (v %in% d$index_names) return(as.numeric(d$grid[rows, v]))
    size <- o$ir$vars[[v]]$dims
    if (is.null(size)) origin_unread("cannot read `%s`", v)
    if (prod(size) == 1L) return(origin_element(o, v, 1L))
    out <- lapply(seq_len(prod(size)), \(el) origin_element(o, v, el))
    if (length(size) == 2L) dim(out) <- size
    return(out)
  }
  if (!is.call(e) || !is.name(e[[1L]])) origin_unread("cannot read `%s`", deparse1(e))
  f <- as.character(e[[1L]])
  if (f == ".ref") return(origin_reference(o, e, k, rows))
  if (f == "(") return(origin_value(o, e[[2L]], k, rows))
  if (f == "ifelse") {
    test <- origin_value(o, e[[2L]], k, rows)
    if (!origin_is_data(test)) origin_unread("ifelse() depends on an unknown")
    if (length(unique(test)) > 1L) origin_split(test)
    return(origin_value(o, e[[if (test[1L] != 0) 3L else 4L]], k, rows))
  }
  x <- lapply(as.list(e)[-1L], \(a) origin_value(o, a, k, rows))
  if (f %in% c("+", "-") && length(x) == 1L) return(if (f == "+") x[[1L]] else origin_each(o, "*", -1, x[[1L]]))
  if (f == "pow") f <- "^"
  if (f %in% c("+", "-", "*", "/", "^")) return(origin_each(o, f, x[[1L]], x[[2L]]))
  if (f %in% c("sum", "mean", "prod")) {
    x <- unlist(lapply(x, origin_list), recursive = FALSE)
    out <- Reduce(\(a, b) origin_each(o, if (f == "prod") "*" else "+", a, b), x)
    return(if (f == "mean") origin_each(o, "/", out, length(x)) else out)
  }
  if (f == "inprod") {
    x <- lapply(x, origin_list)
    if (length(x[[1L]]) != length(x[[2L]])) origin_unread("the sizes in `inprod()` differ")
    return(Reduce(\(a, b) origin_each(o, "+", a, b), Map(\(a, b) origin_each(o, "*", a, b), x[[1L]], x[[2L]])))
  }
  if (f %in% c("c", "cbind")) return(unlist(lapply(x, origin_list), recursive = FALSE))
  fun <- origin_functions[[f]]
  if (!is.null(fun) && length(x) == 1L) {
    one <- \(v) if (origin_is_data(v)) origin_finite(fun$data(v)) else origin_plain(fun$poly(o, v))
    if (!is.list(x[[1L]])) return(one(x[[1L]]))
    out <- lapply(x[[1L]], one)
    dim(out) <- dim(x[[1L]])
    return(out)
  }
  # Other functions are used on data only
  if (all(vapply(x, origin_is_data, NA)) && (f %in% names(ir_builtin_funs) || f %in% origin_data_functions)) {
    env <- ir_fun_env()
    return(origin_finite(as.numeric(do.call(get(f, envir = env), x))))
  }
  origin_unread("cannot read %s() of an unknown", f)
}

origin_data_functions <- c("==", "!=", ">", "<", ">=", "<=", "&", "|", "!", "abs", "floor", "ceiling", "round", "trunc", "%%", "%/%",
  "lgamma", "gamma", "digamma", "sinh", "cosh", "tan", "asin", "acos", "log10", "log2", "as.numeric", "as.integer", "sign", "pmin", "pmax", "beta", "lbeta", "lfactorial")

origin_finite <- function(x) if (anyNA(x) || any(is.nan(x))) origin_unread("a value is missing or not a number") else x

# Combine two values one by one. A list and one value, or two lists of the same length
origin_each <- function(o, f, a, b) {
  if (!is.list(a) && !is.list(b)) return(origin_two(o, f, a, b))
  n <- max(length(a) * is.list(a), length(b) * is.list(b))
  A <- origin_list(a)
  B <- origin_list(b)
  if (!all(c(length(A), length(B)) %in% c(1L, n))) origin_unread("two vectors of different length are combined")
  out <- Map(\(x, y) origin_two(o, f, x, y), rep_len(A, n), rep_len(B, n))
  dim(out) <- dim(a) %||% dim(b)
  out
}

origin_two <- function(o, f, a, b) {
  if (origin_is_data(a) && origin_is_data(b)) return(origin_finite(get(f, envir = baseenv())(a, b)))
  if (f == "^") {
    if (origin_is_data(b)) {
      if (length(unique(b)) > 1L) origin_split(match(b, unique(b)))
      return(origin_plain(origin_power(o, a, b[1L])))
    }
    log_a <- if (origin_is_data(a)) origin_poly(o, log(a)) else origin_log(o, a)
    return(origin_plain(origin_exp(o, origin_product(o, b, log_a))))
  }
  if (f == "/") {
    if (origin_is_data(b)) return(origin_two(o, "*", a, origin_finite(1 / b)))
    b <- origin_power(o, b, -1)
    f <- "*"
  }
  a <- origin_poly(o, a)
  b <- origin_poly(o, b)
  origin_plain(if (f == "*") origin_product(o, a, b) else origin_sum(a, b, if (f == "-") -1 else 1))
}

# v[...]: each axis is a column (one value per row), a kind of range, or an index for which the class must be known first
origin_reference <- function(o, e, k, rows) {
  ref <- attr(origin_code(o, k), "refs")[[e[[2L]]]]
  v <- ref$var
  size <- o$ir$vars[[v]]$dims
  axes <- lapply(seq_along(ref$axes), \(a) {
    x <- ref$axes[[a]]
    if (is.list(x)) {
      w <- x$which[rows]
      if (any(w != w[1L])) origin_split(w)
      return(x$sets[[w[1L]]])
    }
    if (!is.null(x)) return(list(x[rows]))
    if (identical(e[[a + 2L]], quote(expr = ))) return(seq_len(size[a]))
    at <- origin_value(o, e[[a + 2L]], k, rows)
    if (!origin_is_data(at)) origin_unread("an index of `%s` is unknown", v)
    if (any(at < 1 | at > size[a])) origin_unread("an index of `%s` is outside its size", v)
    list(as.integer(at))
  })
  len <- lengths(axes)
  if (all(len == 1L)) return(origin_element(o, v, ir_linear_index(lapply(axes, \(x) if (is.list(x)) x[[1L]] else x), size)))
  g <- expand.grid(lapply(len, seq_len))
  out <- lapply(seq_len(nrow(g)), \(j) origin_element(o, v, ir_linear_index(lapply(seq_along(axes), \(a) axes[[a]][[g[j, a]]]), size)))
  if (sum(len > 1L) == 2L) dim(out) <- len[len > 1L]
  out
}

# The elements el of variable v (one per row, or all the same)
origin_element <- function(o, v, el) {
  ir <- o$ir
  o$reads <- o$reads + 1L
  if (o$reads > 50000L) origin_unread("the line is too large to check")
  el <- rep_len(as.integer(el), o$n)
  seen <- ir$observed[[v]][el]
  if (any(seen) && !all(seen)) origin_split(seen)
  if (all(seen)) return(as.numeric(ir$inputs[[v]][el]))
  if (v %in% o$corr) return(origin_corr(o, v, el))
  if (v %in% o$conditioned) return(origin_block_of(o, v, el))
  g <- if (is.null(ir$def[[v]])) rep(NA_integer_, o$n) else ir$def[[v]][el]
  k <- ir$row_decl[g]
  if (any(is.na(k) != is.na(k[1L])) || (!is.na(k[1L]) && any(k != k[1L]))) origin_split(ifelse(is.na(k), 0L, k))
  k <- k[1L]
  if (is.na(k)) return(origin_parameter(o, v, el))
  rows <- g - ir$gid0[k]
  d <- ir$decls[[k]]
  if (d$type == "stoch" && !v %in% o$integrated) return(origin_parameter(o, v, el))
  o$depth <- o$depth + 1L
  if (o$depth > 60L) origin_unread("`%s` is a long chain", v)
  on.exit(o$depth <- o$depth - 1L)
  # When one row defines several elements: which one it is
  at <- 1L
  wide <- length(ir$def[[v]]) > d$n_rows && any(vapply(d$refs[[1L]]$axes, is.list, NA))
  if (wide) {
    first <- match(g, ir$def[[v]])
    step <- diff(which(ir$def[[v]] == g[1L])[1:2])
    at <- (el - first) %/% (if (is.na(step)) 1L else step) + 1L
    if (any(at != at[1L])) origin_split(at)
    at <- at[1L]
  }
  if (d$type == "determ") {
    out <- origin_value(o, origin_code(o, k)$value, k, rows)
    if (is.list(out)) out <- out[[if (length(out) == 1L) 1L else at]]
    return(out)
  }
  o$reached[g] <- TRUE
  if (ir_dist_listed(d$dist)) return(origin_class(o, d, k, v, el, rows))
  # Reading the same element twice gives the same z
  z <- origin_one(o, origin_symbol(o, sprintf("z %s %d", v, origin_which(o, "z_at", v, el)), "z", z = TRUE))
  parts <- origin_latent_parts(o, d, k, rows, at)
  out <- origin_each(o, "+", parts$mean, origin_each(o, "*", parts$sd, z))
  if (isTRUE(parts$exp)) out <- origin_plain(origin_exp(o, out))
  text <- paste(v, origin_text(origin_poly(o, out)))
  if (is.null(o$known[[text]])) {
    # The parameters of the mean and the standard deviation must always be fixed, even if they cancel in every line (the u of
    # u[i] - u[j] has a free mean)
    o$known[[text]] <- TRUE
    for (p in parts[c("mean", "sd")]) if (!origin_is_data(p)) o$seen <- union(o$seen, names(origin_grad(o, p)))
    if (length(o$form[[v]]) < 200L) o$form[[v]] <- c(o$form[[v]], list(out))
  }
  out
}

# Which distinct element in this group it is. Split when some rows are equal and others differ
origin_which <- function(o, where, v, el) {
  known <- o[[where]][[v]]
  for (i in seq_along(known)) {
    same <- known[[i]] == el
    if (all(same)) return(i)
    # One is a fixed element and the other differs by row (theta[person] - mean(theta)): split by the one that differs, not
    # one element at a time
    if (any(same)) origin_split(if (length(unique(el)) == 1L) known[[i]] else if (length(unique(known[[i]])) == 1L) el else same)
  }
  o[[where]][[v]] <- c(known, list(el))
  length(known) + 1L
}

# Categorical latent variable: which class is being computed now. If not decided yet, go back and compute once for each
# class.
# Its probabilities are computed first, so that the classes read in them (the previous time point of a Markov chain) come
# earlier and the order is the same every time
origin_class <- function(o, d, k, v, el, rows) {
  r <- ir_dist(d$dist)
  # The number of classes depends only on the length of a vector argument (the probabilities, or the cutpoints plus
  # one); without classes it is the whole numbers in the range (0 and 1 of dbern)
  values <- as.numeric(if (is.null(r$classes)) seq(r$support[1L], r$support[2L]) else
    seq_len(r$classes(lapply(origin_code(o, k)[r$vec], \(e) origin_list(origin_value(o, e, k, rows))))))
  name <- paste(v, origin_which(o, "class_at", v, el))
  o$class_order <- union(o$class_order, name)
  now <- match(name, o$class_order)
  if (now <= length(o$classes)) return(o$classes[[now]])
  stop(structure(class = c("origin_class", "condition"), list(message = "class", call = NULL, values = values)))
}

origin_parameter <- function(o, v, el) {
  el <- origin_same(o, v, el)
  if (any(el != el[1L])) origin_split(el)
  name <- origin_name(o$ir, v, el[1L])
  if (name %in% names(o$set)) return(o$set[[name]])
  i <- origin_symbol(o, name, "par")
  o$place[[as.character(i)]] <- list(v = v, el = el[1L])
  origin_one(o, i)
}

origin_corr <- function(o, v, el) {
  n <- o$ir$vars[[v]]$dims[1L]
  diagonal <- (el - 1L) %% n == (el - 1L) %/% n
  if (any(diagonal) && !all(diagonal)) origin_split(diagonal)
  if (all(diagonal)) 1 else origin_parameter(o, v, el)
}
