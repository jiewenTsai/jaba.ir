# The graph interface shared by the three engines: fit(graph, method). A method is an object that carries the name of the
# engine and the arguments.
# Here we only check whether the graph and the method fit together; the real computation is done by the engine's
# fit_graph() method

#' @importFrom generics fit
#' @export
generics::fit

#' Fit a graph
#'
#' `fit(g, method)` computes one target in one way. The method is a call such as `jaba.rcpp::ecm()` or `jaba.rcpp::gibbs()`, and says
#' which engine does the work. The fit stops when the graph does not say how to treat a variable that has a value for every
#' person or item, and prints the lines you can run instead.
#'
#' @param object A graph from [jaba_graph()], after [integrate_out()] and the other actions.
#' @param method A method, for example `jaba.rcpp::ecm()`.
#' @param ... Not used.
#' @return The fit of the engine.
#' @export
fit.jaba_graph <- function(object, method, ...) {
  if (missing(method) || !inherits(method, "jaba_method")) {
    stop("fit(): give a method, for example fit(g, jaba.rcpp::ecm())", call. = FALSE)
  }
  if (...length() > 0L) stop(sprintf("fit(): the settings go inside the method: fit(g, %s(...))", method$name), call. = FALSE)
  name <- substitute(object)
  method <- method_for_graph(method, object)
  graph_check_fit(object, method, if (is.name(name) && !identical(name, quote(.))) as.character(name) else graph_code(object$actions))
  graph_fit_result(fit_graph(graph_default_crossed(object, method), object), object, method)
}

#' For packages that fit graphs
#'
#' An engine makes its methods with `graph_method()` and registers a `fit_graph()` method for the class
#' `jaba_method_<name>`. `graph_marked_model()` gives the model with the integration method of every variable written in.
#' @param name Name of the method, such as `"ecm"`.
#' @param objective `"map"`, `"ml"`, or `NULL` for a method that gives the posterior.
#' @param integral `NULL`, one integration method, or a named list of them.
#' @param args Named list of the other settings.
#' @param method A method from `graph_method()`.
#' @param g A graph.
#' @param default Named list: the integration method of each variable that `integral` does not mention.
#' @return `graph_method()`: an object of class `jaba_method`. `fit_graph()`: a fit. `graph_marked_model()`: a model.
#' @export
#' @keywords internal
# What a method can do when it does not say so itself. The rows ecm, gibbs and nuts serve calls that give only a name
# (graph_method("ecm", "ml")); the methods of the engines all carry their own capabilities
graph_default_capabilities <- function(name) {
  base <- list(
    mode = "point",
    supports_actions = c("integrate_out", "profile_out", "condition_out"),
    supports_crossed_mixed = FALSE,
    requires_gllvam = FALSE,
    max_d_theta = Inf,
    max_C = Inf,
    max_dim_h = Inf,
    supports_fix_integrated = FALSE,
    has_marginal_lik = FALSE
  )
  over <- switch(name,
    ecm = list(mode = "point", supports_actions = c("integrate_out", "profile_out", "condition_out"), has_marginal_lik = TRUE),
    gibbs = list(mode = "mcmc", supports_actions = c("integrate_out", "condition_out", "cut_from"), supports_crossed_mixed = TRUE, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    nuts = list(mode = "mcmc", supports_actions = c("integrate_out", "condition_out"), supports_crossed_mixed = TRUE, has_marginal_lik = FALSE),
    list()
  )
  utils::modifyList(base, over)
}

graph_method <- function(name, objective = NULL, integral = NULL, args = list(), capabilities = NULL) {
  # The line that the user wrote, copied as it is when we stop
  up <- sys.parent()
  call <- if (up > 0L && identical(deparse1(sys.call(up)[[1L]]), name)) match.call(sys.function(up), sys.call(up), envir = parent.frame(2L))
  caps <- graph_default_capabilities(name)
  if (!is.null(capabilities)) caps <- utils::modifyList(caps, capabilities)
  structure(list(name = name, objective = objective, integral = integral, args = args, capabilities = caps, call = call),
    class = c(paste0("jaba_method_", name), "jaba_method"))
}

#' @rdname graph_method
#' @export
fit_graph <- function(method, g) UseMethod("fit_graph")

#' @rdname graph_method
#' @details `method_for_graph()` is called first by `fit()`. A method with settings that follow from the graph, such as the number
#'   of latent variables, returns itself with these filled in; the default returns the method as it is.
#' @export
method_for_graph <- function(method, g) UseMethod("method_for_graph")

#' @export
method_for_graph.default <- function(method, g) method

#' @export
fit_graph.default <- function(method, g) stop(sprintf("fit(): no loaded package can run %s()", method$name), call. = FALSE)

#' @export
print.jaba_method <- function(x, ...) {
  show <- Filter(Negate(is.null), c(list(objective = x$objective, integral = x$integral), x$args))
  cat(sprintf("%s(%s)\n", x$name, paste(names(show), vapply(show, \(v) if (inherits(v, "jaba_integral")) format(v) else deparse1(v), ""), sep = " = ", collapse = ", ")))
  invisible(x)
}

# Do the graph and the method fit together? If not, stop and print the lines that can be run
graph_check_fit <- function(g, method, name = "g") {
  treated <- graph_treated(g)
  caps <- method_caps(method)
  maximises <- identical(caps$mode, "point")
  self <- sprintf("%s()", method$name)
  without <- \(do) graph_code(Filter(\(a) !a$do %in% do, g$actions))
  graph_check_predictions(g)
  graph_check_one_class(g)
  if (!isTRUE(caps$supports_fix_integrated)) {
    for (v in graph_with(g, "integrate_out")) if (isTRUE(g$nodes[[v]]$fixed)) {
      graph_stop(sprintf("`%s` has elements held by fix(), and %s cannot integrate out the others alone.", v, self),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) length(a$vars) > 0L, lapply(g$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, v))))))))
    }
  }
  graph_translated(g)
  bad <- setdiff(treated, caps$supports_actions)
  if ("profile_out" %in% bad) {
    v <- paste(names(treated)[treated == "profile_out"], collapse = ", ")
    names_ <- names(treated)[treated == "profile_out"]
    graph_stop(sprintf("%s cannot follow profile_out(%s): a fit cannot maximise %s and draw the rest.", self, v, paste0("`", names_, "`", collapse = " and ")),
      sprintf("fit(%s, %s)", without("profile_out"), self))
  }
  if ("condition_out" %in% bad) {
    v <- names(treated)[treated == "condition_out"][1L]
    graph_stop(sprintf("%s cannot use the conditional likelihood from condition_out(%s).", self, v), sprintf("fit(%s, %s)", name, c("gibbs()", "ecm()")))
  }
  if ("given" %in% bad) {
    graph_stop(sprintf("%s cannot follow given().", self), sprintf("fit(%s, variational())", name))
  }
  if ("cut_from" %in% bad) {
    a <- Filter(\(a) a$do == "cut_from", g$actions)[[1L]]
    graph_stop(sprintf("After cut_from(), only gibbs() can leave `%s` out of the step for `%s`.", a$from, a$vars), sprintf("fit(%s, gibbs())", name))
  }
  if (method$name == "nuts") graph_check_nuts(g, treated)
  if (maximises || identical(caps$mode, "bayes") || identical(caps$mode, "vi")) graph_check_maximised(g, method, name)
  # With cut_from() the method splits it into two graphs, and each is checked again
  if (isTRUE(caps$requires_gllvam) && !any(c("cut_from", "given") %in% treated)) {
    view <- graph_gllvam_view(g)
    graph_gllvam_validate(view, method)
  }
  graph_check_quantile(g)
  graph_note_missing(g)
  if (maximises) graph_note_maximised(g)
  invisible(TRUE)
}

# A class variable with one class has nothing to estimate
graph_check_one_class <- function(g) {
  for (x in g$nodes) if (identical(x$dist, "categorical") && !x$observed) {
    p <- x$args$p %||% x$args$logit
    if (isTRUE(graph_width(p, graph_dims(g), g$data, if (is.name(p)) -1L else as.integer(graph_dims(g)[[x$name]][1L])) == 1L)) {
      graph_stop(sprintf("`%s` has one class, so there is no class to find.", x$name),
        more = sprintf("Write the model with one class without `%s`: p[item] in place of p[item, %s[person]]. Its logLik() and BIC() compare with those of more classes.", x$name, x$name))
    }
  }
}

# An unobserved node that no data read is a prediction and cannot be fitted
graph_check_predictions <- function(g) {
  read <- unique(unlist(lapply(g$nodes, \(x) graph_kids(g, x))))
  for (x in g$nodes) if (x$op == "~" && !x$observed && !x$name %in% names(g$data) && !x$name %in% read) {
    # First see whether another statement has a typing error and reads a name that does not exist
    known <- c(unlist(lapply(g$nodes, `[[`, "vars")), names(g$data))
    for (z in g$nodes) {
      lost <- setdiff(all.vars(z$rhs), known)
      lost <- lost[utils::adist(lost, x$name)[, 1L] <= max(1L, nchar(x$name) %/% 3L)]
      if (length(lost) > 0L) {
        graph_stop(sprintf("`%s` reads `%s`, which is not in the model or the data.", z$name, lost[1L]), more = sprintf("Did you mean `%s`?", x$name))
      }
    }
    graph_stop(sprintf("`%s` is a prediction: it is not observed and no data read it.", x$name), more = "Take it out of the model. After the fit, use predict() or simulate().")
  }
}

# NUTS has to draw all continuous variables; discrete ones must first be summed out
graph_check_nuts <- function(g, treated) {
  discrete <- vapply(g$nodes, \(x) isTRUE(dist_is_discrete(x$dist)), NA)
  out <- names(treated)[treated == "integrate_out"]
  summed <- out[discrete[out]]
  sum_out <- \(v) graph_code(if (length(v) > 0L) list(list(do = "integrate_out", vars = v)))
  # |> latent() only says that it is a latent variable, and nuts() draws it directly. Stop only if integrate_out() was
  # written
  asked <- unlist(lapply(Filter(\(a) a$do == "integrate_out", g$actions), `[[`, "vars"))
  bad <- asked[!discrete[asked]]
  if (length(bad) > 0L) {
    graph_stop(sprintf("nuts() must also draw `%s`, but the graph has it integrated out.", bad[1L]), sprintf("fit(%s, nuts())", sum_out(summed)),
      sprintf("Or take it back: fit(undo(g, %s), nuts())", bad[1L]))
  }
  left <- Filter(\(v) discrete[[v]] && !v %in% out, graph_unknown(g))
  if (length(left) > 0L) {
    graph_stop(sprintf("nuts() cannot draw `%s`, because it is discrete.", left[1L]), sprintf("fit(%s, nuts())", sum_out(c(summed, left))))
  }
}

# Missing responses: only those rows are left out
graph_note_missing <- function(g) {
  size <- graph_size(g)
  for (x in g$nodes) if (x$observed && !x$name %in% graph_unknown(g)) {
    n <- prod(size[[x$name]]$dim)
    lost <- n - size[[x$name]]$observed
    if (lost > 0) message(sprintf("%d missing value%s of `%s` left out; %d stay.", lost, if (lost == 1) "" else "s", x$name, n - lost))
  }
}

# Say so when a maximised variable has an index column: with one value per person, the coefficients, the standard errors
# and AIC cannot be used. The graph cannot tell, so this is always printed
graph_note_maximised <- function(g, what = NULL) {
  cols <- graph_columns(g)
  gone <- graph_with(g, c("integrate_out", "condition_out"))
  v <- Filter(\(v) length(cols[[v]]) > 0L, setdiff(graph_unknown(g), gone))
  # When the variable of each person is already integrated out, only variables that use the same index can have one value
  # per person. Item parameters are no problem and need not be mentioned
  units <- unlist(cols[gone])
  if (length(units) > 0L) v <- Filter(\(v) any(cols[[v]] %in% units), v)
  if (length(v) == 0L) return(invisible())
  each <- paste(sprintf("`%s` (index %s)", v, vapply(cols[v], paste, "", collapse = ", ")), collapse = ", ")
  message(sprintf("Maximised: %s. If a variable here has one value per person, the coefficients are biased, and AIC and standard errors are not valid.", each))
}

# How to write the same method with another objective
objective_code <- function(method, objective) {
  if (isTRUE(method_caps(method)$prior_argument)) return(sprintf("%s(parameters = \"point\"%s)", method$name, if (objective == "ml") ", prior = FALSE" else ""))
  sprintf("%s(objective = \"%s\")", method$name, objective)
}

# Methods that maximise: every variable that needs a decision must have been treated, and there must really be a maximum
graph_check_maximised <- function(g, method, name) {
  treated <- graph_treated(g)
  removed <- names(treated)[treated %in% c("integrate_out", "condition_out")]
  profiled <- names(treated)[treated == "profile_out"]
  self <- sprintf("%s(%s)", method$name, if (identical(method$objective, "ml")) "objective = \"ml\"" else "")
  if (isTRUE(method_caps(method)$prior_argument)) self <- objective_code(method, method$objective)
  # Write from the graph before anything is maximised, and add the ones to be integrated out
  first <- Filter(\(a) a$do != "profile_out", g$actions)
  with_int <- \(v) graph_code(c(first, list(list(do = "integrate_out", vars = v))))
  # A variable whose standard deviation is also maximised has no maximum. A method that gives the parameters a distribution has no such problem
  if (!identical(method_caps(method)$mode, "point")) profiled <- character()
  scales <- lapply(stats::setNames(nm = profiled), \(v) setdiff(graph_scale_of(g, v), removed))
  for (v in profiled) if (length(scales[[v]]) > 0L) {
    graph_stop(sprintf("`%s` cannot be maximised together with its SD `%s`: there is no maximum.", v, scales[[v]][1L]),
      sprintf("fit(%s, %s)", with_int(v), self), "Or give the SD a number in the model.")
  }
  open <- graph_undeclared(g, names(treated), removed)
  if (isTRUE(method_caps(method)$keeps_distributions)) {
    # This method keeps a distribution for every parameter whose prior has unknowns; it only needs to know which variable
    # has one value per person
    size <- vapply(graph_size(g), \(s) as.integer(s$dim[1L]), 1L)
    open <- open[if (any(size[names(treated)] >= max(size[open$node], 0L))) integer() else size[open$node] == max(size[open$node], 0L), , drop = FALSE]
  }
  if (nrow(open) > 0L) {
    # An observed variable misses some values and is read by another node
    gaps <- Filter(\(v) isTRUE(g$nodes[[v]]$observed), open$node)
    if (length(gaps) > 0L) {
      graph_stop(sprintf("`%s` has missing values and another variable reads it, so the missing values are unknowns.", gaps[1L]),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions))),
        sprintf("Or leave out the rows without `%s`.", gaps[1L]))
    }
    if (nrow(open) == 1L && length(removed) == 0L) graph_ask_latent(g, open, sprintf("fit(%s, %s)", with_int(open$node), self))
    what <- paste(sprintf("`%s`%s", open$node, ifelse(nzchar(open$index), sprintf(" (index %s)", open$index), "")), collapse = " and ")
    caps_m <- method_caps(method)
    can_max <- "profile_out" %in% caps_m$supports_actions && !any(vapply(open$node, \(v) length(setdiff(graph_scale_of(g, v), removed)) > 0L, NA)) &&
      !any(vapply(open$node, \(v) dist_is_discrete(g$nodes[[v]]$dist), NA))
    ml_stops <- identical(method$objective, "ml") && length(graph_ml_loses(g, removed, union(profiled, open$node))) > 0L
    max_self <- if (ml_stops) objective_code(method, "map") else self
    nothing <- length(removed) == 0L
    choose <- if (nothing && nrow(open) > 1L) open$node else list(open$node)
    graph_stop(sprintf("The graph does not say how to treat %s.%s", what,
      if (nothing && nrow(open) > 1L) "\n  Integrate out the variable that has one value per person. Run one of these:" else ""),
      c(vapply(choose, \(v) sprintf("fit(%s, %s)", with_int(v), self), ""),
        # For variables with different units (persons in schools), ecm() cannot always integrate them out together
        if (!nothing && !all(open$node %in% graph_same_unit(g, removed))) sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions))),
        if (can_max) sprintf("fit(%s, %s)", graph_code(c(g$actions, list(list(do = "profile_out", vars = open$node)))), max_self)),
      c(if (nothing && can_max) "The last line is for a model in which no variable has one value per person: they are ordinary parameters then.",
        if (nothing && length(unique(open$index)) > 1L) "If all of them are fixed group effects, write them as X %*% beta in the model."))
  }
  if (identical(method$objective, "ml")) {
    lost <- graph_ml_loses(g, removed, setdiff(graph_unknown(g), removed))
    if (length(lost) > 0L) {
      nothing <- length(removed) == 0L
      graph_stop(sprintf("With objective = \"ml\", `%s` loses its distribution, and some of its values may have no finite maximum.", lost[1L]),
        c(vapply(if (nothing) lost else lost[1L], \(v) sprintf("fit(%s, %s)", with_int(v), self), ""), sprintf("fit(%s, %s)", name, objective_code(method, "map"))))
    }
    graph_check_left_out(g, method, name, removed)
    graph_check_origin(g, method, name)
  }
}

# The only variable without a decision has an unknown sd: a random effect, or items with a hyperprior. One word in the model says which
graph_ask_latent <- function(g, open, run) {
  v <- open$node
  x <- g$nodes[[v]]
  sds <- graph_scale_of(g, v)
  # latent() does not go with fix(), tie(), ordered() or a bound, and ecm() integrates normal variables only
  plain <- identical(x$rhs[[1L]], as.name(x$dist)) && is.null(x$lower) && is.null(x$upper) && (x$dist == "normal" || !is.null(x$args$cov))
  if (length(sds) == 0L || !nzchar(open$index) || !plain) return(invisible())
  line <- deparse1(as.list(g$model$expr)[-1L][[match(v, names(g$nodes))]])
  graph_stop(sprintf("`%s` has one value for each `%s`, and its %s `%s` is estimated too. Say in the model that it is a random effect:", v,
    gsub(", ", "` and `", open$index, fixed = TRUE), if (x$dist == "normal") "sd" else "covariance matrix", deparse1(x$args[[if (x$dist == "normal") "sigma" else "cov"]])),
    more = c(sprintf("  %s |> latent()", line), sprintf("With this mark no engine needs integrate_out(%s).", v), paste("Or for this fit only:", run)))
}

# mixture() has another name in the IR; use the line that the user wrote
graph_line_name <- function(g, node) {
  if (node %in% names(g$nodes)) return(node)
  setdiff(names(g$nodes)[vapply(g$nodes, \(x) isTRUE(x$observed), NA)], names(graph_ir(g)$def))[1L]
}

# With "ml" the origin and the scale must be fixed, see R/graph_origin.R. A line that cannot be read only gives a
# warning, and the fit runs
graph_check_origin <- function(g, method, name) {
  x <- graph_origin(g)
  say <- \(v) paste0("`", v, "`", collapse = " and ")
  if (x$status == "not read") {
    of <- if (length(x$latent) > 0L) sprintf("the origin and scale of %s", say(x$latent)) else "its parameters"
    warning(sprintf("Origin not checked: the line for `%s` cannot be read, so %s may not be fixed.", graph_line_name(g, x$line$node), of), call. = FALSE)
    return(invisible())
  }
  for (b in names(x$note)) message(sprintf("`%s` is not fixed, only `%s` is. Read `%s`, not `%s`.", x$note[[b]], b, b, x$note[[b]]))
  if (x$status == "fixed") return(invisible())
  what <- unique(c(x$latent, x$moves$node))
  if (x$kind == "centring") {
    graph_stop(sprintf("With objective = \"ml\", `%s` is not fixed: its values can change together and every line stays the same.", what),
      more = if (prod(graph_size(g)[[what]]$dim) == max(graph_size(g)[[what]]$dim)) {
        sprintf("In the model, write the centring on its own line, for example %s <- %s0 - mean(%s0), then use %s.", what, what, what, what)
      } else sprintf("In the model, give `%s` a fixed value in each row that moves, with fix(), or use objective = \"map\".", what))
  }
  graph_stop(c(switch(x$kind,
    level = sprintf("With objective = \"ml\", the level of %s is not fixed.", say(what)),
    scale = sprintf("With objective = \"ml\", the scale of %s is not fixed.", say(what)),
    trade = sprintf("With objective = \"ml\", %s %s not fixed: %s and every line stays the same.", say(what), if (length(what) > 1L) "are" else "is",
      if (length(what) > 1L) "they can change together" else "its values can change together")),
    "Change the model, for example:", paste0("  ", x$fix), "Or keep the priors."),
    sprintf("fit(%s, %s)", name, objective_code(method, "map")))
}

# The maximised variables that cannot be maximised with "ml" (only the index columns are looked at):
#   nothing has been treated, and two or more variables with different index columns are maximised; or the variable
#   contains the columns shared by all integrated variables;
#   or there are no shared columns, and it contains all columns of one of the integrated variables and other columns too
graph_ml_loses <- function(g, removed, maximised) {
  cols <- graph_columns(g)
  maximised <- Filter(\(v) length(cols[[v]]) > 0L && !dist_is_discrete(g$nodes[[v]]$dist), maximised)
  if (length(removed) == 0L) {
    sets <- unique(lapply(cols[maximised], sort))
    return(if (length(sets) > 1L) maximised else character())
  }
  held <- Filter(length, cols[removed])
  if (length(held) == 0L) return(character())
  unit <- Reduce(intersect, held)
  Filter(\(v) if (length(unit) > 0L) all(unit %in% cols[[v]]) else any(vapply(held, \(h) all(h %in% cols[[v]]) && !all(cols[[v]] %in% h), NA)), maximised)
}

# "ml" removes the priors of the maximised variables; parameters that appear only in those priors are then no longer in
# the objective
graph_check_left_out <- function(g, method, name, removed) {
  unknown <- setdiff(graph_unknown(g), removed)
  size <- graph_size(g)
  in_target <- unique(unlist(lapply(Filter(\(x) x$op == "~" && (size[[x$name]]$observed > 0L || x$name %in% removed), g$nodes), \(x) graph_roots(g, x$rhs))))
  gone <- setdiff(unknown, in_target)
  if (length(gone) == 0L) return(invisible())
  readers <- Filter(\(x) x$op == "~" && gone[1L] %in% graph_roots(g, x$rhs), g$nodes)
  if (length(readers) == 0L) return(invisible())
  b <- readers[[1L]]$name
  first <- Filter(\(a) a$do != "profile_out", g$actions)
  graph_stop(sprintf("With objective = \"ml\", `%s` is no longer in the target, because `%s` was maximised and lost its distribution.", gone[1L], b),
    c(sprintf("fit(%s, %s)", graph_code(c(first, list(list(do = "integrate_out", vars = b)))), objective_code(method, "ml")),
      sprintf("fit(%s, %s)", name, objective_code(method, "map"))))
}

# The unknowns read by the scale arguments in the prior of v; sb * z[item], written outside, counts too, when sb is positive: the c of
# c * (x - a[item]) is a slope
graph_scale_of <- function(g, v) {
  x <- g$nodes[[v]]
  inside <- unlist(lapply(x$args[names(x$args) %in% c("sigma", "sd", "cov", "prec", "s", "scale")], \(e) graph_roots(g, e)))
  outside <- attr(graph_outer_scale(g, graph_columns(g), character()), "by")[[v]]
  unique(c(inside, Filter(\(u) dist_is_positive(g$nodes[[u]]$dist), outside)))
}

#' @rdname graph_method
#' @export
graph_integrals <- function(g, integral) graph_integral(integral, graph_with(g, "integrate_out"))

#' @rdname graph_method
#' @export
graph_marked_model <- function(g, integral = NULL, default = list()) {
  out <- graph_with(g, "integrate_out")
  # Variables with an old marker keep their own method; for |> latent() the engine chooses by the distribution
  # (continuous quadrature / discrete enumerate)
  marked <- names(g$nodes)[vapply(g$nodes, \(x) !is.null(x$mark) && !identical(x$mark, "latent"), NA)]
  how <- graph_integral(integral, out)
  spec <- lapply(stats::setNames(nm = out), \(v) {
    if (!is.null(how[[v]])) return(graph_mark(how[[v]]))
    if (v %in% marked) return(NULL)
    default[[v]] %||% if (dist_is_discrete(g$nodes[[v]]$dist)) "enumerate" else "quadrature"
  })
  spec <- Filter(Negate(is.null), spec)
  model <- if (length(spec) == 0L) g$model else do.call(dsl_set_inference, c(list(g$model), spec))
  # The engine integrates out only the variables written in the graph; it must not decide on others by itself
  attr(model, "integrated") <- out
  model
}

# Crossed random effects (persons and items both integrated out): laplace() for all is forced only for methods that do
# not support mixed crossed effects
graph_default_crossed <- function(g, method) {
  caps <- method_caps(method)
  if (isTRUE(caps$supports_crossed_mixed) || identical(caps$mode, "mcmc")) return(method)
  v <- graph_crossed(g)
  if (length(v) == 0L) return(method)
  how <- graph_integrals(g, method$integral)
  other <- names(Filter(\(x) x$name != "laplace", how))
  each <- paste(sprintf("%s = laplace()", v), collapse = ", ")
  if (length(intersect(other, v)) > 0L) {
    graph_stop(sprintf("%s are crossed, so nodes for each unit do not work: only laplace() can integrate them out together.", paste0("`", v, "`", collapse = " and ")),
      c(sprintf("fit(%s, %s(%sintegral = list(%s)))", graph_code(g$actions), method$name, if (identical(method$objective, "ml")) "objective = \"ml\", " else "", each),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions)))))
  }
  open <- setdiff(v, names(how))
  if (length(open) > 0L) {
    message(sprintf("%s are integrated with laplace(), because they are crossed: integral = list(%s).", paste0("`", v, "`", collapse = " and "), each))
    method$integral <- c(how, stats::setNames(rep(list(laplace()), length(open)), open))
  }
  method
}

# The integrated continuous variables that are crossed with each other: check first with the index columns of the
# declaration level, to avoid triggering the expansion of the row-level IR
graph_crossed <- function(g) {
  vars <- Filter(\(v) !dist_is_discrete(g$nodes[[v]]$dist) && (is.null(g$nodes[[v]]$mark) || identical(g$nodes[[v]]$mark, "latent")), graph_with(g, "integrate_out"))
  if (length(vars) < 2L) return(character())
  cols <- graph_columns(g)
  # Fast declaration-level check when every variable maps to a single aligned observation-length index column in g$data
  n_obs_ref <- unique(vapply(Filter(\(x) isTRUE(x$observed), g$nodes), \(x) prod(graph_size(g)[[x$name]]$dim), numeric(1)))
  if (length(n_obs_ref) == 1L &&
      all(vapply(vars, \(v) length(cols[[v]]) == 1L && cols[[v]] %in% names(g$data) && length(g$data[[cols[[v]]]]) == n_obs_ref, logical(1)))) {
    many <- \(a, b) {
      ok <- !is.na(a) & !is.na(b)
      a <- a[ok]; b <- b[ok]
      if (length(a) < 2L) return(FALSE)
      key <- paste0(a, "\r", b)
      keep <- !duplicated(key)
      anyDuplicated(a[keep]) > 0L && anyDuplicated(b[keep]) > 0L
    }
    hit <- vapply(vars, \(v) any(vapply(setdiff(vars, v), \(w) many(g$data[[cols[[v]]]], g$data[[cols[[w]]]]), NA)), NA)
    return(if (any(hit)) vars else character())
  }
  ir <- graph_ir(g)
  row <- which(ir$row_obs & ir$row_stoch)
  unit <- lapply(stats::setNames(nm = vars), \(v) ir_unit_labels(ir, v)$unit_gid[row])
  many <- \(a, b) {
    p <- unique(cbind(a, b)[!is.na(a) & !is.na(b), , drop = FALSE])
    anyDuplicated(p[, 1L]) > 0L && anyDuplicated(p[, 2L]) > 0L
  }
  hit <- vapply(vars, \(v) any(vapply(setdiff(vars, v), \(w) many(unit[[v]], unit[[w]]), NA)), NA)
  # If one pair is crossed, all of them are connected
  if (any(hit)) vars else character()
}

# Write the integration method as a marker of the model
graph_mark <- function(x) {
  Filter(Negate(is.null), list(x$name, n_points = if (x$name == "quadrature") x$n_points))
}

# integral = : one method goes to the only continuous variable, a list goes by name
graph_integral <- function(integral, vars) {
  if (is.null(integral)) return(list())
  if (inherits(integral, "jaba_integral")) {
    if (length(vars) != 1L) {
      stop(sprintf("fit(): %d variables are integrated out; name each one: integral = list(%s = ...)", length(vars), if (length(vars) > 0L) vars[1L] else "theta"), call. = FALSE)
    }
    return(stats::setNames(list(integral), vars))
  }
  ok <- is.list(integral) && !is.null(names(integral)) && all(vapply(integral, inherits, NA, "jaba_integral"))
  if (!ok) stop("fit(): `integral` is a method such as quadrature(21), or a list with names: list(theta = quadrature(21))", call. = FALSE)
  bad <- setdiff(names(integral), vars)
  if (length(bad) > 0L) stop(sprintf("fit(): `integral` names `%s`, which is not integrated out", bad[1L]), call. = FALSE)
  integral
}

#' How to integrate a variable
#'
#' Used inside a method: `ecm(integral = quadrature(41))`, or `ecm(integral = list(theta = quadrature(41), u = laplace()))`.
#'
#' `quadrature()` places the nodes around the posterior of each person. `grid()` uses the same nodes for all persons: more
#' nodes are needed, but it also works for a posterior with two peaks or a likelihood with a kink. `laplace()` uses the mode
#' and the curvature there.
#' @param n_points Number of nodes of each person, or of all persons for `grid()`.
#' @return An object of class `jaba_integral`.
#' @name integrals
NULL

#' @rdname integrals
#' @export
quadrature <- function(n_points = NULL) graph_integral_of("quadrature", n_points = graph_count(n_points))

#' @rdname integrals
#' @export
grid <- function(n_points = NULL) graph_integral_of("grid", n_points = graph_count(n_points))

#' @rdname integrals
#' @export
laplace <- function() graph_integral_of("laplace")

graph_count <- function(n) {
  if (is.null(n)) return()
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != round(n)) stop("the number of nodes must be one whole number", call. = FALSE)
  as.integer(n)
}

graph_integral_of <- function(kind, ...) structure(c(list(name = kind), Filter(Negate(is.null), list(...))), class = "jaba_integral")

#' @export
format.jaba_integral <- function(x, ...) {
  a <- unclass(x)[-1L]
  sprintf("%s(%s)", x$name, paste(ifelse(names(a) == "n_points", "", paste(names(a), "= ")), vapply(a, \(v) deparse1(if (is.integer(v)) as.numeric(v) else v), ""), sep = "", collapse = ", "))
}
#' @export
print.jaba_integral <- function(x, ...) cat(format(x), "\n", sep = "")

# Former argument names of the methods of the jaba packages, and what they are called now
renamed_arguments <- c(
  points = "n_points", n_nodes = "n_points", outer_gh = "outer_n_points", S = "draws", n_iter = "draws", n_draws = "draws",
  M = "outer_draws", n_burn = "warmup", steps = "max_iter", maxiter = "max_iter",
  batch = "batch_size", start = "init", inits = "init", threads = "num_threads"
)

#' @rdname graph_method
#' @export
graph_method_dots <- function(name, ...) {
  extra <- names(list(...)) %||% rep("", ...length())
  caps <- graph_default_capabilities(name)
  if ("objective" %in% extra) graph_stop(sprintf("%s() has no `objective`: it %s the posterior.", name, if (identical(caps$mode, "bayes") || identical(caps$mode, "vi")) "approximates" else "draws from"), sprintf("fit(m, %s())", name))
  old <- intersect(extra, names(renamed_arguments))[1L]
  if (!is.na(old)) stop(sprintf("%s(): `%s` is now `%s`.", name, old, renamed_arguments[[old]]), call. = FALSE)
  if (...length() > 0L) stop(sprintf("%s(): unknown argument%s", name, if (any(nzchar(extra))) paste0(" `", extra[nzchar(extra)][1L], "`") else ""), call. = FALSE)
}
