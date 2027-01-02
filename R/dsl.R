# The language inside R (DSL v2; since 2026-12 jaba_model() is the main entry):
# vectorized statements in the style of PyMC and Stan (DSL) -> statements in the standard form of the IR -> IR at the
# level of the graph (ir_compile / ir_layer)
#
#   model_2pl <- jaba_model({
#     a ~ lognormal(0, 1, dim = "item")
#     b ~ normal(0, 2, dim = "item")
#     theta ~ normal(0, 1, dim = "person") |> latent()
#     eta <- a[item] * (theta[person] - b[item])
#     y ~ bernoulli(logit = eta) |> manifest()
#   })
#
# Principles (as in PyMC, there is one right way to write a thing, and what is wrong stops):
# 1. One form and pipes that combine (dsl_peel_pipes):
#    fix() / tie() / ordered() / censor() / quadrature() / grid() / laplace() / enumerate() / vi() / latent()
#    combine in any legal order; a repeated modifier or two that exclude each other stop at once.
#    strict = TRUE (the default) refuses the old alias integrate(), other names of the link functions (always plogis,
#    pnorm, qlogis, qnorm), and mixture() / loglik() without a left side; options(jaba.graph.strict = FALSE) or
#    strict = FALSE accepts old scripts.
# 2. Primitives for psychometrics:
#    - |> ordered(axis = ): strictly increasing cutpoints (required in strict mode for free cutpoints of
#      ordered_logistic / ordered_probit)
#    - |> tie(map): equality of parameters (combines with |> fix() and |> ordered(); reduced to single free
#      parameters and a deterministic map, so a prior is never counted twice)
#    - |> fix(v): by default the fixed elements are not data for the parameters of the prior (no row of the prior);
#      fix(v, as_data = TRUE) makes them data (see dsl_fix.R)
#    - multi_normal(mu, sd = s, corr = R): takes lkj_corr() and a vector of standard deviations and builds the
#      covariance matrix
# 3. Nothing implicit (strict = TRUE):
#    - an observed statement must say |> manifest()
#    - closed lexical scope (reads only data and coords, never .GlobalEnv or parent.frame())
#    - named dimensions and coords (dim = c(person = N, item = J) or dim = c("person", "item")); 2D and 3D
#      broadcasting aligns axes by name and stops when names conflict
# 4. 3D arrays, several enumerate() variables, and first-order discrete Markov chains
#    markov(init, trans, dim = ...) |> enumerate() (LTA / HMM)
# 5. Model and inference are separate: |> latent() with dsl_set_inference(model, ...) or
#    dsl_translate(..., inference = list(...))

#' Write a model in the embedded R DSL syntax
#'
#' The statements are vectorized, in the style of PyMC and Stan: no `for` loops.
#' A statement with `dim = n` (or named `dim = c(person = n)` / `dim = "person"`
#' with `coords`) runs over `1:n`, and names of length `n` in its expressions are
#' indexed by `i` (`b[item]` becomes `b[item[i]]`). The order of the statements
#' does not matter.
#'
#' * `x ~ dist(..., dim = n)`: a stochastic parameter.
#' * `y ~ dist(...) |> manifest()`: an observed random variable (in strict
#'   mode `|> manifest()` is required for variables in `data`).
#' * `x ~ dist(...) |> quadrature(n_points =)`, `|> grid()`, `|> laplace()`,
#'   `|> enumerate()`, `|> vi()`, or `|> latent()`: a latent variable, either
#'   with an explicit marginalization strategy or deferred via `latent()` and
#'   assigned through [dsl_set_inference()] or `dsl_translate(..., inference = )`.
#' * `x ~ dist(..., lower =, upper =)`: bounds, for the distributions that can be
#'   truncated. For `dim = n` a bound is one number or `n` numbers. For a matrix
#'   parameter it is one number, a matrix with one value for every element, or a
#'   vector as long as one axis.
#' * `x ~ dist(...) |> fix(values)`: fix selected elements (`NA` for free). The
#'   values must lie in the range of the prior. The fixed elements are not data
#'   for the parameters of the prior; `fix(values, as_data = TRUE)` counts them
#'   (see the section on fixed values).
#' * `x ~ dist(...) |> tie(map)`: constrain elements sharing the same non-`NA`
#'   label to a single free parameter (composable with `fix()` and `ordered()`).
#' * `x ~ dist(...) |> ordered(axis = )`: enforce strictly ascending order along
#'   an axis (required for free `cutpoints` in `ordered_logistic()` and
#'   `ordered_probit()` in strict mode). `cutpoints` may be an expression that
#'   increases, like `k[item, ] - theta[person]` or `k[item, ] * s` with `s > 0`.
#' * `y ~ dist(...) |> manifest() |> censor(lower =, upper =)`: censored data.
#' * `x <- expression`: deterministic quantity.
#'
#' @section Fixed values and the prior:
#' In `u ~ normal(0, tau, dim = 12) |> fix(v)` with 8 values in `v` and 4 `NA`,
#' `tau` is estimated from the 4 free elements. The 8 fixed elements are
#' constants: what reads them keeps reading them, and their log density under the
#' prior is not in the model. With `fix(v, as_data = TRUE)` the 8 values are
#' observations of the same prior, and `tau` is estimated from all 12.
#' The help page has the rules for each kind of prior.
#'
#' @section What an expression may contain:
#' An expression is evaluated row by row, so the functions in it must work on
#' one value at a time.
#'
#' * Arithmetic, comparisons, `ifelse()` and the elementwise functions of R
#'   (`exp()`, `log()`, `sqrt()`, `plogis()`, `pnorm()`, `lgamma()`, ...). The
#'   extra arguments of `pnorm()`, `qnorm()`, `plogis()`, `qlogis()` (mean or
#'   location, sd or scale, `lower.tail`) and the base of `log()` are computed as
#'   in R. `log.p = TRUE` stops: write `log(pnorm(...))`.
#' * `sum()`, `prod()`, `mean()`, `min()`, `max()`, `inprod()` and
#'   `%*%` inside a row.
#'   `max(a, b)` and `min(a, b)` with two arguments compare the two values of the
#'   row; `max(x)` with one argument is the largest element of `x`.
#'   An index with one value per row stays one value per row in them:
#'   `sum(X[row, ] * b)` is a sum for every row, and `sum(a[p])` stops. For the sum
#'   over all rows, name the vector first: `v <- a[p]`, then `sum(v)`.
#' * Your own function, when it works on one value at a time. Register it before
#'   you fit, so that every engine finds it:
#'   `options(jaba.graph.custom_funs = list(softplus = function(x) log1p(exp(x))))`.
#'   It is tried on a few numbers first; a function that mixes rows stops.
#' * `round()`, `signif()`, `floor()`, `ceiling()`, `trunc()`, `as.integer()`,
#'   `%%` and `%/%` of data or of a discrete variable. Of a continuous unknown
#'   they stop: the result jumps, and its derivative is 0 between the jumps.
#' * A function that needs the whole vector (`cumsum()`, `rev()`, `rank()`,
#'   `scale()`, `length()`, ...) may be used on data only. It is then computed
#'   once from the complete data. On a parameter it stops, and so does
#'   `softmax()`: use `categorical(logit = )`.
#'
#' A row with one value needs parameters with one value: `y ~ normal(b[1:3], 1)`
#' stops. Ranges belong in `sum(b[1:3])` or in the vector argument of a
#' distribution such as `categorical()`.
#'
#' When the number of rows equals the number of categories, a vector of that
#' length in a vector argument can mean one value per row or one value per
#' category. The model then stops and asks you to index it, for example `u[person]`.
#'
#' @param expr A `{ ... }` block of statements.
#' @return An object of class `jaba_dsl`.
#' @export
jaba_model <- function(expr) {
  structure(list(expr = substitute(expr), env = parent.frame(), inference = list()), class = "jaba_dsl")
}

# Print the model: the number of statements, the source code, the integration methods changed by dsl_set_inference()
#' @export
print.jaba_dsl <- function(x, ...) {
  body <- x$expr
  stmts <- if (is.call(body) && identical(body[[1L]], as.name("{"))) as.list(body)[-1L] else list(body)
  n_stoch <- sum(vapply(stmts, \(st) is.call(st) && identical(st[[1L]], as.name("~")), logical(1)))
  cat(sprintf("jaba model: %d statements (%d with `~`, %d deterministic)\n", length(stmts), n_stoch,
    length(stmts) - n_stoch))
  # The modifiers are printed as pipes, as they are written; deparse() alone gives manifest(bernoulli(...))
  for (st in stmts) {
    p <- dsl_split_pipes(st)
    text <- deparse(p$base, width.cutoff = 100L)
    text[length(text)] <- paste(c(text[length(text)], p$pipes), collapse = " |> ")
    cat(paste0("  ", text), sep = "\n")
  }
  held <- unlist(lapply(stmts, dsl_fix_mark))
  if (length(held) > 0L) cat("held by fix():", paste(held, collapse = "; "), "\n")
  if (length(x$inference) > 0L) {
    cat("inference set with dsl_set_inference():", paste(names(x$inference), collapse = ", "), "\n")
  }
  cat("Not checked against data yet: the engine does that when it is given `data`.\n")
  invisible(x)
}

#' Define a jaba model blueprint (deprecated)
#'
#' Deprecated alias of [jaba_model()]. Use [jaba_model()] in new code.
#'
#' @param expr A `{ ... }` model block.
#' @return A `jaba_dsl` object.
#' @export
jaba <- function(expr) {
  .Deprecated("jaba_model")
  structure(list(expr = substitute(expr), env = parent.frame(), inference = list()), class = "jaba_dsl")
}

# The mean: mu =, or log = (the log of the mean)
dsl_mean <- function(a) if (is.null(a$log)) a$mu else call("exp", a$log)

# Probability parameter: exactly one of p =, logit =, probit = (written as ilogit() / phi(); the IR computes on the
# logit / probit scale)
dsl_prob <- function(a) {
  if (!is.null(a$logit)) return(call("ilogit", a$logit))
  if (!is.null(a$probit)) return(call("phi", a$probit))
  a$p
}

# Ordinal distributions with scale: eta and the cutpoints are both divided by scale
dsl_ord <- function(dist, a) {
  if (is.null(a$scale)) return(call(dist, eta = a$eta, cut = a$cutpoints))
  call(dist, eta = call("/", a$eta, a$scale), cut = call("/", a$cutpoints, a$scale))
}

dsl_has_range <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name(":"))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_range(x), logical(1)))
}

dsl_is_range <- function(e) is.call(e) && identical(e[[1]], as.name(":"))

# Does the expression have a slice that gives a vector (an empty axis or a range)? Those inside a reducer do not count
dsl_has_slice <- function(e) {
  if (!is.call(e) || dsl_is_reducer(e)) return(FALSE)
  if (identical(e[[1]], as.name("["))) {
    return(any(vapply(as.list(e)[-(1:2)], \(x) dsl_is_empty(x) || dsl_is_range(x), logical(1))))
  }
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_slice(x), logical(1)))
}

dsl_has_empty <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name("[")) && any(vapply(as.list(e)[-(1:2)], dsl_is_empty, logical(1)))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_empty(x), logical(1)))
}

# Reducers within a row: their arguments may hold a whole row x[rows, ] (translated to x[rows[i], 1:K])
dsl_reducers <- c("inprod", "sum", "prod", "max", "min", "mean", "nn_monotone", "nn_mlp")

dsl_is_reducer <- function(e) {
  if (!is.call(e) || !is.name(e[[1]])) return(FALSE)
  fn <- as.character(e[[1]])
  fn %in% dsl_reducers && !(fn %in% c("min", "max") && length(e) > 2L)
}

# Canonical R link functions (the only ones allowed with strict = TRUE) and the map of the old aliases
dsl_fun_canonical <- c(plogis = "ilogit", pnorm = "phi", qlogis = "logit", qnorm = "probit")
dsl_fun_legacy <- c(
  inv_logit = "plogis", ilogit = "plogis", expit = "plogis",
  Phi = "pnorm", phi = "pnorm", iprobit = "pnorm",
  logit = "qlogis", probit = "qnorm"
)
# Table of compatible aliases (for strict = FALSE and for inspection from outside)
dsl_fun_alias <- c(
  inv_logit = "ilogit", ilogit = "ilogit", expit = "ilogit", plogis = "ilogit",
  pnorm = "phi", Phi = "phi", phi = "phi", iprobit = "phi",
  qlogis = "logit", logit = "logit", qnorm = "probit", probit = "probit"
)

dsl_rename_funs <- function(e, in_red = FALSE, strict = TRUE) {
  if (!is.call(e)) return(e)
  f <- e[[1]]
  fn <- ""
  if (is.name(f)) {
    fn <- as.character(f)
    if (isTRUE(strict) && fn %in% names(dsl_fun_legacy)) {
      stop(sprintf(
        "jaba_model (strict): use canonical R function `%s()` instead of `%s()` (or use strict = FALSE in dsl_translate())",
        dsl_fun_legacy[[fn]], fn
      ), call. = FALSE)
    }
    if (fn %in% names(dsl_fun_alias)) e[[1]] <- as.name(dsl_fun_alias[[fn]])
    if (in_red && fn == "^") e[[1]] <- as.name("pow")
    in_red <- in_red || dsl_is_reducer(e)
  }
  if (identical(f, as.name("["))) return(e)
  for (k in seq_along(e)[-1]) {
    if (!dsl_is_empty(e[[k]]) && !is.null(e[[k]])) e[[k]] <- dsl_rename_funs(e[[k]], in_red, strict = strict)
  }
  if (fn %in% c(names(dsl_fun_alias), names(dsl_link_args), dsl_one_arg)) e <- dsl_link_call(e, fn)
  e
}

# Integration and inference strategies: pipe function -> latent name in the IR / engine and the arguments it accepts
dsl_methods <- list(
  quadrature = list(latent = "quadrature", args = "n_points"),
  grid = list(latent = "grid", args = character()),
  laplace = list(latent = "laplace", args = character()),
  enumerate = list(latent = "sum", args = character()),
  variational = list(latent = "laplace", args = c("method", "q", "S")),
  vi = list(latent = "laplace", args = c("method", "q", "S")),
  latent = list(latent = "auto", args = character())
)
dsl_method_canonical <- function(name) {
  if (identical(name, "variational")) "vi" else name
}
dsl_integrate_alias <- c(quadrature = "quadrature", grid = "grid", laplace = "laplace", sum = "enumerate")

# Method call of a pipe -> list(name, args) (arguments not yet evaluated)
dsl_method <- function(m, name, strict = TRUE) {
  fn <- as.character(m[[1]])
  if (length(m) < 2L) stop(sprintf("jaba_model: write `%s ~ dist(...) |> %s()`", name, fn), call. = FALSE)
  args <- as.list(m)[-(1:2)]
  if (fn == "integrate") {
    if (isTRUE(strict)) {
      stop(sprintf(
        "jaba_model (strict): `|> integrate()` is removed; use `|> quadrature()`, `|> laplace()`, `|> enumerate()`, `|> grid()`, or `|> latent()` for `%s` (or use strict = FALSE in dsl_translate())",
        name
      ), call. = FALSE)
    }
    if (length(args) == 0L) return(list(name = "quadrature", args = list()))
    if (length(args) == 1L && identical(names(args), "n_points")) {
      return(list(name = "quadrature", args = args))
    }
    if (length(args) != 1L || !is.character(args[[1]]) || !args[[1]] %in% names(dsl_integrate_alias)) {
      stop(sprintf("jaba_model: integrate() takes n_points = ... or %s; or write |> quadrature(), |> laplace(), ...",
        paste0("\"", names(dsl_integrate_alias), "\"", collapse = ", ")), call. = FALSE)
    }
    return(list(name = dsl_integrate_alias[[args[[1]]]], args = list()))
  }
  spec <- dsl_methods[[fn]]
  nm <- names(args) %||% rep("", length(args))
  if (any(nm == "") || !all(nm %in% spec$args) || anyDuplicated(nm)) {
    takes <- if (length(spec$args) == 0L) "no arguments" else paste0(spec$args, " =", collapse = ", ")
    stop(sprintf("jaba_model: %s() takes %s", fn, takes), call. = FALSE)
  }
  list(name = dsl_method_canonical(fn), args = args)
}

# Does statement p use any one of these modifiers?
dsl_has <- function(p, what) !all(vapply(p[what], is.null, NA))

# Takes off the modifiers, which combine in any order: fix / tie / ordered / censor / manifest / method
dsl_peel_pipes <- function(rhs, name, strict = TRUE) {
  method_verbs <- c(names(dsl_methods), "integrate")
  all_verbs <- c("fix", "tie", "ordered", "cut", "censor", "manifest", method_verbs)
  out <- list(rhs = rhs, fix = NULL, as_data = NULL, tie = NULL, ordered = NULL, censor = NULL, manifest = NULL, method = NULL)
  seen <- character()

  while (is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% all_verbs) {
    fn <- as.character(rhs[[1]])
    # cut() is an action on the graph now, not a part of the model
    if (fn == "cut") {
      stop(sprintf(paste0("jaba_model: `|> cut()` on `%s` is no longer part of a model. Write the model without it and then: ",
        "jaba_graph(model, data) |> cut_from(%s, y), where `y` is the observed variable that `%s` must not learn from"), name, name, name), call. = FALSE)
    }
    key <- if (fn %in% method_verbs) "method" else fn
    if (key %in% seen) {
      if (key == "method") {
        stop(sprintf("jaba_model: `%s` has more than one integration/latent pipe modifier", name), call. = FALSE)
      }
      stop(sprintf("jaba_model: `%s` repeats `|> %s()`", name, fn), call. = FALSE)
    }
    if (length(rhs) < 2L) {
      stop(sprintf("jaba_model: write `%s ~ dist(...) |> %s(...)`", name, fn), call. = FALSE)
    }
    seen <- c(seen, key)
    if (fn == "fix") {
      f <- dsl_parse_fix(rhs, name)
      out$fix <- f$values
      out$as_data <- f$as_data
    } else if (fn == "tie") {
      if (length(rhs) != 3L || (!is.null(names(rhs)[3]) && nzchar(names(rhs)[3]))) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> tie(map)` with a label vector/matrix/array", name), call. = FALSE)
      }
      out$tie <- rhs[[3]]
    } else if (fn == "ordered") {
      oargs <- as.list(rhs)[-(1:2)]
      if (length(oargs) == 0L) {
        out$ordered <- list(axis = NULL)
      } else if (length(oargs) == 1L && (is.null(names(oargs)) || names(oargs)[1] %in% c("", "axis"))) {
        out$ordered <- list(axis = oargs[[1]])
      } else {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> ordered()` or `|> ordered(axis = k)`", name), call. = FALSE)
      }
    } else if (fn == "censor") {
      cargs <- as.list(rhs)[-(1:2)]
      if (length(cargs) == 0L || is.null(names(cargs)) || !all(names(cargs) %in% c("lower", "upper")) ||
          anyDuplicated(names(cargs))) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> censor(lower =, upper =)` (one or both)", name), call. = FALSE)
      }
      out$censor <- cargs
    } else if (fn == "manifest") {
      if (length(rhs) != 2L) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> manifest()` with no arguments", name), call. = FALSE)
      }
      out$manifest <- TRUE
    } else {
      out$method <- dsl_method(rhs, name, strict = strict)
    }
    rhs <- rhs[[2]]
  }

  out$rhs <- rhs
  # Mutually exclusive combinations are stopped at once
  for (fn in c("manifest", "censor")) if (!is.null(out[[fn]]) && dsl_has(out, c("method", "fix", "tie", "ordered"))) {
    stop(sprintf("jaba_model: %s() is for observed data; `%s` cannot combine %s() with fix/tie/ordered/method", fn, name, fn), call. = FALSE)
  }
  if (!is.null(out$method) && dsl_has(out, c("fix", "tie", "ordered"))) {
    stop(sprintf("jaba_model: `%s` cannot combine integration (`|> %s()`) with fix()/tie()/ordered()",
      name, out$method$name), call. = FALSE)
  }
  if (!is.null(out$ordered) && !is.null(out$fix) && is.null(out$tie)) {
    stop(sprintf(
      "jaba_model: `%s` cannot combine ordered() with fix() directly (fixing inside an ordered transform fixes log-differences); use `|> ordered() |> fix(...) |> tie(...)` to fix an entire anchor slice",
      name
    ), call. = FALSE)
  }
  out
}

# Check and standardize an inference setting (used by dsl_set_inference and dsl_translate(inference = ))
dsl_parse_inference_spec <- function(spec, var) {
  if (is.null(spec) || (is.character(spec) && length(spec) == 1L && identical(spec, "fixed"))) {
    return(list(clear = TRUE))
  }
  if (is.character(spec) && length(spec) == 1L) {
    if (!spec %in% names(dsl_methods)) {
      stop(sprintf("jaba_model: unknown inference strategy `%s` for `%s`; choose from %s or \"fixed\"",
        spec, var, paste(names(dsl_methods), collapse = ", ")), call. = FALSE)
    }
    return(list(name = dsl_method_canonical(spec), args = list()))
  }
  if (is.list(spec) && length(spec) >= 1L) {
    nm <- names(spec) %||% rep("", length(spec))
    if (nm[1] == "" && is.character(spec[[1]]) && length(spec[[1]]) == 1L) {
      strat <- spec[[1]]
      rest <- spec[-1]
    } else if ("strategy" %in% nm && is.character(spec[["strategy"]]) && length(spec[["strategy"]]) == 1L) {
      strat <- spec[["strategy"]]
      rest <- spec[nm != "strategy"]
    } else if ("method" %in% nm && is.character(spec[["method"]]) && length(spec[["method"]]) == 1L &&
        spec[["method"]] %in% c(names(dsl_methods), "fixed")) {
      strat <- spec[["method"]]
      rest <- spec[-match("method", nm)]
    } else {
      stop(sprintf("jaba_model: inference spec for `%s` must be a strategy name or list(\"quadrature\", n_points = 15)", var),
        call. = FALSE)
    }
    if (identical(strat, "fixed")) return(list(clear = TRUE))
    if (!strat %in% names(dsl_methods)) {
      stop(sprintf("jaba_model: unknown inference strategy `%s` for `%s`", strat, var), call. = FALSE)
    }
    rnm <- names(rest) %||% rep("", length(rest))
    allowed <- dsl_methods[[strat]]$args
    if (length(rest) > 0L && (any(rnm == "") || !all(rnm %in% allowed) || anyDuplicated(rnm))) {
      takes <- if (length(allowed) == 0L) "no arguments" else paste0(allowed, " =", collapse = ", ")
      stop(sprintf("jaba_model: inference strategy %s for `%s` takes %s", strat, var, takes), call. = FALSE)
    }
    return(list(name = dsl_method_canonical(strat), args = rest, evaluated = TRUE))
  }
  stop(sprintf("jaba_model: invalid inference spec for `%s`", var), call. = FALSE)
}

#' Override latent-variable inference strategies on a `jaba_dsl` blueprint
#'
#' Returns a new `jaba_dsl` blueprint with updated inference strategies without
#' mutating the original model definition. Variables declared with `|> latent()`
#' (or any existing marginalization pipe) can be switched between `"quadrature"`,
#' `"laplace"`, `"grid"`, `"enumerate"`, `"vi"`, or `"fixed"`.
#'
#' @param model A `jaba_dsl` object created by [jaba_model()].
#' @param ... Named inference specifications, e.g.
#'   `theta = "laplace"`, `theta = list("quadrature", n_points = 15)`,
#'   `u = "laplace"`, `z = "enumerate"`.
#' @return A new `jaba_dsl` object with updated `$inference`.
#' @export
dsl_set_inference <- function(model, ...) {
  if (!inherits(model, "jaba_dsl")) {
    stop("jaba_model: dsl_set_inference() requires a `jaba_dsl` object from jaba_model()", call. = FALSE)
  }
  specs <- list(...)
  if (length(specs) == 0L) return(model)
  nm <- names(specs) %||% rep("", length(specs))
  if (any(nm == "") || anyDuplicated(nm)) {
    stop("jaba_model: dsl_set_inference() arguments must all have unique variable names", call. = FALSE)
  }
  parsed <- stats::setNames(lapply(nm, \(v) dsl_parse_inference_spec(specs[[v]], v)), nm)
  out <- model
  out$inference <- utils::modifyList(out$inference %||% list(), parsed)
  out
}

# Parse the LHS: a single variable name y or several outcomes c(y1, y2, ...)
dsl_parse_lhs_vars <- function(lhs) {
  if (is.name(lhs)) return(as.character(lhs))
  if (is.call(lhs) && identical(lhs[[1]], as.name("c")) && length(lhs) >= 3L) {
    items <- as.list(lhs)[-1]
    if (!all(vapply(items, is.name, logical(1)))) {
      stop("jaba_model: multi-outcome LHS must be plain variable names, e.g. `c(y, rt)`: ", deparse1(lhs), call. = FALSE)
    }
    nms <- vapply(items, as.character, character(1))
    if (anyDuplicated(nms)) {
      stop("jaba_model: duplicate variable on LHS: ", deparse1(lhs), call. = FALSE)
    }
    return(nms)
  }
  stop("jaba_model: the left side must be a plain name (or `c(y1, y2)` for joint mixture/loglik), not ",
    deparse1(lhs), call. = FALSE)
}

# A covariance matrix for each group is not built as an array: the same model has the variables one after the other, as regressions
dsl_group_matrices <- c(
  "For a covariance matrix per group, write the variables one after the other, with numbers for each group:",
  "  s1 ~ half_normal(2, dim = G); s2 ~ half_normal(2, dim = G); b21 ~ normal(0, 1, dim = G)",
  "  f1 ~ normal(0, s1[grp], dim = N) |> latent()",
  "  f2 ~ normal(b21[grp] * f1, s2[grp], dim = N) |> latent()",
  "  cov21 <- b21 * s1^2          # after the fit: confint(f, \"cov21\")",
  "The likelihood is the same; the prior is not an inverse Wishart. Three factors: COMING_FROM.md, 'Two groups'.")
dsl_stop_matrices <- function(s) {
  graph_stop(sprintf(if (s$dist == "lkj_corr") "%s() gives one matrix, so `%s` takes `dim = K` only." else "%s() gives one matrix, so `%s` cannot have `dim =`.",
    s$dist, s$name), more = dsl_group_matrices)
}

# What an unknown distribution may have been meant to be: a name that is spelled nearly the same, or begins as the R or BUGS name does
# (dnorm, norm), or the two that are a t distribution with 1 degree of freedom
dsl_near_dist <- function(rhs) {
  if (!is.call(rhs) || !is.name(rhs[[1L]])) return("")
  f <- as.character(rhs[[1L]])
  words <- names(dsl_dist_table())
  short <- sub("^d", "", f)
  near <- c(cauchy = "student_t(1, location, scale)", half_cauchy = "half_t(1, scale)")[f]
  if (is.na(near)) near <- words[startsWith(words, short) & nchar(short) > 2L | utils::adist(f, words)[1L, ] <= max(1L, nchar(f) %/% 4L)]
  if (length(near) == 0L) return(sprintf("\n  `%s()` is not one. They are: %s, and those of register_distribution().", f, paste(words, collapse = ", ")))
  sprintf("\n  `%s()` is not one. Did you mean %s?", f, paste0("`", near, "`", collapse = " or "))
}

# Turn a single `obs ~ dist(...)` or `{ obs1 ~ dist1(...); obs2 ~ dist2(...) }` into log density call expressions
# Returns list(expr = call, targets = character)
dsl_mix_comp_expr <- function(comp, default_obs = NULL, strict = TRUE) {
  to_lpdf <- function(obs_sym, rhs) {
    if (!is.name(obs_sym)) {
      stop("jaba_model: mixture() target must be a variable name: ", deparse1(obs_sym), call. = FALSE)
    }
    if (!is.call(rhs) || !is.name(rhs[[1]]) || !as.character(rhs[[1]]) %in% names(dsl_dist_table())) {
      stop("jaba_model: mixture() component must be a distribution call: ", deparse1(rhs), dsl_near_dist(rhs), call. = FALSE)
    }
    if ("observed" %in% names(rhs)) {
      stop("jaba_model: `observed =` is no longer part of the language, and a mixture() component takes no mark; mark the outer mixture() with `|> manifest()`",
        call. = FALSE)
    }
    m <- dsl_match(rhs, as.character(obs_sym))
    spec <- dsl_dist_table()[[m$dist]]
    if (!is.null(spec$out) || !is.function(spec$ir) || length(spec$vec) > 0L || length(spec$mat) > 0L) {
      stop(sprintf("jaba_model: mixture() component `%s()` is not supported (use scalar-parameter univariate distributions)",
        m$dist), call. = FALSE)
    }
    if (!is.null(m$lower) || !is.null(m$upper)) {
      stop(sprintf("jaba_model: mixture() component `%s()` does not support lower=/upper= truncation", m$dist),
        call. = FALSE)
    }
    if (!is.null(m$dim)) {
      stop("jaba_model: do not set `dim =` inside a mixture() component; mark the outer mixture() with `|> manifest()`",
        call. = FALSE)
    }
    m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
    ir_call <- spec$ir(m$args)
    d_nm <- as.character(ir_call[[1]])
    if (d_nm %in% c("T", "dflat", "dhalfflat")) {
      stop(sprintf("jaba_model: mixture() component `%s()` is not supported; use a distribution without truncation", m$dist), call. = FALSE)
    }
    d_args <- as.list(ir_call)[-1]
    if (identical(d_nm, "dbern") && is.call(d_args$prob)) {
      fn <- as.character(d_args$prob[[1]])
      if (identical(fn, "ilogit")) {
        d_nm <- "dbern_logit"; d_args <- list(eta = d_args$prob[[2]])
      } else if (identical(fn, "phi")) {
        d_nm <- "dbern_probit"; d_args <- list(eta = d_args$prob[[2]])
      } else if (identical(fn, "icloglog")) {
        d_nm <- "dbern_cloglog"; d_args <- list(eta = d_args$prob[[2]])
      }
    } else if (identical(d_nm, "dpois") && is.call(d_args$lambda) && identical(d_args$lambda[[1]], as.name("exp"))) {
      d_nm <- "dpois_log"; d_args <- list(log_lambda = d_args$lambda[[2]])
    }
    list(expr = as.call(c(list(as.name(paste0("lpdf_", d_nm)), obs_sym), d_args)),
         targets = as.character(obs_sym))
  }
  if (!is.null(default_obs)) return(to_lpdf(default_obs, comp))
  if (is.call(comp) && identical(comp[[1]], as.name("~"))) {
    return(to_lpdf(comp[[2]], comp[[3]]))
  }
  if (is.call(comp) && identical(comp[[1]], as.name("{"))) {
    items <- as.list(comp)[-1]
    if (length(items) == 0L) stop("jaba_model: empty component block in mixture()", call. = FALSE)
    parts <- lapply(items, \(it) {
      if (!is.call(it) || !identical(it[[1]], as.name("~"))) {
        stop("jaba_model: each line in a mixture() block must be `obs ~ dist(...)`: ", deparse1(it), call. = FALSE)
      }
      to_lpdf(it[[2]], it[[3]])
    })
    return(list(
      expr = Reduce(\(a, b) call("+", a, b), lapply(parts, `[[`, "expr")),
      targets = unique(unlist(lapply(parts, `[[`, "targets"), use.names = FALSE))
    ))
  }
  stop("jaba_model: mixture() component must be `obs ~ dist(...)` or `{ ... }`: ", deparse1(comp), call. = FALSE)
}

# A statement in two parts: `base`, the statement without its modifiers, and `pipes`, the text of each modifier in the
# order in which it is written (`manifest()`, `censor(upper = U)`). R stores `a |> f(x)` as f(a, x)
dsl_split_pipes <- function(s) {
  two_sided <- is.call(s) && length(s) == 3L && (identical(s[[1L]], as.name("~")) || identical(s[[1L]], as.name("<-")))
  rhs <- if (two_sided) s[[3L]] else s
  verbs <- c("fix", "tie", "ordered", "cut", "censor", "manifest", names(dsl_methods), "integrate")
  pipes <- character()
  while (is.call(rhs) && is.name(rhs[[1L]]) && as.character(rhs[[1L]]) %in% verbs && length(rhs) >= 2L) {
    pipes <- c(deparse1(rhs[-2L]), pipes)
    rhs <- rhs[[2L]]
  }
  if (two_sided) s[[3L]] <- rhs else s <- rhs
  list(base = s, rhs = rhs, pipes = pipes)
}

# `observed =` inside a distribution call, mixture() or loglik() was the old way to mark data. It stops here, and the
# message shows the statement as it is written now. A distribution that has an argument of its own with this name keeps it
dsl_refuse_observed <- function(s) {
  tilde <- is.call(s) && identical(s[[1L]], as.name("~")) && length(s) == 3L
  p <- dsl_split_pipes(s)
  rhs <- p$rhs
  pipes <- p$pipes
  if (!is.call(rhs) || !is.name(rhs[[1L]])) return(invisible())
  at <- which((names(rhs) %||% rep("", length(rhs))) == "observed")
  if (length(at) == 0L || "observed" %in% dsl_dist_table()[[as.character(rhs[[1L]])]]$args) return(invisible())
  val <- rhs[[at[1L]]]
  if (isTRUE(val) && tilde) pipes <- c("manifest()", setdiff(pipes, "manifest()"))
  now <- paste(c(paste0(if (tilde) paste0(deparse1(s[[2L]]), " ~ "), deparse1(rhs[-at])), pipes), collapse = " |> ")
  if (isTRUE(val)) stop(sprintf("jaba_model: write `%s`; `observed = TRUE` is no longer part of the language", now), call. = FALSE)
  if (isFALSE(val)) {
    stop(sprintf(paste0("jaba_model: write `%s`; `observed = FALSE` is no longer part of the language. A statement without ",
      "`|> manifest()` is not data%s"), now, if (length(pipes) == 0L) "; add `|> latent()` when it is a latent variable to integrate out" else ""),
      call. = FALSE)
  }
  stop(sprintf("jaba_model: `observed = %s` is no longer part of the language. Write `%s`, and add `|> manifest()` when it is data",
    deparse1(val), now), call. = FALSE)
}

# Parse mixture(weight, comp1, ..., compK)
dsl_parse_mixture <- function(rhs, lhs_vars = NULL, strict = TRUE) {
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  bad_nm <- nm[nm != ""]
  if (length(bad_nm) > 0L) {
    stop(sprintf("jaba_model: mixture() takes positional (weight, comp1, ..., compK), not `%s`",
      bad_nm[1]), call. = FALSE)
  }
  if (length(args) < 3L) {
    stop("jaba_model: mixture() needs a weight and at least two components: mixture(w, comp1, comp2, ...)", call. = FALSE)
  }
  w_expr <- dsl_rename_funs(args[[1]], strict = strict)
  comp_raw <- args[-1]
  default_obs <- if (!is.null(lhs_vars) && length(lhs_vars) == 1L) as.name(lhs_vars[1]) else NULL
  parsed_comps <- lapply(comp_raw, dsl_mix_comp_expr, default_obs = default_obs, strict = strict)
  if (!is.null(lhs_vars) && length(lhs_vars) > 1L) {
    for (ci in seq_along(parsed_comps)) {
      tgs <- parsed_comps[[ci]]$targets
      if (!setequal(tgs, lhs_vars)) {
        stop(sprintf(
          "jaba_model: mixture() component %d models (%s), which does not match LHS c(%s)",
          ci, paste(tgs, collapse = ", "), paste(lhs_vars, collapse = ", ")
        ), call. = FALSE)
      }
    }
  }
  all_targets <- unique(unlist(lapply(parsed_comps, `[[`, "targets"), use.names = FALSE))
  list(
    kind = "stoch",
    name = NA_character_,
    standalone_ll = TRUE,
    lhs_vars = lhs_vars %||% all_targets,
    dist = "loglik",
    args = list(),
    mixture = list(weight = w_expr, comps = lapply(parsed_comps, `[[`, "expr"))
  )
}

# One statement -> list(kind = "stoch" / "determ", ...)
dsl_statement <- function(s, strict = TRUE) {
  # Standalone bare loglik(expr): forbidden with strict = TRUE, kept for old code with strict = FALSE
  if (is.call(s) && identical(s[[1]], as.name("loglik"))) {
    if (isTRUE(strict)) {
      stop("jaba_model (strict): bare `loglik(...)` is not allowed; write `y ~ loglik(expr) |> manifest()` or `c(y1, y2) ~ loglik(expr) |> manifest()` (or use strict = FALSE in dsl_translate())",
        call. = FALSE)
    }
    if (length(s) != 2L) {
      stop("jaba_model: write standalone loglik(expr) with one log-likelihood expression", call. = FALSE)
    }
    return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE, lhs_vars = character(),
      dist = "loglik", args = list(ll = dsl_rename_funs(s[[2]], strict = strict))))
  }
  # Standalone bare mixture(w, ...): forbidden with strict = TRUE, kept for old code with strict = FALSE
  if (is.call(s) && identical(s[[1]], as.name("mixture"))) {
    if (isTRUE(strict)) {
      stop("jaba_model (strict): bare `mixture(...)` is not allowed; write `y ~ mixture(w, d1, d2) |> manifest()` or `c(y1, y2) ~ mixture(w, { ... }, { ... }) |> manifest()` (or use strict = FALSE in dsl_translate())",
        call. = FALSE)
    }
    dsl_refuse_observed(s)
    return(dsl_parse_mixture(s, lhs_vars = NULL, strict = strict))
  }
  if (!is.call(s) || !(identical(s[[1]], as.name("<-")) || identical(s[[1]], as.name("~")))) {
    stop("jaba_model: each statement is `x ~ dist(...)` or `x <- expression`; for loops are not allowed ",
      "(write the statement vectorized): ", deparse1(s), call. = FALSE)
  }
  is_tilde <- identical(s[[1]], as.name("~"))
  if (is_tilde) dsl_refuse_observed(s)
  lhs_vars <- dsl_parse_lhs_vars(s[[2]])
  rhs <- s[[3]]

  lhs_label <- paste(lhs_vars, collapse = ", ")
  peeled <- dsl_peel_pipes(rhs, lhs_label, strict = strict)
  base_rhs <- peeled$rhs

  # The only mark of data: TRUE with `|> manifest()`, NULL without
  marked <- if (isTRUE(peeled$manifest)) TRUE

  # Mixture statement with one or several outcomes: y ~ mixture(...) or c(y, rt) ~ mixture(...) |> manifest()
  if (is_tilde && is.call(base_rhs) && identical(base_rhs[[1]], as.name("mixture"))) {
    if (dsl_has(peeled, c("censor", "method", "fix", "tie", "ordered"))) {
      stop(sprintf("jaba_model: mixture() on `%s` only supports `|> manifest()` as a pipe modifier", lhs_label), call. = FALSE)
    }
    res <- dsl_parse_mixture(base_rhs, lhs_vars = lhs_vars, strict = strict)
    res$observed <- marked
    return(res)
  }
  # Custom log-likelihood with several outcomes: c(y, rt) ~ loglik(expr) |> manifest()
  if (is_tilde && length(lhs_vars) > 1L) {
    if (is.call(base_rhs) && identical(base_rhs[[1]], as.name("loglik"))) {
      if (dsl_has(peeled, c("censor", "method", "fix", "tie", "ordered"))) {
        stop(sprintf("jaba_model: loglik() on `%s` only supports `|> manifest()` as a pipe modifier", lhs_label), call. = FALSE)
      }
      m <- dsl_match(base_rhs, lhs_label)
      m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
      return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE, lhs_vars = lhs_vars,
        dist = "loglik", args = m$args, observed = marked))
    }
    stop("jaba_model: multi-outcome LHS `c(...)` is only supported with mixture() or loglik(): ", deparse1(s), call. = FALSE)
  }

  name <- lhs_vars[1]
  is_dist <- is.call(base_rhs) && is.name(base_rhs[[1]]) && as.character(base_rhs[[1]]) %in% names(dsl_dist_table())

  if (!is_tilde) {
    if (is_dist || dsl_has(peeled, c("method", "fix", "tie", "ordered", "censor", "manifest"))) {
      stop(sprintf("jaba_model: a distribution or pipe modifier is written with `~`: %s ~ %s", name, deparse1(s[[3]])),
        call. = FALSE)
    }
    return(list(kind = "determ", name = name, value = dsl_rename_funs(base_rhs, strict = strict)))
  }

  if (!is_dist) stop("jaba_model: the right side of `~` must be a distribution: ", deparse1(s), dsl_near_dist(base_rhs), call. = FALSE)
  m <- dsl_match(base_rhs, name)
  m$observed <- marked
  m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
  m$lower <- dsl_rename_funs(m$lower, strict = strict)
  m$upper <- dsl_rename_funs(m$upper, strict = strict)
  c(list(kind = "stoch", name = name, method = peeled$method, fix = peeled$fix, as_data = peeled$as_data, tie = peeled$tie,
    ordered = peeled$ordered, censor = peeled$censor), m)
}

# Gives the arguments of a distribution call their names (positional ones in the order of dsl_dists) and takes out
# dim, lower and upper. A missing argument stops here (built-in and registered alike), and only here are
# defaults filled in
dsl_match <- function(rhs, of) {
  dist <- as.character(rhs[[1]])
  spec <- dsl_dist_table()[[dist]]
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  dim <- args[["dim"]]
  lower <- args[["lower"]]
  upper <- args[["upper"]]
  # lower and upper are uniform()'s own arguments, not a truncation
  if (any(c("lower", "upper") %in% spec$args)) lower <- upper <- NULL
  extra <- setdiff(c("dim", "lower", "upper"), spec$args)
  args <- args[!nm %in% extra]
  nm <- nm[!nm %in% extra]
  bad <- setdiff(nm[nm != ""], spec$args)
  if (length(bad) > 0L) {
    stop(sprintf("jaba_model: `%s`: %s() has no argument %s; its arguments are %s, dim, lower, upper", of, dist,
      paste(bad, collapse = ", "), paste(spec$args, collapse = ", ")), call. = FALSE)
  }
  if ((!is.null(lower) || !is.null(upper)) && !dist %in% dsl_truncatable) {
    stop(sprintf("jaba_model: `%s`: lower = and upper = are available for %s, not for %s()", of,
      paste0(dsl_truncatable, "()", collapse = ", "), dist), call. = FALSE)
  }
  free <- setdiff(spec$args, nm)
  pos <- which(nm == "")
  if (length(pos) > length(free)) stop(sprintf("jaba_model: `%s`: too many arguments in %s()", of, dist), call. = FALSE)
  nm[pos] <- free[seq_along(pos)]
  names(args) <- nm
  alt <- spec$one_of
  need <- setdiff(spec$args, c(names(spec$default), unlist(alt), nm))
  if (length(need) > 0L) {
    stop(sprintf("jaba_model: `%s`: %s() needs %s; write %s(%s)", of, dist, paste(need, collapse = " and "), dist,
      paste(setdiff(spec$args, unlist(alt[-1L])), collapse = ", ")), call. = FALSE)
  }
  written <- intersect(unlist(alt), nm)
  if (length(alt) > 0L && !any(vapply(alt, setequal, NA, written))) {
    # Only a part of one set is written: say what is missing from it
    part <- Filter(\(a) length(written) > 0L && all(written %in% a), alt)
    if (length(part) == 1L) {
      stop(sprintf("jaba_model: `%s`: %s() with %s = needs %s = too", of, dist, written[1L], setdiff(part[[1L]], written)[1L]),
        call. = FALSE)
    }
    stop(sprintf("jaba_model: `%s`: %s() needs exactly one of %s", of, dist,
      paste(vapply(alt, \(a) paste0(a, " =", collapse = " with "), ""), collapse = " or ")), call. = FALSE)
  }
  fill <- spec$default[setdiff(names(spec$default), nm)]
  list(dist = dist, args = c(args, fill[lengths(fill) > 0L]), dim = dim, lower = lower, upper = upper)
}

# Distributions that accept lower =, upper =: translated to the truncation T(distribution, lower, upper)
dsl_truncatable <- c("normal", "lognormal", "student_t", "exponential", "gamma", "beta")

dsl_truncate <- function(dcall, s, ctx, n, i) {
  if (is.null(s$lower) && is.null(s$upper)) return(dcall)
  bound <- function(b, inf) {
    if (is.null(b)) return(inf)
    rows <- dsl_rows(b, ctx$dims)
    if (rows != 1L && rows != n) {
      stop(sprintf("jaba_model: lower/upper of `%s` must have length 1 or %d", s$name, n), call. = FALSE)
    }
    dsl_index(b, ctx$dims, n, i)
  }
  call("T", dcall, bound(s$lower, -Inf), bound(s$upper, Inf))
}

# Bounds of a matrix or three-dimensional parameter: after matching the axes, one number must remain for each element
dsl_check_bound <- function(s, b, dim, ctx) {
  left <- setdiff(all.vars(s[[b]]), names(Filter(\(d) identical(as.integer(d), 1L), ctx$dims)))
  bad <- Filter(\(v) is.null(ctx$dims[[v]]) || prod(ctx$dims[[v]]) > 1L, left)
  rows <- tryCatch(dsl_rows(s[[b]], ctx$dims), error = \(err) NA_integer_)
  if (identical(rows, 1L)) return(invisible())
  size <- paste(dim, collapse = " x ")
  what <- if (length(bad) == 1L) sprintf(", and `%s` has %s", bad, paste(ctx$dims[[bad]], collapse = " x ")) else ""
  stop(sprintf(paste0("jaba_model: `%s` of `%s` does not fit its dimensions %s%s. It can be one number, a %s array with one value ",
    "for every element, or a vector as long as one axis (%s), when the axes differ in length or have names"), b, s$name, size, what, size,
  paste(dim, collapse = " or ")), call. = FALSE)
}

dsl_is_empty <- function(x) is.symbol(x) && !nzchar(as.character(x))

dsl_dims_of <- function(v, dims) {
  d <- dims[[v]]
  if (is.null(d)) stop(sprintf("jaba_model: `%s` is used before it is defined (and is not in `data`)", v), call. = FALSE)
  d
}

# Safe evaluation in ctx$env (with strict = TRUE nothing leaks in from the outer environment, with a clear error message)
dsl_eval <- function(expr, ctx, label = deparse1(expr), env = ctx$env) {
  tryCatch(
    eval(expr, env),
    error = function(err) {
      if (isTRUE(ctx$strict)) {
        stop(sprintf(
          "jaba_model: cannot compute %s: %s. The model reads only its data: put what is missing there, as in list(..., N = N).",
          label, conditionMessage(err)
        ), call. = FALSE)
      }
      stop(sprintf("jaba_model: cannot evaluate `%s`: %s", label, conditionMessage(err)), call. = FALSE)
    }
  )
}

# Parse dim = ...: supports numbers, named numbers c(person = N, item = J), and a character vector of coords
# c("person", "item")
dsl_eval_dim <- function(dim_expr, ctx, name) {
  if (is.null(dim_expr)) return(list(dims = NULL, dim_names = NULL))
  val <- dsl_eval(dim_expr, ctx, paste0("dim of `", name, "`"))
  if (is.character(val)) {
    if (length(val) == 0L || anyNA(val) || any(!nzchar(val))) {
      stop(sprintf("jaba_model: character dim of `%s` must be non-empty coordinate names", name), call. = FALSE)
    }
    if (is.null(ctx$coords)) {
      stop(sprintf("jaba_model: dim = c(%s) for `%s` requires `coords = list(...)` in dsl_translate()",
        paste0("\"", val, "\"", collapse = ", "), name), call. = FALSE)
    }
    miss <- setdiff(val, names(ctx$coords))
    if (length(miss) > 0L) {
      stop(sprintf("jaba_model: dim of `%s` references unknown coord(s): %s (available: %s)",
        name, paste(miss, collapse = ", "), paste(names(ctx$coords), collapse = ", ")), call. = FALSE)
    }
    if (anyDuplicated(val)) {
      dup_ax <- val[duplicated(val)][1L]
      stop(sprintf("jaba_model: dim of `%s` has duplicate axis name `%s`; every axis must have a unique name",
        name, dup_ax), call. = FALSE)
    }
    dims <- as.integer(vapply(val, \(cn) length(ctx$coords[[cn]]), integer(1)))
    ctx$named_dims <- c(ctx$named_dims, val)
    return(list(dims = dims, dim_names = as.character(val)))
  }
  if (!is.numeric(val) || length(val) == 0L || anyNA(val) || any(val < 1) || any(val != floor(val))) {
    stop(sprintf("jaba_model: dim of `%s` must be positive integer(s) or coordinate name(s)", name), call. = FALSE)
  }
  nm <- names(val)
  dims <- as.integer(unname(val))
  dim_names <- NULL
  if (!is.null(nm) && any(nzchar(nm))) {
    if (any(!nzchar(nm))) {
      stop(sprintf("jaba_model: dim of `%s` mixes named and unnamed axes; name all axes or none", name), call. = FALSE)
    }
    if (anyDuplicated(nm)) {
      dup_ax <- nm[duplicated(nm)][1L]
      stop(sprintf("jaba_model: dim of `%s` has duplicate axis name `%s`; every axis must have a unique name",
        name, dup_ax), call. = FALSE)
    }
    dim_names <- nm
    if (!is.null(ctx$coords)) {
      for (a in seq_along(dim_names)) {
        cn <- dim_names[a]
        if (cn %in% names(ctx$coords) && length(ctx$coords[[cn]]) != dims[a]) {
          stop(sprintf("jaba_model: dim `%s` = %d for `%s` conflicts with length(coords$%s) = %d",
            cn, dims[a], name, cn, length(ctx$coords[[cn]])), call. = FALSE)
        }
      }
    }
  }
  ctx$named_dims <- c(ctx$named_dims, dim_names)
  list(dims = dims, dim_names = dim_names)
}

# Several numbers of rows must agree: 1 or the same n
dsl_common <- function(r, e) {
  n <- max(c(1L, r))
  if (any(r != 1L & r != n)) {
    stop(sprintf("jaba_model: lengths %s do not match in %s", paste(unique(r), collapse = " and "), deparse1(e)), call. = FALSE)
  }
  n
}

# How many rows an expression with one number per row has (1 = does not vary by row). A multi-dimensional array needs
# indices that pick out one number: lambda[item, 2] or cut[item, 1, group]
dsl_rows <- function(e, dims, in_red = FALSE) {
  if (is.numeric(e) || is.logical(e)) {
    if (length(e) != 1L) stop("jaba_model: write vectors of numbers in `data`, not in the code", call. = FALSE)
    return(1L)
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, dims)
    if (length(d) > 1L) stop(sprintf("jaba_model: `%s` is an array; index it, as in %s[rows, 1]", v, v), call. = FALSE)
    if (in_red) return(1L)
    return(as.integer(d))
  }
  if (!is.call(e)) return(1L)
  if (identical(e[[1]], as.name("["))) {
    if (!is.name(e[[2]])) stop("jaba_model: index a name, as in a[item]: ", deparse1(e), call. = FALSE)
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, dims)
    idx <- as.list(e)[-(1:2)]
    if (length(idx) != length(d)) {
      stop(sprintf("jaba_model: `%s` has %d dimension(s); give %d index(es): %s", v, length(d), length(d), deparse1(e)),
        call. = FALSE)
    }
    empty <- vapply(idx, dsl_is_empty, logical(1))
    if (any(empty) && !in_red) {
      stop("jaba_model: an empty index (a whole slice) is only allowed inside ",
        paste0(dsl_reducers, "()", collapse = ", "), " and in the vector/matrix arguments of distributions: ",
        deparse1(e), call. = FALSE)
    }
    rows <- vapply(idx[!empty], \(ix) {
      if (!in_red || !dsl_is_range(ix)) return(dsl_rows(ix, dims))
      dsl_common(vapply(as.list(ix)[-1], dsl_rows, integer(1), dims = dims), e)
    }, integer(1))
    return(dsl_common(rows, e))
  }
  if (dsl_is_range(e)) {
    stop(sprintf(paste0("jaba_model: the range %s gives several values where every row needs one; ",
      "write the name alone (x: one value per row) or an index with one value per row (x[index]). ",
      "Ranges are allowed inside %s and in the vector arguments of distributions"), deparse1(e),
    paste0(dsl_reducers, "()", collapse = ", ")), call. = FALSE)
  }
  if (identical(e[[1]], as.name("("))) return(dsl_rows(e[[2]], dims, in_red))
  if (identical(e[[1]], as.name("c")) && length(e) > 2L) {
    stop("jaba_model: write vectors of numbers in `data`, not inline `c(...)`: ", deparse1(e), call. = FALSE)
  }
  red <- in_red || dsl_is_reducer(e)
  dsl_common(vapply(as.list(e)[-1], dsl_rows, integer(1), dims = dims, in_red = red), e)
}

# Statement with n rows: names of length n get [i], also inside index expressions (a[item] -> a[item[i]]).
# A name inside a reducer (in_red) is the whole vector: w -> w[1:K]
dsl_index <- function(e, dims, n, i, in_red = FALSE) {
  if (in_red && is.name(e)) {
    k <- dims[[as.character(e)]]
    if (length(k) == 1L && k > 1L) return(call("[", e, call(":", 1L, as.integer(k))))
  }
  is_br <- is.call(e) && identical(e[[1]], as.name("["))
  if (is_br && is.name(e[[2]])) {
    d <- dims[[as.character(e[[2]])]]
    for (k in seq_along(e)[-(1:2)]) {
      if (dsl_is_empty(e[[k]]) && length(d) == length(e) - 2L) e[[k]] <- call(":", 1L, as.integer(d[k - 2L]))
    }
  }
  red <- !is_br && (in_red || dsl_is_reducer(e))
  if (n == 1L) {
    if (is.call(e)) for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_index(e[[k]], dims, n, i, red)
    return(e)
  }
  if (is.name(e)) {
    v <- as.character(e)
    k <- dims[[v]] %||% 1L
    if (length(k) == 1L && k == n) return(call("[", e, i))
    if (length(k) == 1L && k == 1L) return(e)
    stop(sprintf("jaba_model: `%s` has length %s where length %d is needed; index it, as in %s[index]", v,
      paste(k, collapse = " x "), n, v), call. = FALSE)
  }
  if (!is.call(e)) return(e)
  if (is_br) {
    for (k in seq_along(e)[-(1:2)]) {
      if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_index(e[[k]], dims, n, i)
    }
    return(e)
  }
  for (k in seq_along(e)[-1]) e[[k]] <- dsl_index(e[[k]], dims, n, i, red)
  e
}

# Note the labels of one axis of a variable: the levels of the factor that indexes it, or the coordinates of coords.
# They become void (NA) when the same axis is indexed by two different sets of labels, and names are then integers.
# The integer codes of a factor follow the order of its levels (alphabetical by default), not necessarily the order of
# appearance in the data, so the levels tell which item a[1] is; the back end uses these labels to call the elements
# a[level]
dsl_note_labels <- function(ctx, v, ax, lv, slot = "axis_labels") {
  cur <- ctx[[slot]][[v]] %||% list()
  key <- as.character(ax)
  old <- cur[[key]]
  cur[[key]] <- if (is.null(old) || identical(old, as.character(lv))) as.character(lv) else NA_character_
  ctx[[slot]][[v]] <- cur
  invisible(NULL)
}

# The labels of each axis of each variable (NULL if there are none). They are used only if their length equals the size
# of that axis and there are no duplicates
dsl_axis_labels <- function(ctx) {
  out <- list()
  vars <- unique(c(names(ctx$axis_labels), names(ctx$dim_names)))
  for (v in vars) {
    d <- ctx$dims[[v]]
    if (is.null(d)) next
    lab <- vector("list", length(d))
    for (a in seq_along(d)) {
      l <- ctx$axis_labels[[v]][[as.character(a)]]
      cn <- ctx$dim_names[[v]]
      if (is.null(l) && !is.null(cn) && length(cn) >= a && !is.null(ctx$coords) && !is.null(ctx$coords[[cn[a]]])) {
        l <- as.character(ctx$coords[[cn[a]]])
      }
      if (is.character(l) && !anyNA(l) && length(l) == d[a] && !anyDuplicated(l)) lab[[a]] <- l
    }
    if (any(!vapply(lab, is.null, logical(1)))) out[[v]] <- lab
  }
  out
}

# The labels of the axes that keep their numbers: those of the index column (jaba_data()) or of coords. Labels that are the
# numbers themselves say nothing. named: the axes whose labels are in the names of the elements
dsl_column_labels <- function(ctx, named) {
  for (r in ctx$coords_read) {
    size <- ctx$dims[[r$var]][r$axis]
    n <- length(ctx$coords[[r$name]])
    if (!r$var %in% names(ctx$orig_data) && length(size) == 1L && !is.na(size) && n != size) {
      stop(sprintf("jaba_graph(): `coords$%s` has %d labels, and `%s` has %d elements%s", r$name, n, r$var, size,
        if (length(ctx$dims[[r$var]]) > 1L) sprintf(" in dimension %d", r$axis) else ""), call. = FALSE)
    }
  }
  out <- lapply(stats::setNames(nm = names(ctx$column_labels)), \(v) {
    d <- ctx$dims[[v]]
    lapply(seq_along(d), \(a) {
      l <- ctx$column_labels[[v]][[as.character(a)]]
      if (length(l) == d[a] && !anyNA(l) && !anyDuplicated(l) && !identical(l, as.character(seq_along(l))) &&
        (length(named[[v]]) < a || is.null(named[[v]][[a]]))) l
    })
  })
  Filter(\(x) !all(vapply(x, is.null, NA)), out)
}

# Align the factor / character data vector at an index with the axis of coords (avoids permutation by an alphabetical
# factor and degeneration of non-numeric indices)
dsl_map_coord_idx <- function(e, ctx) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    dn_v <- ctx$dim_names[[v]]
    idx_list <- as.list(e)[-(1:2)]
    for (ax in seq_along(idx_list)) {
      if (dsl_is_empty(idx_list[[ax]])) next
      ix <- idx_list[[ax]]
      if (is.name(ix)) {
        nm <- as.character(ix)
        if (!is.null(ctx$orig_data) && nm %in% names(ctx$orig_data)) {
          raw_col <- ctx$orig_data[[nm]]
          if (is.factor(raw_col) || is.character(raw_col)) {
            ax_coord <- if (!is.null(dn_v) && length(dn_v) >= ax) dn_v[ax] else NULL
            if (!is.null(ax_coord) && nzchar(ax_coord) && !is.null(ctx$coords) && !is.null(ctx$coords[[ax_coord]])) {
              lvls <- as.character(ctx$coords[[ax_coord]])
              chr <- as.character(raw_col)
              mapped <- match(chr, lvls)
              bad_v <- unique(chr[!is.na(chr) & is.na(mapped)])
              if (length(bad_v) > 0L) {
                stop(sprintf("jaba_model: index `%s` into `%s` contains value(s) not in `coords$%s`: %s",
                  nm, v, ax_coord, paste(utils::head(bad_v, 5L), collapse = ", ")), call. = FALSE)
              }
              if (!is.null(ctx$mapped_coord_of[[nm]]) && !identical(ctx$mapped_coord_of[[nm]], lvls)) {
                stop(sprintf("jaba_model: factor/character index `%s` is used across axes with incompatible `coords` levels", nm),
                  call. = FALSE)
              }
              ctx$mapped_coord_of[[nm]] <- lvls
              ctx$overrides[[nm]] <- as.integer(mapped)
              ctx$env[[nm]] <- as.integer(mapped)
              dsl_note_labels(ctx, v, ax, lvls)
            } else if (is.character(raw_col)) {
              stop(sprintf("jaba_model: character index `%s` into `%s` requires `coords = list(...)` and a named coordinate dimension on `%s`",
                nm, v, v), call. = FALSE)
            } else {
              # A factor, but the target axis has no named coords: store it as integer codes in overrides, so that ir_ref recognizes
              # it as a static numeric index and not as a read of the full vector
              if (is.null(ctx$mapped_coord_of[[nm]])) {
                ctx$overrides[[nm]] <- as.integer(raw_col)
                ctx$env[[nm]] <- as.integer(raw_col)
              }
              dsl_note_labels(ctx, v, ax, levels(raw_col))
            }
          } else {
            # A column of numbers keeps them in the names; its labels go into a column of the tables
            own <- ctx$coords[[nm]] %||% column_labels_of(raw_col)
            if (!is.null(own)) dsl_note_labels(ctx, v, ax, own, "column_labels")
            if (!is.null(ctx$coords[[nm]])) ctx$coords_read <- c(ctx$coords_read, list(list(var = v, axis = ax, name = nm)))
          }
        }
      } else {
        e[[ax + 2L]] <- dsl_map_coord_idx(ix, ctx)
      }
    }
    return(e)
  }
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_map_coord_idx(e[[k]], ctx)
  e
}

# X %*% beta (X is the name of an n × p matrix, beta a vector of length p) -> inprod(X[X_row, ], beta) per row
dsl_matmul <- function(e, ctx) {
  e <- dsl_map_coord_idx(e, ctx)
  if (!is.call(e)) return(e)
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_matmul(e[[k]], ctx)
  if (!identical(e[[1]], as.name("%*%"))) return(e)
  a <- e[[2]]
  d <- if (is.name(a)) ctx$dims[[as.character(a)]]
  if (length(d) != 2L) {
    stop("jaba_model: write a matrix product as X %*% beta with a matrix name X: ", deparse1(e), call. = FALSE)
  }
  rn <- dsl_new_name(ctx, paste0(as.character(a), "_row"))
  ctx$constants[[rn]] <- seq_len(d[1])
  ctx$dims[[rn]] <- as.integer(d[1])
  call("inprod", as.call(list(as.name("["), a, as.name(rn), quote(expr = ))), e[[3]])
}

# Sort the statements by their dependencies (declarative: the order does not change the meaning); a cycle is an error
dsl_order <- function(stmts) {
  nms <- vapply(stmts, `[[`, character(1), "name")
  deps <- lapply(stmts, \(s) {
    parts <- c(list(s$value, s$dim, s$fix, s$tie, s$lower, s$upper), s$args, s$censor, s$method$args)
    if (!is.null(s$mixture)) {
      parts <- c(parts, list(s$mixture$weight), s$mixture$comps)
    }
    v <- unique(unlist(lapply(parts, \(p) if (is.null(p)) character(0) else all.vars(p))))
    setdiff(intersect(v, nms), c(s$name, s$lhs_vars))
  })
  placed <- logical(length(stmts))
  ord <- integer(0)
  while (length(ord) < length(stmts)) {
    ready <- which(!placed & vapply(deps, \(d) all(d %in% nms[placed]), logical(1)))
    if (length(ready) == 0L) {
      stop("jaba_model: these statements depend on each other in a cycle: ", paste(nms[!placed], collapse = ", "),
        call. = FALSE)
    }
    placed[ready[1]] <- TRUE
    ord <- c(ord, ready[1])
  }
  stmts[ord]
}

# Expressions that use data only (rep(1, K), diag(2)): computed first and stored as a constant
dsl_constant <- function(e, ctx, label) {
  if (!all(all.vars(e) %in% ctx$data_names)) return(NULL)
  value <- dsl_eval(e, ctx, label, env = dsl_fold_env(ctx))
  nm <- dsl_new_name(ctx, label)
  ctx$constants[[nm]] <- value
  ctx$dims[[nm]] <- dim(value) %||% length(value)
  as.name(nm)
}

# Vector argument -> list(expr, K): supports a 1D name, a 2D slice v[rows, ] / v[, col], a 3D slice v[item, , group],
# or an expression of data constants
dsl_vec_arg <- function(e, ctx, n, i, label, target_axis = NULL) {
  if (is.call(e) && !identical(e[[1]], as.name("["))) {
    # The data have more than one length (x with one value per row times v with one value per category): cannot be computed
    # once as a whole, because R would recycle
    cn <- if (dsl_has_empty(e) || dsl_mixed_lengths(e, ctx)) NULL else dsl_constant(e, ctx, label)
    if (is.null(cn)) return(dsl_vec_expr(e, ctx, n, i, label, target_axis))
    e <- cn
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, ctx$dims)
    if (length(d) > 1L) stop(sprintf("jaba_model: `%s` is an array; slice one axis, as in %s[rows, ]", v, v), call. = FALSE)
    k_ax <- if (!is.null(ctx$dim_names[[v]])) ctx$dim_names[[v]][1L] else NULL
    return(list(expr = call("[", e, call(":", 1L, as.integer(d))), K = as.integer(d), k_axis = k_ax))
  }
  if (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, ctx$dims)
    idx <- as.list(e)[-(1:2)]
    ranged <- vapply(idx, dsl_is_range, logical(1))
    if (length(idx) != length(d) || (length(d) < 2L && !any(ranged))) {
      stop(sprintf("jaba_model: `%s` has %d dimension(s); cannot slice as %s", v, length(d), deparse1(e)), call. = FALSE)
    }
    empty <- which(vapply(idx, dsl_is_empty, logical(1)) | ranged)
    if (length(empty) != 1L) {
      stop(sprintf("jaba_model: vector slice `%s` must leave exactly one axis empty or give it a range (e.g. %s[rows, ] or %s[item, , group])",
        deparse1(e), v, v), call. = FALSE)
    }
    for (ax in setdiff(seq_along(idx), empty)) {
      rows <- dsl_rows(idx[[ax]], ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: index on axis %d of %s must have length 1 or %d", ax, deparse1(e), n), call. = FALSE)
      }
      e[[ax + 2L]] <- dsl_index(idx[[ax]], ctx$dims, n, i)
    }
    rng <- c(1L, as.integer(d[empty]))
    if (ranged[empty]) {
      ends <- as.list(idx[[empty]])[-1]
      if (!all(unlist(lapply(ends, all.vars)) %in% ctx$data_names)) {
        stop(sprintf("jaba_model: the range in %s must use numbers or `data` only", deparse1(e)), call. = FALSE)
      }
      vals <- lapply(ends, dsl_eval, ctx = ctx, env = dsl_index_env(ctx))
      if (any(lengths(vals) != 1L)) {
        stop(sprintf("jaba_model: the range in %s must be the same in every row", deparse1(e)), call. = FALSE)
      }
      rng <- vapply(vals, as.integer, integer(1))
      if (rng[1] > rng[2]) stop(sprintf("jaba_model: the range in %s runs backwards", deparse1(e)), call. = FALSE)
    }
    e[[empty + 2L]] <- call(":", rng[1], rng[2])
    k_ax <- if (!is.null(ctx$dim_names[[v]]) && length(ctx$dim_names[[v]]) >= empty) ctx$dim_names[[v]][empty] else NULL
    return(list(expr = e, K = rng[2] - rng[1] + 1L, k_axis = k_ax))
  }
  stop(sprintf("jaba_model: write the vector `%s` as a name, a 2D/3D slice (e.g. v[rows, ] or v[item, , group]), or an expression of data only",
    label), call. = FALSE)
}

# Do the elementwise parts have two or more lengths (1 does not count)?
dsl_mixed_lengths <- function(e, ctx) {
  lens <- integer()
  walk <- function(x) {
    if (is.name(x)) {
      d <- ctx$dims[[as.character(x)]]
      if (length(d) == 1L && d > 1L) lens <<- c(lens, as.integer(d))
    } else if (is.call(x) && !identical(x[[1]], as.name("[")) && !dsl_is_reducer(x) &&
      as.character(x[[1]])[1] %in% dsl_elementwise) {
      for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]])) walk(x[[k]])
    }
  }
  walk(e)
  length(unique(lens)) > 1L
}

# The value at which the argument surely gives a finite result and a finite derivative (the branch not chosen is
# computed there)
dsl_safe_at <- c(log = 1, log10 = 1, log2 = 1, log1p = 0, sqrt = 1, exp = 0, expm1 = 0, cosh = 0, sinh = 0, tan = 0,
  logit = .5, qlogis = .5, probit = .5, qnorm = .5, cloglog = .5, acos = 0, asin = 0, atanh = 0, acosh = 2,
  gamma = 1, lgamma = 1, digamma = 1, trigamma = 1, factorial = 1, lfactorial = 1)

# When ifelse(test, yes, no) is rewritten as test * yes + (1 - test) * no and the branch not chosen is Inf or NaN,
# 0 * Inf makes the whole row NaN, and the derivative too. So in that branch the denominators and the arguments x of
# functions like log() are replaced by on * x + off * safe value: x when chosen, a finite result when not chosen
dsl_guard_branch <- function(e, on, off) {
  p <- \(z) call("(", z)
  number <- function(x) {
    while (is.call(x) && as.character(x[[1]])[1] %in% c("(", "-") && length(x) == 2L) x <- x[[2]]
    is.numeric(x)
  }
  guard <- function(x, at) if (number(x)) x else p(call("+", call("*", p(on), p(x)), call("*", p(off), at)))
  walk <- function(x) {
    if (!is.call(x) || identical(x[[1]], as.name("["))) return(x)
    for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]])) x[[k]] <- walk(x[[k]])
    fn <- if (is.name(x[[1]])) as.character(x[[1]]) else ""
    if (fn == "/" && length(x) == 3L) x[[3]] <- guard(x[[3]], 1)
    if (fn %in% c("^", "pow") && length(x) == 3L && !(is.numeric(x[[3]]) && x[[3]] >= 1 && x[[3]] == round(x[[3]]))) {
      x[[2]] <- guard(x[[2]], 1)
      x[[3]] <- guard(x[[3]], 1)
    }
    if (fn %in% names(dsl_safe_at) && length(x) >= 2L) x[[2]] <- guard(x[[2]], dsl_safe_at[[fn]])
    x
  }
  walk(e)
}

# In the translated expression (one vector per row), notations for which R gives only one number:
# - ifelse(one number, vector, vector) returns only the first element: rewritten as test * yes + (1 - test) * no,
#   computed elementwise
# - max() and min() with two arguments are the maximum over all elements: stop
dsl_vec_elementwise <- function(e, label) {
  is_vec <- function(x) {
    if (!is.call(x) || dsl_is_reducer(x)) return(FALSE)
    if (identical(x[[1]], as.name("["))) return(any(vapply(as.list(x)[-(1:2)], dsl_is_range, logical(1))))
    any(vapply(as.list(x)[-1], is_vec, logical(1)))
  }
  walk <- function(x) {
    if (!is.call(x) || identical(x[[1]], as.name("[")) || dsl_is_reducer(x)) return(x)
    for (k in seq_along(x)[-1]) x[[k]] <- walk(x[[k]])
    fn <- if (is.name(x[[1]])) as.character(x[[1]]) else ""
    if (fn %in% c("max", "min") && is_vec(x)) {
      stop(sprintf("jaba_model: `%s()` in the vector `%s` gives one number, not one number per element. Write p%s(...): %s",
        fn, label, fn, deparse1(x)), call. = FALSE)
    }
    if (fn == "ifelse" && is_vec(x)) {
      a <- as.list(match.call(ifelse, x))[-1]
      if (length(a) == 3L && !is_vec(a$test)) {
        p <- \(z) call("(", z)
        # test is a number (0 is false, anything else is true), not a comparison: turn it into 0 or 1 first
        while (is.call(a$test) && identical(a$test[[1]], as.name("("))) a$test <- a$test[[2]]
        is_logic <- is.call(a$test) && as.character(a$test[[1]])[1] %in% c("==", "!=", "<", ">", "<=", ">=", "&", "|", "!")
        if (!is_logic) a$test <- call("!=", p(a$test), 0)
        off <- call("-", 1, p(a$test))
        yes <- dsl_guard_branch(a$yes, a$test, off)
        no <- dsl_guard_branch(a$no, off, a$test)
        return(p(call("+", call("*", p(a$test), p(yes)), call("*", p(off), p(no)))))
      }
    }
    x
  }
  walk(e)
}

# Vector expressions (a[item, ] * theta[person] + c[item, ] or exp(log_s))
dsl_vec_expr <- function(e, ctx, n, i, label, target_axis = NULL) {
  # Scan in advance the names of the empty axes of slices and the coordinates / sources of 1D variables, to separate
  # exactly the category axis [1:K] from the observation axis [i] when N == K
  slice_axes <- character()
  sym_1d <- character()
  scan_e <- function(x) {
    if (dsl_is_reducer(x)) return(invisible(NULL))
    if (is.call(x) && identical(x[[1]], as.name("["))) {
      idx_x <- as.list(x)[-(1:2)]
      emp <- which(vapply(idx_x, \(ix) dsl_is_empty(ix) || dsl_is_range(ix), logical(1)))
      if (length(emp) == 1L && is.name(x[[2]])) {
        vn <- as.character(x[[2]])
        dn_v <- ctx$dim_names[[vn]]
        if (!is.null(dn_v) && length(dn_v) >= emp && nzchar(dn_v[emp])) {
          slice_axes <<- unique(c(slice_axes, dn_v[emp]))
        }
      }
      return(invisible(NULL))
    }
    if (is.name(x)) {
      vn <- as.character(x)
      d <- ctx$dims[[vn]]
      if (!is.null(d) && length(d) == 1L && d != 1L) sym_1d <<- unique(c(sym_1d, vn))
      return(invisible(NULL))
    }
    if (is.call(x)) for (k in seq_along(x)[-1]) scan_e(x[[k]])
  }
  scan_e(e)

  k_axis_hint <- if (length(slice_axes) == 1L) slice_axes[1L] else NULL
  sym_n <- sym_1d[vapply(sym_1d, \(vn) identical(as.integer(ctx$dims[[vn]]), as.integer(n)), logical(1))]
  if (is.null(k_axis_hint) && length(sym_n) > 0L) {
    named_axes <- unique(unlist(lapply(sym_n, \(vn) ctx$dim_names[[vn]]), use.names = FALSE))
    named_axes <- setdiff(named_axes[nzchar(named_axes)], target_axis)
    has_unnamed_data <- any(vapply(sym_n, \(vn) (vn %in% ctx$data_names) && is.null(ctx$dim_names[[vn]]), logical(1)))
    if (length(named_axes) == 1L && (has_unnamed_data || any(!(sym_n %in% ctx$data_names)))) {
      k_axis_hint <- named_axes[1L]
    }
  }
  is_k_vec_sym <- function(vn, d, allow_n_as_k) {
    if (is.null(d) || length(d) != 1L || d == 1L) return(FALSE)
    if (d != n) return(TRUE)
    vn_ax <- if (!is.null(ctx$dim_names[[vn]])) ctx$dim_names[[vn]][1L] else NULL
    if (!is.null(k_axis_hint)) {
      if (!is.null(vn_ax) && identical(vn_ax, k_axis_hint)) return(TRUE)
      if (!is.null(vn_ax) && !identical(vn_ax, k_axis_hint)) return(FALSE)
      if (vn %in% ctx$data_names) return(FALSE)
    }
    if (!allow_n_as_k) return(FALSE)
    # allow_n_as_k fallback (N == K and no slice): if the expression has both model parameters and observed data columns
    # (such as alpha + beta * x), only the model parameters are taken as category vectors [1:K], and the data covariate x
    # stays one value per observation, x[i]
    # Data columns always stay per observation in this fallback: without a hint of a category axis, data of length N are a
    # covariate, not the values of K categories
    # (0.2.0 once took the z of categorical(logit = g0 + z) as z[1:K]: every person got the whole z as logit, a silent
    # wrong result; 2026-12-21)
    !(vn %in% ctx$data_names)
  }

  run_walk <- function(allow_n_as_k = FALSE) {
    K <- integer()
    walk <- function(x) {
      if (is.call(x) && (dsl_is_reducer(x) || (identical(x[[1]], as.name("[")) && !dsl_has_slice(x)))) {
        rows <- dsl_rows(x, ctx$dims)
        if (rows != 1L && rows != n) {
          stop(sprintf("jaba_model: %s in the vector `%s` has %d rows; it must have 1 or %d", deparse1(x), label, rows, n),
            call. = FALSE)
        }
        return(dsl_index(x, ctx$dims, n, i))
      }
      if (is.call(x) && identical(x[[1]], as.name("["))) {
        r <- dsl_vec_arg(x, ctx, n, i, label)
        K <<- c(K, r$K)
        return(r$expr)
      }
      if (is.name(x)) {
        vn <- as.character(x)
        d <- ctx$dims[[vn]]
        if (is_k_vec_sym(vn, d, allow_n_as_k)) {
          K <<- c(K, as.integer(d))
          return(call("[", x, call(":", 1L, as.integer(d))))
        }
        return(dsl_index(x, ctx$dims, n, i))
      }
      if (!is.call(x)) return(x)
      for (k in seq_along(x)[-1]) x[[k]] <- walk(x[[k]])
      x
    }
    list(expr = walk(e), K = K)
  }
  res <- run_walk(allow_n_as_k = FALSE)
  # Names whose length equals both the number of rows and the number of categories: without an axis name or an index it
  # is not clear which one it is, so stop
  if (n > 1L && length(sym_n) > 0L && (length(res$K) == 0L || n %in% res$K)) {
    clear <- vapply(sym_n, \(vn) {
      ax <- ctx$dim_names[[vn]][1L]
      (!is.null(ax) && (!is.null(k_axis_hint) || ax %in% target_axis)) || (!is.null(k_axis_hint) && vn %in% ctx$data_names)
    }, logical(1))
    open <- sym_n[!clear]
    if (length(open) > (length(res$K) == 0L)) {
      stop(sprintf(paste0("jaba_model: in the vector `%s`, %s could be one value per row or one value per category, ",
        "because both numbers are %d. Say which: %s[1:%d] is one value per category; %s[row] with `row = 1:%d` in `data` ",
        "is one value per row: %s"), label, paste0("`", open, "`", collapse = " and "), n, open[1], n, open[1], n, deparse1(e)),
      call. = FALSE)
    }
  }
  if (length(res$K) == 0L && n > 1L) {
    res <- run_walk(allow_n_as_k = TRUE)
  }
  K <- res$K
  if (length(K) == 0L) {
    written <- grep("^c\\(", vapply(dsl_calls(e), deparse1, ""), value = TRUE)
    if (length(written) > 0L) {
      stop(sprintf("jaba_model: put `%s` in `data` under a name, for example k = %s, and write the name in the vector `%s`: %s",
        written[1L], written[1L], label, deparse1(e)), call. = FALSE)
    }
    stop(sprintf(paste0("jaba_model: the vector `%s` needs a slice v[rows, ] or a vector of length K (for ",
      "example k01 * (g0 + g1 * z) with k01 = c(0, 1) in data): %s"), label, deparse1(e)), call. = FALSE)
  }
  if (length(unique(K)) != 1L) {
    stop(sprintf("jaba_model: the slices in the vector `%s` have different lengths (%s)", label, paste(unique(K), collapse = ", ")),
      call. = FALSE)
  }
  list(expr = dsl_vec_elementwise(res$expr, label), K = K[1])
}

dsl_stop_mat <- function(e) {
  stop(sprintf("jaba_model: write the matrix `%s` as one variable: a name such as Phi, a slice such as Phi[, , g], or an expression of data only",
    deparse1(e)), call. = FALSE)
}

# Matrix argument -> list(expr, K): the name of a K × K matrix, a 3D slice M[, , g], or an expression of data only
dsl_mat_arg <- function(e, ctx, label, n = 1L, i = NULL) {
  if (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, ctx$dims)
    idx <- as.list(e)[-(1:2)]
    empty <- which(vapply(idx, dsl_is_empty, logical(1)))
    if (length(d) == 3L && length(idx) == 3L && length(empty) == 2L) {
      if (d[empty[1]] != d[empty[2]]) {
        stop(sprintf("jaba_model: matrix slice `%s` must be square (got %d x %d)",
          deparse1(e), d[empty[1]], d[empty[2]]), call. = FALSE)
      }
      ax <- setdiff(1:3, empty)
      rows <- dsl_rows(idx[[ax]], ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: index on axis %d of %s must have length 1 or %d", ax, deparse1(e), n), call. = FALSE)
      }
      e[[ax + 2L]] <- dsl_index(idx[[ax]], ctx$dims, n, i)
      K <- as.integer(d[empty[1]])
      rng <- call(":", 1L, K)
      e[[empty[1] + 2L]] <- rng
      e[[empty[2] + 2L]] <- rng
      return(list(expr = e, K = K))
    }
  }
  if (is.call(e)) {
    cn <- dsl_constant(e, ctx, label)
    if (is.null(cn)) dsl_stop_mat(e)
    e <- cn
  }
  if (!is.name(e)) dsl_stop_mat(e)
  v <- as.character(e)
  d <- dsl_dims_of(v, ctx$dims)
  if (length(d) != 2L || d[1] != d[2]) stop(sprintf("jaba_model: `%s` must be a square matrix", v), call. = FALSE)
  rng <- call(":", 1L, as.integer(d[1]))
  list(expr = call("[", e, rng, rng), K = as.integer(d[1]))
}

# Translate the arguments of a distribution: scalar arguments get [i] over n rows; vector and matrix arguments as
# above. Returns list(args, K)
dsl_dist_args <- function(s, ctx, n, i, target_axis = NULL) {
  spec <- dsl_dist_table()[[s$dist]]
  out <- list()
  K <- integer()
  for (nm in names(s$args)) {
    e <- s$args[[nm]]
    label <- paste0(s$name, "_", nm)
    if (nm %in% spec$vec || (nm %in% spec$vec_maybe && dsl_has_slice(e))) {
      r <- dsl_vec_arg(e, ctx, n, i, label, target_axis)
      K <- c(K, r$K)
      out[[nm]] <- r$expr
    } else if (nm %in% spec$mat) {
      r <- dsl_mat_arg(e, ctx, label, n = n, i = i)
      K <- c(K, r$K)
      out[[nm]] <- r$expr
    } else {
      rows <- dsl_rows(e, ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: argument %s of %s() for `%s` has length %d; %s", nm, s$dist, s$name, rows,
          if (n == 1L) sprintf("`%s` is one number, so write dim = %d for one value each", s$name, rows) else sprintf("it must have length 1 or %d", n)), call. = FALSE)
      }
      out[[nm]] <- dsl_index(e, ctx$dims, n, i)
    }
  }
  if (length(unique(K)) > 1L) {
    stop(sprintf("jaba_model: the vector and matrix arguments of %s() for `%s` have different sizes (%s)", s$dist, s$name,
      paste(unique(K), collapse = ", ")), call. = FALSE)
  }
  list(args = out, K = if (length(K) > 0L) K[1] else NA_integer_)
}

dsl_loop <- function(stmt, var, n, from = 1L) {
  if (n < from) return(NULL)
  call("for", var, call(":", as.integer(from), as.integer(n)), stmt)
}

# Recursively replace the 1:K of every range slice in the expression (such as s[1:K], exp(log_s[1:K]),
# 2 * s[g[i], 1:K], R[1:K, 1:K]) by the scalar indices reps
dsl_replace_range_slots <- function(expr, reps) {
  if (!is.call(expr) || dsl_is_reducer(expr)) return(expr)
  if (identical(expr[[1]], as.name("["))) {
    out <- expr
    slot <- 0L
    for (k in seq_along(out)[-(1:2)]) {
      if (!dsl_is_empty(out[[k]]) && is.call(out[[k]]) && identical(out[[k]][[1]], as.name(":"))) {
        slot <- slot + 1L
        out[[k]] <- reps[[slot]]
      } else if (!dsl_is_empty(out[[k]])) {
        out[[k]] <- dsl_replace_range_slots(out[[k]], reps)
      }
    }
    return(out)
  }
  out <- expr
  for (k in seq_along(out)[-1]) {
    if (!dsl_is_empty(out[[k]])) out[[k]] <- dsl_replace_range_slots(out[[k]], reps)
  }
  out
}

# Broadcasting along named or unnamed axes for 2D / 3D (supports dim = c(person = N, item = J) even if N == J, and
# stops on axis names that do not match)
dsl_broadcast_arg <- function(e, target_name, target_dims, target_dnames, idx_vars, ctx, tmp_env) {
  bc <- function(x) {
    if (is.name(x) && !is.null(ctx$dims[[as.character(x)]])) {
      v <- as.character(x)
      d <- as.integer(ctx$dims[[v]])
      dn <- ctx$dim_names[[v]]
      if (length(d) == 1L && d == 1L) return(x)

      matched_axes <- NULL
      # Named axes come first: when both sides have named axes, match strictly by axis name (this resolves the ambiguity even
      # if the dimensions have the same length; axis names that do not match are an error at once)
      if (!is.null(target_dnames) && !is.null(dn)) {
        if (anyDuplicated(dn) || anyDuplicated(target_dnames)) {
          stop(sprintf("jaba_model: duplicate axis names are not allowed in named broadcasting (`%s` -> `%s`)",
            v, target_name), call. = FALSE)
        }
        pos <- match(dn, target_dnames)
        if (anyNA(pos)) {
          bad_ax <- dn[which(is.na(pos))[1L]]
          stop(sprintf(
            "jaba_model: axis `%s` of `%s` does not match axes (%s) of `%s`",
            bad_ax, v, paste(target_dnames, collapse = ", "), target_name
          ), call. = FALSE)
        }
        if (any(target_dims[pos] != d)) {
          stop(sprintf(
            "jaba_model: axis lengths of `%s` (%s) do not match `%s` (%s)",
            v, paste(d, collapse = " x "), target_name, paste(target_dims[pos], collapse = " x ")
          ), call. = FALSE)
        }
        matched_axes <- pos
      } else if (identical(d, as.integer(target_dims))) {
        matched_axes <- seq_along(target_dims)
      } else if (length(d) == 1L) {
        hits <- which(target_dims == d)
        if (length(hits) > 1L) {
          stop(sprintf(
            "jaba_model: `%s` has length %d, matching multiple axes of `%s` (%s); index it or use named dimensions (`coords`)",
            v, d, target_name, paste(target_dims, collapse = " x ")
          ), call. = FALSE)
        }
        if (length(hits) == 1L) matched_axes <- hits
      } else if (length(d) < length(target_dims)) {
        stop(sprintf(
          "jaba_model: cannot implicitly broadcast %dD `%s` (%s) into %dD `%s` (%s) without named dimensions (`coords`)",
          length(d), v, paste(d, collapse = " x "), length(target_dims), target_name, paste(target_dims, collapse = " x ")
        ), call. = FALSE)
      }

      if (is.null(matched_axes)) return(x)
      to <- as.call(c(list(as.name("["), x), idx_vars[matched_axes]))
      nm <- paste0(".bc", length(tmp_env$map) + 1L)
      tmp_env$map[[nm]] <- to
      ctx$dims[[nm]] <- 1L
      return(as.name(nm))
    }
    # A name inside a reducer is the whole vector and is not matched to one axis
    if (!is.call(x) || identical(x[[1]], as.name("[")) || dsl_is_reducer(x)) return(x)
    for (m in seq_along(x)[-1]) {
      if (!dsl_is_empty(x[[m]])) x[[m]] <- bc(x[[m]])
    }
    x
  }
  bc(e)
}

# First-order discrete Markov chain (LTA / HMM): markov(init = pi0, trans = P, dim = T or c(N, T))
dsl_markov <- function(s, ctx, dim, iv) {
  if (s$kind == "obs") {
    stop(sprintf("jaba_model: markov() is for latent discrete state chains; `%s` is in `data`", s$name), call. = FALSE)
  }
  if (!is.null(s$method) && !s$method$name %in% c("enumerate", "latent")) {
    stop(sprintf("jaba_model: markov() for `%s` only supports `|> enumerate()` or `|> latent()`, not `|> %s()`",
      s$name, s$method$name), call. = FALSE)
  }
  if (is.null(dim) || !(length(dim) %in% c(1L, 2L))) {
    stop(sprintf("jaba_model: markov() for `%s` needs dim = T (1D chain) or dim = c(N, T) (panel chain)", s$name),
      call. = FALSE)
  }
  n_units <- if (length(dim) == 2L) as.integer(dim[1L]) else 1L
  n_time <- as.integer(dim[length(dim)])
  if (n_time < 2L) {
    stop(sprintf("jaba_model: markov() for `%s` needs at least 2 time points (got %d)", s$name, n_time), call. = FALSE)
  }

  # init: a vector of length K (shared) or an N × K matrix (an initial distribution per unit)
  init_e <- s$args$init
  if (is.call(init_e) && !identical(init_e[[1]], as.name("["))) {
    cn <- dsl_constant(init_e, ctx, paste0(s$name, "_init"))
    if (!is.null(cn)) init_e <- cn
  }
  if (!is.name(init_e)) {
    stop(sprintf("jaba_model: markov() `init` for `%s` must be a vector/matrix name or data expression", s$name), call. = FALSE)
  }
  init_d <- dsl_dims_of(as.character(init_e), ctx$dims)
  if (length(init_d) == 1L) {
    K <- as.integer(init_d[1L])
    init_ref <- call("[", init_e, call(":", 1L, K))
  } else if (length(init_d) == 2L && length(dim) == 2L && init_d[1L] == n_units) {
    K <- as.integer(init_d[2L])
    init_ref <- call("[", init_e, iv$i, call(":", 1L, K))
  } else {
    stop(sprintf("jaba_model: markov() `init` for `%s` has incompatible dimensions (%s)", s$name,
      paste(init_d, collapse = " x ")), call. = FALSE)
  }
  if (K < 2L) stop(sprintf("jaba_model: markov() for `%s` needs at least 2 states (got %d)", s$name, K), call. = FALSE)

  # trans: K × K (time-homogeneous), (T - 1) × K × K (such as dirichlet(alpha, dim = c(T - 1, K))) or K × K × (T - 1)
  trans_e <- s$args$trans
  if (is.call(trans_e) && !identical(trans_e[[1]], as.name("["))) {
    cn <- dsl_constant(trans_e, ctx, paste0(s$name, "_trans"))
    if (!is.null(cn)) trans_e <- cn
  }
  if (!is.name(trans_e)) {
    stop(sprintf("jaba_model: markov() `trans` for `%s` must be a matrix/array name or data expression", s$name), call. = FALSE)
  }
  trans_nm <- as.character(trans_e)
  trans_d <- dsl_dims_of(trans_nm, ctx$dims)
  trans_mode <- "static"
  if (length(trans_d) == 2L && trans_d[1L] == K && trans_d[2L] == K) {
    trans_mode <- "static"
  } else if (length(trans_d) == 3L && trans_d[1L] == n_time - 1L && trans_d[2L] == K && trans_d[3L] == K &&
      (n_time - 1L != K)) {
    trans_mode <- "time_first"
  } else if (length(trans_d) == 3L && trans_d[1L] == K && trans_d[2L] == K && trans_d[3L] == n_time - 1L &&
      (n_time - 1L != K)) {
    trans_mode <- "time_last"
  } else if (length(trans_d) == 3L && all(trans_d == K) && (n_time - 1L == K)) {
    # Disambiguate the cube [K, K, K]: by ctx$simplex_vars, by axis names (dim_names / dimnames), or by the axis along which
    # the static row sums are 1
    dn_tr <- ctx$dim_names[[trans_nm]]
    if (is.null(dn_tr) && exists(trans_nm, envir = ctx$env, inherits = FALSE)) {
      dn_tr <- names(dimnames(get(trans_nm, envir = ctx$env, inherits = FALSE)))
    }
    time_kw <- c("time", "step", "t", "wave", "occ", "period")
    z_time_nm <- if (!is.null(ctx$dim_names[[s$name]]) && length(ctx$dim_names[[s$name]]) == 2L) ctx$dim_names[[s$name]][2L] else NULL
    if (trans_nm %in% ctx$simplex_vars) {
      trans_mode <- "time_first"
    } else if (!is.null(dn_tr) && length(dn_tr) == 3L &&
               (tolower(dn_tr[1L]) %in% time_kw || (!is.null(z_time_nm) && identical(dn_tr[1L], z_time_nm))) &&
               !(tolower(dn_tr[3L]) %in% time_kw)) {
      trans_mode <- "time_first"
    } else if (!is.null(dn_tr) && length(dn_tr) == 3L &&
               (tolower(dn_tr[3L]) %in% time_kw || (!is.null(z_time_nm) && identical(dn_tr[3L], z_time_nm))) &&
               !(tolower(dn_tr[1L]) %in% time_kw)) {
      trans_mode <- "time_last"
    } else if (exists(trans_nm, envir = ctx$env, inherits = FALSE) &&
               is.numeric(val_tr <- get(trans_nm, envir = ctx$env, inherits = FALSE)) &&
               length(dim(val_tr)) == 3L) {
      ok_tf <- max(abs(apply(val_tr, c(1L, 2L), sum) - 1)) < 1e-6
      ok_tl <- max(abs(apply(val_tr, c(1L, 3L), sum) - 1)) < 1e-6
      if (ok_tf && !ok_tl) {
        trans_mode <- "time_first"
      } else if (ok_tl && !ok_tf) {
        trans_mode <- "time_last"
      } else {
        stop(sprintf("jaba_model: 3D markov() `trans` `%s` has ambiguous cube shape %d x %d x %d (T - 1 == K); name its axes via dimnames/coords (e.g. step, from, to) or declare via dirichlet(..., dim = c(T - 1, K))",
          trans_nm, K, K, K), call. = FALSE)
      }
    } else {
      trans_mode <- "time_first"
    }
  } else {
    stop(sprintf("jaba_model: markov() `trans` for `%s` must be %d x %d, %d x %d x %d, or %d x %d x %d, got %s",
      s$name, K, K, n_time - 1L, K, K, K, K, n_time - 1L, paste(trans_d, collapse = " x ")), call. = FALSE)
  }

  x <- as.name(s$name)
  i <- iv$i
  t <- iv$t
  rng <- call(":", 1L, K)
  mk_tr_prob <- function(prev) {
    if (trans_mode == "static") return(call("[", trans_e, prev, rng))
    if (trans_mode == "time_first") return(call("[", trans_e, call("-", t, 1L), prev, rng))
    call("[", trans_e, prev, rng, call("-", t, 1L))
  }
  if (length(dim) == 1L) {
    first <- call("~", call("[", x, 1L), call("dcat", prob = init_ref))
    prev <- call("[", x, call("-", t, 1L))
    step <- call("~", call("[", x, t), call("dcat", prob = mk_tr_prob(prev)))
    ctx$dims[[s$name]] <- n_time
    return(list(first, dsl_loop(step, t, n_time, from = 2L)))
  }
  # 2D panel Markov chain: z[i, 1] and z[i, t]
  first <- dsl_loop(call("~", call("[", x, i, 1L), call("dcat", prob = init_ref)), i, n_units)
  prev <- call("[", x, i, call("-", t, 1L))
  step <- dsl_loop(dsl_loop(call("~", call("[", x, i, t), call("dcat", prob = mk_tr_prob(prev))), t, n_time, from = 2L), i, n_units)
  ctx$dims[[s$name]] <- c(n_units, n_time)
  list(first, step)
}

# One distribution statement (unknown or observed) -> list of IR statements; also notes the shape of the left-hand side
dsl_dist_stmt <- function(s, ctx, iv) {
  spec <- dsl_dist_table()[[s$dist]]
  out_type <- spec$out %||% "scalar"
  i <- iv$i
  j <- iv$j
  k <- iv$k
  x <- as.name(s$name)

  if (s$kind == "obs") {
    dim <- ctx$dims[[s$name]]
    dnames <- ctx$dim_names[[s$name]]
    if (out_type == "scalar" && !is.null(s$dim) && length(dim) == 1L) {
      dm <- dsl_eval_dim(s$dim, ctx, s$name)
      if (!identical(as.integer(dm$dims), as.integer(dim))) {
        stop(sprintf("jaba_model: `%s` has length %d in `data`, but `dim` says %s", s$name, dim, paste(dm$dims, collapse = " x ")),
          call. = FALSE)
      }
      if (!is.null(dnames) && !is.null(dm$dim_names) && !identical(dnames, dm$dim_names)) {
        stop(sprintf("jaba_model: the axis of `%s` is `%s` in `data`, but `dim` says `%s`", s$name, dnames, dm$dim_names), call. = FALSE)
      }
      dnames <- dm$dim_names %||% dnames
    }
  } else {
    dm <- dsl_eval_dim(s$dim, ctx, s$name)
    dim <- dm$dims
    dnames <- dm$dim_names
  }
  if (!is.null(dim) && (anyNA(dim) || any(dim < 1L) || length(dim) > 3L)) {
    stop(sprintf("jaba_model: dim of `%s` must be 1, 2, or 3 positive integers", s$name), call. = FALSE)
  }
  if (out_type == "corr") {
    res <- dsl_lkj(s, ctx, dim)
    if (!is.null(dnames) && length(dnames) == 1L) ctx$dim_names[[s$name]] <- paste0(dnames, c("_row", "_col"))
    return(res)
  }
  if (out_type == "markov") {
    res <- dsl_markov(s, ctx, dim, iv)
    if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
    return(res)
  }
  if (out_type == "scalar") {
    if (length(dim) %in% c(2L, 3L)) {
      if (s$kind == "obs") stop(sprintf("jaba_model: observed `%s` must be a vector for %s()", s$name, s$dist), call. = FALSE)
      idx_vars <- list(i, j, k)[seq_along(dim)]
      tmp_env <- new.env(parent = emptyenv())
      tmp_env$map <- list()
      by_axis <- function(e) dsl_broadcast_arg(e, target_name = s$name, target_dims = dim, target_dnames = dnames,
        idx_vars = idx_vars, ctx = ctx, tmp_env = tmp_env)
      s$args <- lapply(s$args, by_axis)
      for (b in c("lower", "upper")) if (!is.null(s[[b]])) {
        s[[b]] <- by_axis(s[[b]])
        dsl_check_bound(s, b, dim, ctx)
      }
      da <- dsl_dist_args(s, ctx, 1L, i)
      rhs <- do.call(substitute, list(dsl_truncate(spec$ir(da$args), s, ctx, 1L, i), tmp_env$map))
      for (nm in names(tmp_env$map)) ctx$dims[[nm]] <- NULL
      stmt <- call("~", as.call(c(list(as.name("["), x), idx_vars)), rhs)
      ctx$dims[[s$name]] <- dim
      if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
      out_stmt <- stmt
      for (ax in rev(seq_along(dim))) out_stmt <- dsl_loop(out_stmt, idx_vars[[ax]], dim[ax])
      return(list(out_stmt))
    }
    n <- dim %||% 1L
    da <- dsl_dist_args(s, ctx, n, i, target_axis = dnames[1L])
    ax <- dnames[1L]
    for (a in c(s$args[setdiff(names(s$args), c(spec$vec, spec$mat))], list(s$lower, s$upper))) {
      if (!is.null(a)) ax <- dsl_row_axis(a, ctx, n, s$name, ax)
    }
    lhs <- if (n == 1L && s$kind == "unknown") x else call("[", x, i)
    stmt <- call("~", lhs, dsl_truncate(spec$ir(da$args), s, ctx, n, i))
    ctx$dims[[s$name]] <- n
    if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
    return(list(if (n == 1L && s$kind == "unknown") stmt else dsl_loop(stmt, i, n)))
  }
  if (out_type == "vector") {
    # multi_normal(mu, sd = s, corr = R): builds the covariance matrix
    extra_stmts <- list()
    # Supports batched 2D vector priors (such as P ~ dirichlet(alpha, dim = c(T - 1, K)) -> 3D (T-1, K, K))
    if (s$kind == "unknown" && length(dim) == 2L) {
      if (identical(s$dist, "dirichlet")) ctx$simplex_vars <- c(ctx$simplex_vars, s$name)
      da <- dsl_dist_args(s, ctx, 1L, i)
      K <- da$K
      if (identical(s$dist, "multi_normal") && !is.null(da$args$sd)) {
        cv <- dsl_cov_stmts(s, da, 1L, i, ctx)
        extra_stmts <- cv$code
        da$args <- cv$args
      }
      rng <- call(":", 1L, K)
      stmt <- call("~", call("[", x, i, j, rng), spec$ir(da$args))
      ctx$dims[[s$name]] <- c(dim[1L], dim[2L], K)
      if (!is.null(dnames)) ctx$dim_names[[s$name]] <- c(dnames, paste0(s$name, "_dim"))
      return(c(extra_stmts, list(dsl_loop(dsl_loop(stmt, j, dim[2L]), i, dim[1L]))))
    }
    n <- if (s$kind == "obs") (if (length(dim) == 2L) dim[1L] else 1L) else (dim %||% 1L)
    if (length(n) != 1L) stop(sprintf("jaba_model: dim of `%s` must be 1 or 2 positive integers", s$name), call. = FALSE)
    if (identical(s$dist, "dirichlet")) ctx$simplex_vars <- c(ctx$simplex_vars, s$name)
    da <- dsl_dist_args(s, ctx, n, i)
    K <- da$K
    if (s$kind == "obs" && utils::tail(dim, 1L) != K) {
      stop(sprintf("jaba_model: `%s` has %d columns but %s() has dimension %d", s$name, utils::tail(dim, 1L), s$dist, K),
        call. = FALSE)
    }
    if (identical(s$dist, "multi_normal") && !is.null(da$args$sd)) {
      cv <- dsl_cov_stmts(s, da, n, i, ctx)
      extra_stmts <- cv$code
      da$args <- cv$args
    }
    rng <- call(":", 1L, K)
    lhs <- if (n == 1L) call("[", x, rng) else call("[", x, i, rng)
    stmt <- call("~", lhs, spec$ir(da$args))
    ctx$dims[[s$name]] <- if (n == 1L) K else c(n, K)
    if (!is.null(dnames) && n > 1L) ctx$dim_names[[s$name]] <- c(dnames[1L], paste0(s$name, "_dim"))
    return(c(extra_stmts, list(if (n == 1L) stmt else dsl_loop(stmt, i, n))))
  }
  if (out_type == "matrix") {
    if (s$kind == "obs") stop(sprintf("jaba_model: %s() is a prior; `%s` is in `data`", s$dist, s$name), call. = FALSE)
    if (!is.null(s$dim)) dsl_stop_matrices(s)
    nu <- if (endsWith(s$dist, "wishart")) s$args$nu %||% s$args[[1L]]
    if (is.name(nu) && length(dsl_dims_of(as.character(nu), ctx$dims)) > 1L) {
      stop(sprintf("jaba_model: `%s` ~ %s(nu, Sigma): first the degrees of freedom, one number, then the scale matrix", s$name, s$dist), call. = FALSE)
    }
    da <- dsl_dist_args(s, ctx, 1L, i)
    rng <- call(":", 1L, da$K)
    ctx$dims[[s$name]] <- c(da$K, da$K)
    return(list(call("~", call("[", x, rng, rng), spec$ir(da$args))))
  }
  # series: the first time point, then for (t in 2:T) given the previous one
  if (length(dim) != 1L) stop(sprintf("jaba_model: %s() needs dim = the length of the series", s$dist), call. = FALSE)
  # Without the rows that are missing, t and t - 1 would no longer be neighbours
  if (s$kind == "obs" && anyNA(ctx$orig_data[[s$name]])) {
    stop(sprintf(paste0("jaba_model: `%s` has missing values, and %s() needs every time point. Write the series as a parameter and the ",
      "data around it, with t = 1:%d in `data`:\n  e ~ %s, dim = %d)\n  %s ~ normal(e[t], sigma) |> manifest()"), s$name, s$dist, dim,
      sub("\\)$", "", deparse1(as.call(c(as.name(s$dist), unname(s$args))))), dim, s$name), call. = FALSE)
  }
  da <- dsl_dist_args(s, ctx, 1L, i)
  t <- iv$t
  first <- call("~", call("[", x, 1L), spec$ir$first(da$args))
  step <- call("~", call("[", x, t), spec$ir$step(da$args, call("[", x, call("-", t, 1L))))
  ctx$dims[[s$name]] <- dim
  if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
  Filter(Negate(is.null), list(first, dsl_loop(step, t, dim, from = 2L)))
}

# ---- Are the cutpoints of an ordinal response increasing? ------------------------------------
# info: n (number of rows), sliced (does the expression have a slice), ctx, data, axis (the axis of ordered()
# variables), unknown (the statements of unknown variables), determ (the expressions of deterministic variables)

# All calls in an expression, the outer ones first
dsl_calls <- function(e) {
  if (!is.call(e)) return(list())
  c(list(e), unlist(lapply(as.list(e)[-1L], \(x) if (!dsl_is_empty(x)) dsl_calls(x)), recursive = FALSE))
}

# Does the expression written in cutpoints hold a whole vector (a slice, a range, a vector without an index)?
dsl_cut_is_vec <- function(e, info) {
  # If there is a slice, a name whose length equals the number of rows is one number per row
  if (is.name(e)) {
    n <- prod(info$ctx$dims[[as.character(e)]] %||% 1L)
    return(n > 1L && !(info$sliced && n == info$n))
  }
  if (!is.call(e) || dsl_is_reducer(e)) return(FALSE)
  if (identical(e[[1]], as.name("["))) return(dsl_has_slice(e))
  if (identical(e[[1]], as.name(":")) || identical(e[[1]], as.name("c"))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_cut_is_vec(x, info), logical(1)))
}

# The sign of an expression: 1 surely positive, -1 surely negative, 0 cannot tell
dsl_cut_sign <- function(e, info) {
  if (is.numeric(e)) return(if (length(e) == 1L && !is.na(e)) sign(e) else 0)
  v <- if (is.name(e)) as.character(e) else if (is.call(e) && identical(e[[1]], as.name("["))) as.character(e[[2]])
  if (!is.null(v)) {
    if (!is.null(info$data[[v]])) {
      x <- info$data[[v]]
      if (!is.numeric(x) || length(x) == 0L) return(0)
      return(if (all(x > 0, na.rm = TRUE)) 1 else if (all(x < 0, na.rm = TRUE)) -1 else 0)
    }
    if (!is.null(info$determ[[v]])) return(dsl_cut_sign(info$determ[[v]], info))
    s <- info$unknown[[v]]
    if (is.null(s)) return(0)
    num <- \(x) if (is.null(x)) NA else tryCatch(range(as.numeric(eval(x, info$ctx$env))), error = \(err) NA)
    # The range of the distribution itself (the lower end of half_t() is 0), with lower, upper and the two ends of uniform()
    lo <- c(dist_range(s$dist)[1L], num(s$lower), if (identical(s$dist, "uniform")) num(s$args$lower))
    hi <- c(dist_range(s$dist)[2L], num(s$upper), if (identical(s$dist, "uniform")) num(s$args$upper))
    return(if (isTRUE(any(lo >= 0, na.rm = TRUE))) 1 else if (isTRUE(any(hi <= 0, na.rm = TRUE))) -1 else 0)
  }
  if (!is.call(e) || !is.name(e[[1]])) return(0)
  f <- as.character(e[[1]])
  a <- as.list(e)[-1]
  sgn <- \(x) dsl_cut_sign(x, info)
  same <- \(xs) {
    k <- unique(vapply(xs, sgn, numeric(1)))
    if (length(k) == 1L) k else 0
  }
  if (f == "(") return(sgn(a[[1]]))
  if (f %in% c("exp", "ilogit", "plogis", "phi", "pnorm", "cosh", "sqrt", "abs")) return(1)
  if (f == "-" && length(a) == 1L) return(-sgn(a[[1]]))
  if (f == "-") return(if (sgn(a[[1]]) * sgn(a[[2]]) == -1) sgn(a[[1]]) else 0)
  if (f %in% c("*", "/")) return(sgn(a[[1]]) * sgn(a[[2]]))
  if (f == "^") return(if (sgn(a[[1]]) == 1 || is.numeric(a[[2]]) && a[[2]] %% 2 == 0) 1 else 0)
  if (f == "ifelse") return(same(a[2:3]))
  if (f %in% c("+", "min", "max", "pmin", "pmax", "sum", "prod", "mean") && !any(nzchar(names(a) %||% ""))) {
    k <- same(a)
    return(if (f == "prod" && k < 0) 0 else k)
  }
  0
}

# The direction of a cutpoint expression: "const" (one number per row), "inc" (strictly increasing), "dec", or
# list(why, e) with the reason why it cannot be seen
dsl_cut_dir <- function(e, info) {
  if (!dsl_cut_is_vec(e, info)) return("const")
  bad <- \(why, e, ...) list(why = why, e = e, ...)
  go <- \(x) dsl_cut_dir(x, info)
  turn <- c(const = "const", inc = "dec", dec = "inc")
  if (is.name(e) || identical(e[[1]], as.name("["))) {
    v <- as.character(if (is.name(e)) e else e[[2]])
    idx <- if (is.name(e)) list(quote(expr = )) else as.list(e)[-(1:2)]
    along <- which(vapply(idx, \(x) dsl_is_empty(x) || dsl_is_range(x), logical(1)))
    if (length(along) != 1L) return(bad("shape", e))
    # The range 1:3 increases, 3:1 decreases
    way <- 1
    if (!dsl_is_empty(idx[[along]])) {
      r <- tryCatch(eval(idx[[along]], info$ctx$env), error = \(err) NULL)
      if (length(r) > 1L) way <- sign(r[2] - r[1])
    }
    if (!is.null(info$data[[v]])) {
      x <- info$data[[v]]
      M <- if (is.null(dim(x))) matrix(x, 1) else {
        o <- c(setdiff(seq_along(dim(x)), along), along)
        matrix(aperm(x, o), ncol = dim(x)[along])
      }
      d <- if (ncol(M) > 1L) M[, -1, drop = FALSE] - M[, -ncol(M), drop = FALSE] else matrix(1)
      return(if (all(way * d > 0, na.rm = TRUE)) "inc" else if (all(way * d < 0, na.rm = TRUE)) "dec" else bad("data", e, var = v))
    }
    ax <- info$axis[[v]]
    if (is.null(ax)) return(bad("free", e, var = v))
    if (along != ax) return(bad("axis", e, var = v, along = along, axis = ax))
    return(if (way > 0) "inc" else "dec")
  }
  f <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
  a <- as.list(e)[-1]
  if (f == "(") return(go(a[[1]]))
  if (f == "-" && length(a) == 1L) {
    d <- go(a[[1]])
    return(if (is.list(d)) d else turn[[d]])
  }
  if (f %in% c("exp", "log1p", "expm1", "ilogit", "plogis", "phi", "pnorm", "atan", "tanh", "sinh", "asinh") && length(a) == 1L ||
    f %in% c("log", "sqrt", "logit", "qlogis", "probit", "qnorm") && length(a) == 1L && dsl_cut_sign(a[[1]], info) == 1) {
    return(go(a[[1]]))
  }
  if (f %in% c("+", "-")) {
    d <- lapply(a, go)
    miss <- Filter(is.list, d)
    if (length(miss) > 0L) return(miss[[1]])
    if (f == "-") d[[2]] <- turn[[d[[2]]]]
    d <- setdiff(unlist(d), "const")
    return(if (length(d) == 1L) d else bad("other", e))
  }
  if (f == "*" || f == "/") {
    vec <- vapply(a, dsl_cut_is_vec, logical(1), info = info)
    if (all(vec) || f == "/" && vec[2]) return(bad("other", e))
    d <- go(a[[which(vec)]])
    if (is.list(d)) return(d)
    k <- dsl_cut_sign(a[[which(!vec)]], info)
    if (k == 0) return(bad("sign", a[[which(!vec)]]))
    return(if (k > 0) d else turn[[d]])
  }
  if (f == "ifelse" && length(a) == 3L && !dsl_cut_is_vec(a[[1]], info)) {
    d <- lapply(a[2:3], go)
    miss <- Filter(is.list, d)
    if (length(miss) > 0L) return(miss[[1]])
    if (identical(d[[1]], d[[2]])) return(d[[1]])
  }
  bad("other", e)
}

# Cutpoints added up term by term (c1 + gap[1] * c(0, 1, 1) + gap[2] * c(0, 0, 1)): does each step become larger?
# No term may become smaller; NULL when this cannot be seen
dsl_cut_steps <- function(e, info) {
  if (!dsl_cut_is_vec(e, info)) return(FALSE)
  go <- \(x) dsl_cut_steps(x, info)
  f <- if (is.call(e) && is.name(e[[1]])) as.character(e[[1]]) else ""
  a <- if (is.call(e)) as.list(e)[-1]
  if (f == "(") return(go(a[[1]]))
  if (f == "+" && length(a) == 2L) {
    x <- lapply(a, go)
    n <- max(lengths(x))
    return(if (any(lengths(x) == 0L) || !all(lengths(x) %in% c(1L, n))) NULL else rep_len(x[[1]], n) | rep_len(x[[2]], n))
  }
  if (f == "-" && length(a) == 2L && !dsl_cut_is_vec(a[[2]], info)) return(go(a[[1]]))
  if (f == "*") {
    vec <- vapply(a, dsl_cut_is_vec, logical(1), info = info)
    return(if (sum(vec) == 1L && dsl_cut_sign(a[[which(!vec)]], info) == 1) go(a[[which(vec)]]))
  }
  x <- if (is.name(e)) info$data[[as.character(e)]] else if (f == "c" && length(all.vars(e)) == 0L) tryCatch(eval(e, baseenv()), error = \(err) NULL)
  if (is.numeric(x) && is.null(dim(x)) && length(x) > 1L && !anyNA(x)) return(if (all(diff(x) >= 0)) diff(x) > 0)
  if (identical(dsl_cut_dir(e, info), "inc")) TRUE
}

# Stop when the cutpoints cannot be seen to increase, and say which part it is and what to change it to
dsl_check_cuts <- function(cp, dist, info) {
  # When there is no slice, but another vector whose length is not the number of rows (a single set of cutpoints), a name
  # whose length equals the number of rows is also one number per row
  len <- vapply(all.vars(cp), \(v) prod(info$ctx$dims[[v]] %||% 1L), 1)
  info$sliced <- info$sliced || any(len > 1L & len != info$n)
  d <- dsl_cut_dir(cp, info)
  if (is.list(d) && isTRUE(all(dsl_cut_steps(cp, info) %||% FALSE))) return(invisible())
  # A single cutpoint (two categories) need not increase; a wrong length is checked during translation
  if (identical(d, "inc") || identical(d, "const")) return(invisible())
  txt <- deparse1(cp)
  hint <- ". To skip this check, use strict = FALSE in dsl_translate(), or options(jaba.graph.strict = FALSE)"
  why <- if (is.list(d)) d$why else "dec"
  unknown <- if (is.list(d) && !is.null(d$var)) !is.null(info$unknown[[d$var]]) else FALSE
  msg <- if (why == "free" && unknown) {
    sprintf("cutpoints `%s` in %s() must be constrained with `|> ordered()`: write `%s ~ %s(...) |> ordered()`",
      txt, dist, d$var, info$unknown[[d$var]]$dist)
  } else if (why == "axis") {
    sprintf("cutpoints `%s` in %s() slices axis %d, but `%s` is ordered along axis %d", txt, dist, d$along, d$var, d$axis)
  } else if (why == "sign") {
    v <- intersect(all.vars(d$e), c(names(info$unknown), names(info$data)))
    v <- if (length(v) > 0L) v[1] else deparse1(d$e)
    sprintf(paste0("cutpoints `%s` in %s() increase only if `%s` is positive, and it can be negative. ",
      if (is.null(info$unknown[[v]])) "Give `%s` positive values" else
        "Give `%s` a prior on positive values, like lognormal() or half_normal(), or lower = 0"), txt, dist, deparse1(d$e), v)
  } else if (why == "data") {
    sprintf("cutpoints `%s` in %s() must increase, but the values of `%s` in `data` do not increase", txt, dist, d$var)
  } else if (why == "dec") {
    sprintf("cutpoints `%s` in %s() decrease from the first to the last; they must increase. Change the sign", txt, dist)
  } else {
    sprintf(paste0("cannot see that cutpoints `%s` in %s() increase%s. Write them as one ordered() variable, plus or minus ",
      "one value per row, or times one positive value per row"), txt, dist,
      if (is.list(d) && !identical(d$e, cp)) sprintf(" (because of `%s`)", deparse1(d$e)) else "")
  }
  stop("jaba_model (strict): ", msg, hint, call. = FALSE)
}

# Resolve the ordered axis (a number or the character name of a dimension; 3D must give axis = explicitly)
dsl_resolve_ordered_axis <- function(ord_spec, dims, dnames, name, ctx) {
  nd <- length(dims)
  raw <- ord_spec$axis
  if (is.null(raw)) {
    if (nd == 1L) {
      ax <- 1L
    } else if (nd == 2L) {
      ax <- 2L
    } else {
      stop(sprintf("jaba_model: ordered() on %dD `%s` requires explicit `axis =` (e.g. `|> ordered(axis = 2)`)",
        nd, name), call. = FALSE)
    }
  } else {
    val <- dsl_eval(raw, ctx, paste0("ordered(axis =) of `", name, "`"))
    if (is.character(val) && length(val) == 1L) {
      if (is.null(dnames) || !val %in% dnames) {
        stop(sprintf("jaba_model: ordered(axis = \"%s\") for `%s` does not match its named axes (%s)",
          val, name, if (is.null(dnames)) "none" else paste(dnames, collapse = ", ")), call. = FALSE)
      }
      ax <- match(val, dnames)
    } else if (is.numeric(val) && length(val) == 1L && !is.na(val) && val == floor(val)) {
      ax <- as.integer(val)
    } else {
      stop(sprintf("jaba_model: ordered(axis =) for `%s` must be an integer axis or axis name", name), call. = FALSE)
    }
  }
  if (ax < 1L || ax > nd) {
    stop(sprintf("jaba_model: ordered(axis = %d) is out of range for %dD `%s`", ax, nd, name), call. = FALSE)
  }
  if (dims[ax] < 2L) {
    stop(sprintf("jaba_model: ordered(axis = %d) for `%s` needs length >= 2 (got %d)", ax, name, dims[ax]), call. = FALSE)
  }
  ax
}

# Lowering of tie(): creates a single free parameter <name>_free[1:M] (the prior counts once per constraint group) +
# the deterministic map <name>[...] <- ...
# Can be combined freely with fix() and ordered(); supports 1D / 2D / 3D parameters with a scalar distribution
dsl_tie_stmt <- function(s, ctx, iv) {
  spec <- dsl_dist_table()[[s$dist]]
  if (!is.null(spec$out)) {
    stop(sprintf("jaba_model: tie() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
  }
  dm <- dsl_eval_dim(s$dim, ctx, s$name)
  dims <- dm$dims %||% 1L
  dnames <- dm$dim_names
  if (anyNA(dims) || any(dims < 1L) || length(dims) > 3L) {
    stop(sprintf("jaba_model: dim of `%s` must be 1, 2, or 3 positive integers", s$name), call. = FALSE)
  }
  n_el <- prod(dims)

  tie_raw <- dsl_eval(s$tie, ctx, paste0("tie() of `", s$name, "`"))
  if (!is.null(dim(tie_raw)) && !identical(as.integer(dim(tie_raw)), as.integer(dims))) {
    stop(sprintf("jaba_model: tie() for `%s` has dimensions %s, expected %s",
      s$name, paste(dim(tie_raw), collapse = " x "), paste(dims, collapse = " x ")), call. = FALSE)
  }
  if (length(tie_raw) == 1L) tie_raw <- rep(tie_raw, n_el)
  if (length(tie_raw) != n_el) {
    stop(sprintf("jaba_model: tie() for `%s` needs %d labels (got %d)", s$name, n_el, length(tie_raw)), call. = FALSE)
  }
  tie_vec <- as.vector(tie_raw)

  fix_vec <- rep(NA_real_, n_el)
  has_fix <- !is.null(s$fix)
  if (has_fix) {
    fix_vec <- dsl_fix_values(s, dims, ctx)
  }
  is_fixed <- !is.na(fix_vec)

  # Check: the same non-NA label cannot be on both a fixed slot and a free slot
  if (has_fix && any(is_fixed) && any(!is_fixed)) {
    fix_lbls <- unique(as.character(tie_vec[is_fixed & !is.na(tie_vec)]))
    free_lbls <- unique(as.character(tie_vec[!is_fixed & !is.na(tie_vec)]))
    clash <- intersect(fix_lbls, free_lbls)
    if (length(clash) > 0L) {
      stop(sprintf("jaba_model: tie() label `%s` on `%s` mixes fixed and free elements; keep fixed slots separate",
        clash[1L], s$name), call. = FALSE)
    }
  }

  # Assign the unique free parameter indices 1..M in the order of first appearance
  free_idx <- rep(NA_integer_, n_el)
  keys <- character(0)
  for (pos in seq_len(n_el)) {
    if (is_fixed[pos]) next
    lbl <- tie_vec[pos]
    key <- if (is.na(lbl)) paste0("F:", pos) else paste0("T:", as.character(lbl))
    m <- match(key, keys)
    if (is.na(m)) {
      keys <- c(keys, key)
      m <- length(keys)
    }
    free_idx[pos] <- m
  }
  M <- length(keys)
  # Prior parameters and truncation bounds must be scalars (one free parameter shares a single prior)
  for (anm in names(s$args)) {
    r <- dsl_rows(s$args[[anm]], ctx$dims)
    if (r != 1L) {
      stop(sprintf("jaba_model: prior argument `%s` of tied parameter `%s` must be scalar (length 1)", anm, s$name),
        call. = FALSE)
    }
  }
  for (bnm in c("lower", "upper")) {
    if (!is.null(s[[bnm]]) && dsl_rows(s[[bnm]], ctx$dims) != 1L) {
      stop(sprintf("jaba_model: `%s` bound of tied parameter `%s` must be scalar (length 1)", bnm, s$name),
        call. = FALSE)
    }
  }

  free_name <- dsl_new_name(ctx, paste0(s$name, "_free"))
  s_free <- s
  s_free$name <- free_name
  da <- dsl_dist_args(s_free, ctx, M, iv$i)
  free_sym <- as.name(free_name)
  prior_rhs <- dsl_truncate(spec$ir(da$args), s_free, ctx, M, iv$i)
  prior_code <- if (M == 1L) {
    list(call("~", free_sym, prior_rhs))
  } else if (M > 1L) {
    list(dsl_loop(call("~", call("[", free_sym, iv$i), prior_rhs), iv$i, M))
  }
  dsl_check_fix(s$name, fix_vec, dims, call("~", free_sym, prior_rhs), s$dist, ctx)
  if (M > 0L) ctx$dims[[free_name]] <- M
  # as_data = TRUE: fixed values are taken as observed values of the same prior. One label is one value and counts once
  data_name <- NULL
  if (any(is_fixed) && s$as_data) {
    once <- dsl_held_once(s$name, fix_vec, tie_vec)
    copy <- dsl_held_data(call("~", free_sym, prior_rhs), s$name, fix_vec[once], once, dims, character(), ctx, iv)
    data_name <- copy$name
    prior_code <- c(prior_code, list(copy$code))
  }

  # Validate that the strictly increasing blocks of ordered() + tie() map to free_name
  ord_entry <- NULL
  ord_ax <- NULL
  if (!is.null(s$ordered)) {
    ord_ax <- dsl_resolve_ordered_axis(s$ordered, dims, dnames, s$name, ctx)
    raw_blks <- ordered_blocks(dims, axis = ord_ax)
    mapped_blks <- list()
    seen_keys <- character()
    used_elems <- integer()
    for (blk in raw_blks) {
      if (all(is_fixed[blk])) {
        if (any(diff(fix_vec[blk]) <= 0)) {
          stop(sprintf("jaba_model: fixed ordered() anchor slice on `%s` must be strictly ascending", s$name),
            call. = FALSE)
        }
        next
      }
      if (any(is_fixed[blk])) {
        stop(sprintf("jaba_model: `%s` cannot partially fix an ordered() slice; fix the whole slice or none of it", s$name),
          call. = FALSE)
      }
      fids <- free_idx[blk]
      if (anyDuplicated(fids)) {
        stop(sprintf("jaba_model: tie() on `%s` equates elements within the same ordered() slice", s$name), call. = FALSE)
      }
      bkey <- paste(fids, collapse = ",")
      if (!bkey %in% seen_keys) {
        if (any(fids %in% used_elems)) {
          stop(sprintf("jaba_model: tie() on `%s` partially overlaps two ordered() slices", s$name), call. = FALSE)
        }
        seen_keys <- c(seen_keys, bkey)
        used_elems <- c(used_elems, fids)
        mapped_blks[[length(mapped_blks) + 1L]] <- as.integer(fids)
      }
    }
    if (M > 0L) ord_entry <- list(free_var = free_name, axis = ord_ax, blocks = mapped_blks, source = s$name)
  }

  # Deterministic rebuild of <name>: without fixed values, a single loop per dimension; with fixed values, split into two
  # declarations with static indices, fixed and free (O(1) decls)
  x <- as.name(s$name)
  det_stmts <- list()
  if (!any(is_fixed)) {
    idx_name <- dsl_new_name(ctx, paste0(s$name, "_tie_idx"))
    idx_arr <- if (length(dims) == 1L) as.integer(free_idx) else array(as.integer(free_idx), dim = dims)
    ctx$constants[[idx_name]] <- idx_arr
    ctx$dims[[idx_name]] <- dims
    idx_vars <- list(iv$i, iv$j, iv$k)[seq_along(dims)]
    lhs_el <- as.call(c(list(as.name("["), x), idx_vars))
    rhs_el <- if (M == 1L) free_sym else call("[", free_sym, as.call(c(list(as.name("["), as.name(idx_name)), idx_vars)))
    st <- call("<-", lhs_el, rhs_el)
    for (ax in rev(seq_along(dims))) st <- dsl_loop(st, idx_vars[[ax]], dims[ax])
    det_stmts <- list(st)
  } else {
    free_pos <- which(!is_fixed)
    det_stmts <- list(dsl_fixed_values_stmt(s$name, fix_vec, dims, ctx, iv))
    if (length(free_pos) > 0L) {
      lhs_u <- as.call(c(list(as.name("["), x), dsl_pos_index(s$name, "free", free_pos, dims, ctx, iv$i)))
      if (length(free_pos) == 1L) {
        rhs_u <- if (M == 1L) free_sym else call("[", free_sym, as.integer(free_idx[free_pos]))
        det_stmts <- c(det_stmts, list(call("<-", lhs_u, rhs_u)))
      } else {
        fm_name <- dsl_new_name(ctx, paste0(s$name, "_free_map"))
        ctx$constants[[fm_name]] <- as.integer(free_idx[free_pos])
        ctx$dims[[fm_name]] <- length(free_pos)
        rhs_u <- if (M == 1L) free_sym else call("[", free_sym, call("[", as.name(fm_name), iv$i))
        det_stmts <- c(det_stmts, list(dsl_loop(call("<-", lhs_u, rhs_u), iv$i, length(free_pos))))
      }
    }
  }

  ctx$dims[[s$name]] <- dims
  if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
  map_arr <- if (length(dims) == 1L) factor(free_idx) else array(free_idx, dim = dims)
  fix_arr <- if (!has_fix) NULL else if (length(dims) == 1L) fix_vec else array(fix_vec, dim = dims)

  list(
    code = c(prior_code, det_stmts),
    free_var = if (M > 0L) free_name,
    data_var = data_name,
    n_free = M,
    map = map_arr,
    fixed = fix_arr,
    ordered_entry = ord_entry,
    ordered_axis = ord_ax
  )
}

dsl_new_name <- function(ctx, v) {
  while (v %in% ctx$taken) v <- paste0(v, "_")
  ctx$taken <- c(ctx$taken, v)
  v
}

# A matrix argument written out with unknowns, matrix(c(1, rho, rho, 1), 2, 2): becomes a computed matrix, one statement for each element.
# Returns list(name = the argument, code = these statements); any other argument is returned as it is
dsl_written_matrix <- function(e, ctx, label) {
  if (!is.call(e) || !identical(e[[1L]], quote(matrix)) || all(all.vars(e) %in% ctx$data_names)) return(list(name = e))
  m <- as.list(match.call(matrix, e))[-1L]
  size <- lapply(m[setdiff(names(m), "data")], dsl_eval, ctx = ctx)
  cells <- if (is.call(m$data) && identical(m$data[[1L]], quote(c))) as.list(m$data)[-1L] else list()
  K <- as.integer(size$nrow %||% size$ncol %||% 0)
  if (length(cells) != K^2 || K < 2L || (size$ncol %||% K) != K || any(vapply(cells, dsl_rows, 1L, dims = ctx$dims) != 1L)) {
    stop(sprintf("jaba_model: `%s` is a square matrix with every element written out, one number each, such as matrix(c(1, rho, rho, 1), 2, 2); got %s",
      label, deparse1(e)), call. = FALSE)
  }
  v <- dsl_new_name(ctx, label)
  at <- matrix(seq_len(K^2), K, K, byrow = isTRUE(size$byrow))
  ctx$dims[[v]] <- c(K, K)
  code <- lapply(seq_len(K^2), \(k) call("<-", call("[", as.name(v), row(at)[k], col(at)[k]), dsl_index(cells[[at[k]]], ctx$dims, 1L, quote(i))))
  list(name = as.name(v), code = code)
}

# multi_normal(sd =, corr =): first write the covariance matrix <name>_cov[r, c] <- sd[r] * sd[c] * corr[r, c]; one
# for each row when sd or corr varies with row i. Returns list(args = the arguments with cov in their place, code =
# these statements)
dsl_cov_stmts <- function(s, da, n, i, ctx) {
  K <- da$K
  sig_name <- dsl_new_name(ctx, paste0(s$name, "_cov"))
  row_varies <- n > 1L && as.character(i) %in% c(all.vars(da$args$sd), all.vars(da$args$corr))
  at <- \(r, cc) as.call(c(list(as.name("["), as.name(sig_name)), if (row_varies) list(i), list(r, cc)))
  code <- list()
  for (r in seq_len(K)) {
    for (cc in seq_len(K)) {
      sd_r <- dsl_replace_range_slots(da$args$sd, list(r))
      sd_c <- dsl_replace_range_slots(da$args$sd, list(cc))
      cr_rc <- dsl_replace_range_slots(da$args$corr, list(r, cc))
      code <- c(code, list(call("<-", at(r, cc), call("*", call("*", sd_r, sd_c), cr_rc))))
    }
  }
  ctx$dims[[sig_name]] <- c(if (row_varies) n, K, K)
  da$args$cov <- at(call(":", 1L, K), call(":", 1L, K))
  da$args$sd <- NULL
  da$args$corr <- NULL
  list(args = da$args, code = if (row_varies) lapply(code, \(cs) dsl_loop(cs, i, n)) else code)
}

# lkj_corr(eta, dim = K): builds the lower triangular Cholesky factor L from canonical partial correlations (CPC), and
# R = L L'
dsl_lkj <- function(s, ctx, dim) {
  if (s$kind != "obs" && length(dim) > 1L) dsl_stop_matrices(s)
  if (s$kind == "obs") stop(sprintf("jaba_model: lkj_corr() is for a parameter; `%s` is in `data`", s$name), call. = FALSE)
  if (length(dim) != 1L || dim < 2L) stop(sprintf("jaba_model: lkj_corr() needs dim = K (K >= 2) for `%s`", s$name), call. = FALSE)
  K <- as.integer(dim)
  eta <- dsl_eval(s$args$eta, ctx, paste0("eta of `", s$name, "`"))
  u <- as.name(dsl_new_name(ctx, paste0(s$name, "_cpc")))
  L <- as.name(dsl_new_name(ctx, paste0(s$name, "_L")))
  b_name <- dsl_new_name(ctx, paste0(s$name, "_shape"))
  m_var <- as.name(dsl_new_name(ctx, "m"))
  R <- as.name(s$name)
  pairs <- which(lower.tri(diag(K)), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  M <- nrow(pairs)
  ctx$constants[[b_name]] <- eta + (K - 1 - pairs[, 2]) / 2
  ctx$dims[[b_name]] <- M
  b <- call("[", as.name(b_name), m_var)
  out <- list(call("for", m_var, call(":", 1L, M), call("~", call("[", u, m_var), call("dbeta", shape1 = b, shape2 = b))))
  el <- function(r, c) call("[", L, r, c)
  sumsq <- function(r, upto) Reduce(\(a, b) call("+", a, b), lapply(seq_len(upto), \(m) call("^", el(r, m), 2L)))
  for (r in seq_len(K)) {
    for (c in seq_len(K)) {
      val <- if (c > r) {
        0
      } else if (r == 1L) {
        1
      } else if (c == r) {
        call("sqrt", call("-", 1, sumsq(r, r - 1L)))
      } else {
        z <- call("-", call("*", 2, call("[", u, which(pairs[, 1] == r & pairs[, 2] == c))), 1)
        if (c == 1L) z else call("*", z, call("sqrt", call("-", 1, sumsq(r, c - 1L))))
      }
      out <- c(out, list(call("<-", el(r, c), val)))
    }
  }
  for (r in seq_len(K)) {
    for (c in seq_len(K)) {
      val <- if (r == c) 1 else Reduce(\(a, b) call("+", a, b), lapply(seq_len(min(r, c)), \(m) call("*", el(r, m), el(c, m))))
      out <- c(out, list(call("<-", call("[", R, r, c), val)))
    }
  }
  ctx$dims[[s$name]] <- c(K, K)
  out
}

# censor(): values on or beyond a limit become NA, and y_cens[i] ~ dinterval(y[i], y_limits[i, 1:2]) is added
dsl_censor <- function(s, ctx, iv, y) {
  if (!is.null(dsl_dist_table()[[s$dist]]$out) || !is.null(dim(y))) {
    stop(sprintf("jaba_model: censor() is for univariate distributions and vector data (`%s`)", s$name), call. = FALSE)
  }
  if (anyNA(y)) stop(sprintf("jaba_model: censor(): `%s` has missing values; drop those rows (long format)", s$name), call. = FALSE)
  n <- length(y)
  lim <- function(b, inf) {
    if (is.null(b)) return(rep(inf, n))
    v <- dsl_eval(b, ctx, paste0("censor() limit of `", s$name, "`"))
    if (!is.numeric(v) || !length(v) %in% c(1L, n)) {
      stop(sprintf("jaba_model: censor() limits of `%s` must be numbers of length 1 or %d", s$name, n), call. = FALSE)
    }
    rep_len(v, n)
  }
  lo <- lim(s$censor$lower, -Inf)
  hi <- lim(s$censor$upper, Inf)
  if (any(lo >= hi)) stop(sprintf("jaba_model: censor() for `%s`: lower must be below upper", s$name), call. = FALSE)
  code <- ifelse(y <= lo, 0, ifelse(y >= hi, 2, 1))
  y_new <- y
  y_new[!is.na(code) & code != 1] <- NA
  c_name <- dsl_new_name(ctx, paste0(s$name, "_cens"))
  l_name <- dsl_new_name(ctx, paste0(s$name, "_limits"))
  ctx$constants[[l_name]] <- cbind(lo, hi, deparse.level = 0)
  i <- iv$i
  stmt <- call("~", call("[", as.name(c_name), i), call("dinterval", t = call("[", as.name(s$name), i),
    c = call("[", as.name(l_name), i, call(":", 1L, 2L))))
  list(code = list(dsl_loop(stmt, i, n)), data = stats::setNames(list(y_new, code), c(s$name, c_name)))
}

# Check and normalize the coords argument
dsl_validate_coords <- function(coords) {
  if (is.null(coords)) return(NULL)
  if (!is.list(coords) || length(coords) == 0L) {
    stop("jaba_model: `coords` must be a non-empty named list of coordinate vectors (e.g. list(person = 1:N, item = 1:J))",
      call. = FALSE)
  }
  nm <- names(coords) %||% rep("", length(coords))
  if (any(nm == "") || anyDuplicated(nm)) {
    stop("jaba_model: every entry of `coords` must have a unique non-empty name", call. = FALSE)
  }
  for (cn in nm) {
    v <- coords[[cn]]
    if (length(v) < 1L) {
      stop(sprintf("jaba_model: coords$%s must have length >= 1", cn), call. = FALSE)
    }
    if (anyNA(v)) {
      stop(sprintf("jaba_model: coords$%s must not contain NA values", cn), call. = FALSE)
    }
    if (anyDuplicated(v)) {
      stop(sprintf("jaba_model: coords$%s must have unique coordinate labels", cn), call. = FALSE)
    }
    if (is.numeric(v) && length(v) == 1L && !is.na(v) && v > 1) {
      stop(sprintf("jaba_model: coords$%s has length 1 (value %s); pass coordinate labels such as 1:%s or seq_len(%s)",
        cn, as.character(v), as.character(v), as.character(v)), call. = FALSE)
    }
  }
  coords
}

# The names that a statement reads
dsl_stmt_vars <- function(s) {
  c(all.vars(s$value), unlist(lapply(s$args, all.vars)),
    if (!is.null(s$mixture)) c(all.vars(s$mixture$weight), unlist(lapply(s$mixture$comps, all.vars))))
}

# Missing values of mixture() and loglik(): rows that are missing as a whole do not count (obs is NA). For variables
# that no other statement reads, NA becomes 0 (fill), so that later steps do not think that there are still missing
# values without a model
dsl_ll_rows <- function(s, n, data, stmts, what) {
  out <- list(obs = numeric(n), fill = list())
  if (length(s$lhs_vars) == 0L) return(out)
  gone <- vapply(s$lhs_vars, \(v) {
    x <- data[[v]]
    if (length(dim(x)) < 2L) return(if (length(x) == n) as.vector(is.na(x)) else rep(FALSE, n))
    if (nrow(x) == n) apply(is.na(x), 1L, any) else rep(FALSE, n)
  }, logical(n))
  gone <- rowSums(matrix(gone, n))
  if (any(gone > 0 & gone < length(s$lhs_vars))) {
    stop(sprintf("jaba_model: multi-outcome %s() target c(%s) has partly missing rows; all outcomes on a row must be jointly observed or jointly missing",
      what, paste(s$lhs_vars, collapse = ", ")), call. = FALSE)
  }
  if (!any(gone > 0)) return(out)
  out$obs[gone > 0] <- NA_real_
  read <- unique(unlist(lapply(stmts, \(st) if (!identical(st$name, s$name)) dsl_stmt_vars(st))))
  out$fill <- lapply(data[setdiff(s$lhs_vars, read)], \(x) replace(x, is.na(x), 0))
  out
}

#' Translate the embedded DSL syntax to IR statements
#'
#' @param model A `jaba_dsl` object from [jaba_model()].
#' @param data Named list of data and constants.
#' @param coords Optional named list of coordinate vectors (PyMC-style), e.g.
#'   `list(person = 1:100, item = paste0("I", 1:10))`.
#' @param inference Optional named list overriding latent-variable inference
#'   strategies without editing the model blueprint (see [dsl_set_inference()]).
#' @param strict Logical; default `getOption("jaba.graph.strict", TRUE)`. When
#'   `TRUE`, enforces one-obvious-way DSL rules: explicit `|> manifest()`,
#'   closed lexical scope (`data` + `coords` only), canonical R link functions
#'   (`plogis`/`pnorm`/`qlogis`/`qnorm`), `|> ordered()` on free cutpoints of
#'   `ordered_logistic()`/`ordered_probit()`, and no `integrate()` or bare
#'   `mixture()`/`loglik()`. Set `strict = FALSE` for legacy compatibility.
#' @return A list containing `code`, `latent`, `rules`, `constants`, `held`,
#'   `tie`, `ordered`, `coords`, `dim_names`, `labels`, and `data`. `rules` has
#'   the integration method of each latent variable with its settings. `held`
#'   has one entry for every variable with fixed elements (see the help page);
#'   the fixed elements are constants of `code`.
#' @export
dsl_translate <- function(model, data, coords = NULL, inference = NULL,
                          strict = getOption("jaba.graph.strict", TRUE)) {
  if (!inherits(model, "jaba_dsl")) {
    stop("jaba_model: dsl_translate() requires a `jaba_dsl` object from jaba_model()", call. = FALSE)
  }
  coords <- dsl_validate_coords(coords)
  body <- model$expr
  if (!is.call(body) || !identical(body[[1]], as.name("{"))) stop("jaba_model: write the model as a { ... } block", call. = FALSE)
  if (length(body) < 2L) stop("jaba_model: the model has no statements", call. = FALSE)

  stmts <- lapply(as.list(body)[-1], dsl_statement, strict = strict)
  ll_idx <- 0L
  for (si in seq_along(stmts)) {
    if (isTRUE(stmts[[si]]$standalone_ll)) {
      ll_idx <- ll_idx + 1L
      stmts[[si]]$name <- paste0(".jaba_ll_", ll_idx)
    }
  }
  defined <- vapply(stmts, `[[`, character(1), "name")
  dup <- unique(defined[duplicated(defined)])
  if (length(dup) > 0L) stop("jaba_model: defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)

  # Merge model$inference with the override inference of the caller, and check that the variable names exist among the
  # stochastic declarations
  eff_inf <- model$inference %||% list()
  if (!is.null(inference)) {
    if (!is.list(inference)) stop("jaba_model: `inference` must be a named list", call. = FALSE)
    inm <- names(inference) %||% rep("", length(inference))
    if (length(inference) > 0L && (any(inm == "") || anyDuplicated(inm))) {
      stop("jaba_model: `inference` entries must have unique variable names", call. = FALSE)
    }
    for (v in inm) eff_inf[[v]] <- dsl_parse_inference_spec(inference[[v]], v)
  }
  if (length(eff_inf) > 0L) {
    stoch_nms <- defined[vapply(stmts, \(s) s$kind == "stoch" && !isTRUE(s$standalone_ll), logical(1))]
    bad_inf <- setdiff(names(eff_inf), stoch_nms)
    if (length(bad_inf) > 0L) {
      stop(sprintf("jaba_model: `inference` names unknown or non-stochastic variable(s): %s",
        paste(bad_inf, collapse = ", ")), call. = FALSE)
    }
    for (si in seq_along(stmts)) {
      nm <- stmts[[si]]$name
      if (nm %in% names(eff_inf)) {
        ov <- eff_inf[[nm]]
        if (isTRUE(ov$clear)) {
          stmts[[si]]$method <- NULL
        } else {
          if (dsl_has(stmts[[si]], c("fix", "tie", "ordered", "censor"))) {
            stop(sprintf("jaba_model: cannot apply inference strategy `%s` to `%s` with fix/tie/ordered/censor",
              ov$name, nm), call. = FALSE)
          }
          stmts[[si]]$method <- ov
        }
      }
    }
  }

  stmts <- dsl_order(stmts)
  defined <- vapply(stmts, `[[`, character(1), "name")

  # Loop variables: must not repeat any name (supports 3D: i, j, k and the series t)
  taken <- c(all.names(body), names(data))
  free <- Filter(\(v) !v %in% taken, c("i", "j", "k", "t", "l", paste0("i", 1:100)))
  iv <- list(i = as.name(free[1]), j = as.name(free[2]), k = as.name(free[3]), t = as.name(free[4]))

  ctx <- new.env(parent = emptyenv())
  ctx$strict <- isTRUE(strict)
  ctx$coords <- coords
  ctx$orig_data <- data
  ctx$mapped_coord_of <- list()
  ctx$axis_labels <- list()
  ctx$column_labels <- list()
  ctx$coords_read <- list()
  ctx$overrides <- list()
  ctx$dims <- lapply(data, \(x) as.integer(dim(x) %||% length(x)))
  ctx$dim_names <- list()
  for (dv in names(data)) {
    dn <- names(dimnames(data[[dv]]))
    if (!is.null(dn) && all(nzchar(dn))) {
      ctx$dim_names[[dv]] <- dn
    } else if (!is.null(attr(data[[dv]], "dim_names", exact = TRUE))) {
      ctx$dim_names[[dv]] <- attr(data[[dv]], "dim_names", exact = TRUE)
    }
  }
  # Closed lexical scope (strict = TRUE reads only data and baseenv; strict = FALSE keeps the old model$env)
  ctx$env <- list2env(data, parent = if (isTRUE(strict)) baseenv() else model$env)
  ctx$fun_env <- model$env
  ctx$stoch_names <- defined
  ctx$determ_names <- defined[vapply(stmts, \(s) identical(s$kind, "determ"), logical(1))]
  ctx$row_axis <- list()
  ctx$cont_roots <- list()
  ctx$data_names <- names(data)
  ctx$simplex_vars <- character()
  ctx$taken <- c(taken, unlist(lapply(iv, as.character)))
  ctx$constants <- list()

  out <- list()
  latent <- list()
  opts <- list()
  held <- list()
  ties <- list()
  ordered_out <- list()
  unknown_stmts <- list()
  determ_values <- list()
  ordered_axis_map <- list()
  stoch_unknown_declared <- character()
  overrides <- list()

  for (s in stmts) {
    if (s$kind == "stoch") {
      if (isTRUE(s$standalone_ll)) {
        # Check of observed for mixture() / loglik() with several outcomes or one
        if (length(s$lhs_vars) > 0L) {
          miss_lhs <- setdiff(s$lhs_vars, names(data))
          if (length(miss_lhs) > 0L) {
            stop(sprintf("jaba_model: observed target(s) %s not found in `data`",
              paste(miss_lhs, collapse = ", ")), call. = FALSE)
          }
          if (isTRUE(strict) && !isTRUE(s$observed)) {
            stop(sprintf(
              "jaba_model (strict): observed %s statement for `%s` must use `|> manifest()` (or use strict = FALSE in dsl_translate())",
              if (!is.null(s$mixture)) "mixture()" else "loglik()", paste(s$lhs_vars, collapse = ", ")
            ), call. = FALSE)
          }
        }
        s$kind <- "obs"
      } else {
        in_data <- !is.null(data[[s$name]])
        if (isTRUE(s$observed)) {
          if (!in_data) {
            stop(sprintf("jaba_model: `%s` is marked as observed (`|> manifest()`) but is not in `data`", s$name), call. = FALSE)
          }
        } else if (isTRUE(strict) && in_data) {
          part_latent <- anyNA(data[[s$name]]) && !is.null(s$method)
          if (!part_latent) {
            stop(sprintf(
              "jaba_model (strict): `%s` is in `data`; mark observed statements explicitly with `|> manifest()` (or use strict = FALSE in dsl_translate())",
              s$name
            ), call. = FALSE)
          }
        }
        s$kind <- if (in_data) "obs" else "unknown"
      }
    }

    for (nm in intersect(names(s$args), dsl_dist_table()[[s$dist]]$mat)) {
      m <- dsl_written_matrix(s$args[[nm]], ctx, paste0(s$name, "_", nm))
      s$args[[nm]] <- m$name
      out <- c(out, m$code)
    }
    if (!is.null(s$value)) s$value <- dsl_matmul(s$value, ctx)
    if (!is.null(s$args)) s$args <- lapply(s$args, dsl_matmul, ctx = ctx)
    if (!is.null(s$mixture)) {
      s$mixture$weight <- dsl_matmul(s$mixture$weight, ctx)
      s$mixture$comps <- lapply(s$mixture$comps, dsl_matmul, ctx = ctx)
    }

    s <- dsl_check_stmt(s, ctx)
    # The continuous unknowns and the quantities computed from them (used by the check of rounding)
    if (s$kind == "determ") {
      roots <- unique(unlist(ctx$cont_roots[intersect(all.vars(s$value), names(ctx$cont_roots))]))
      if (length(roots) > 0L) ctx$cont_roots[[s$name]] <- roots
    } else if (!isTRUE(s$standalone_ll) && (s$kind == "unknown" || !is.null(s$method)) && !dist_is_discrete(s$dist)) {
      ctx$cont_roots[[s$name]] <- s$name
    }

    # Lower a mixture() with any number K of components to log_mix (2 components, scalar weight) or log_mix_k
    # (K >= 2, vector of weights)
    if (!is.null(s$mixture)) {
      comp_lps <- s$mixture$comps
      K_mix <- length(comp_lps)
      n_ll <- dsl_common(vapply(comp_lps, dsl_rows, integer(1), dims = ctx$dims), comp_lps[[1L]])
      comp_idx <- lapply(comp_lps, dsl_index, dims = ctx$dims, n = n_ll, i = iv$i)
      w_expr <- s$mixture$weight
      is_const_vec_k <- FALSE
      if (is.call(w_expr) && !identical(w_expr[[1]], as.name("[")) && !dsl_has_empty(w_expr)) {
        cn_w <- dsl_constant(w_expr, ctx, paste0(s$name, "_w"))
        if (!is.null(cn_w)) {
          w_expr <- cn_w
          wd_c <- ctx$dims[[as.character(cn_w)]]
          if (length(wd_c) == 1L && wd_c == K_mix) is_const_vec_k <- TRUE
        }
      }

      # Decide whether the weight is a scalar / per-row probability p (only if K == 2 and it is not a simplex vector) or a
      # simplex vector of length K, w[1:K] / w[i, 1:K]
      use_scalar_2 <- FALSE
      if (K_mix == 2L && !is_const_vec_k && !dsl_has_empty(w_expr)) {
        w_is_vec_k <- dsl_has_slice(w_expr)
        if (is.name(w_expr)) {
          wnm <- as.character(w_expr)
          wd <- ctx$dims[[wnm]]
          if (wnm %in% ctx$simplex_vars) w_is_vec_k <- TRUE
          if (!w_is_vec_k && length(wd) == 1L && wd == 2L && n_ll == 2L) {
            stop(sprintf(paste0("jaba_model: the mixture() weight `%s` has length 2, which is both the number of rows and ",
              "the number of components; write %s[1:2] for one weight per component, or %s[row] with `row = 1:2` in `data` for one per row"),
            wnm, wnm, wnm), call. = FALSE)
          }
          if (!is.null(wd) && length(wd) == 1L && wd == 2L && n_ll != 2L) w_is_vec_k <- TRUE
        }
        if (!w_is_vec_k) {
          w_rows <- tryCatch(dsl_rows(w_expr, ctx$dims), error = function(e) NA_integer_)
          if (!is.na(w_rows) && (w_rows == 1L || w_rows == n_ll)) use_scalar_2 <- TRUE
        }
      }
      if (use_scalar_2) {
        w_idx <- dsl_index(w_expr, ctx$dims, n_ll, iv$i)
        ll_call <- call("log_mix", w_idx, comp_idx[[1L]], comp_idx[[2L]])
      } else {
        rw <- dsl_vec_arg(w_expr, ctx, n_ll, iv$i, paste0(s$name, "_w"))
        if (rw$K != K_mix) {
          stop(sprintf("jaba_model: mixture() weight has length %d, but %d components were provided", rw$K, K_mix),
            call. = FALSE)
        }
        ll_call <- as.call(c(list(as.name("log_mix_k"), rw$expr), comp_idx))
      }
      ll_rows <- dsl_ll_rows(s, n_ll, data, stmts, "mixture")
      overrides[names(ll_rows$fill)] <- ll_rows$fill
      ll_obs_vec <- ll_rows$obs
      overrides[[s$name]] <- ll_obs_vec
      ctx$dims[[s$name]] <- as.integer(n_ll)
      stmt_ll <- call("~", call("[", as.name(s$name), iv$i), call("dloglik", ll = ll_call))
      out <- c(out, list(dsl_loop(stmt_ll, iv$i, n_ll)))
      next
    }

    if (identical(s$dist, "loglik")) {
      if (isTRUE(s$standalone_ll)) {
        if (length(s$lhs_vars) > 0L) {
          ll_vars <- all.vars(s$args$ll)
          unused_lhs <- setdiff(s$lhs_vars, ll_vars)
          if (length(unused_lhs) > 0L) {
            stop(sprintf("jaba_model: LHS variable(s) %s are not used in loglik() expression",
              paste(unused_lhs, collapse = ", ")), call. = FALSE)
          }
        }
        n_ll <- dsl_rows(s$args$ll, ctx$dims)
        ll_rows <- dsl_ll_rows(s, n_ll, data, stmts, "loglik")
        overrides[names(ll_rows$fill)] <- ll_rows$fill
        ll_obs_vec <- ll_rows$obs
        overrides[[s$name]] <- ll_obs_vec
        ctx$dims[[s$name]] <- as.integer(n_ll)
        s$kind <- "obs"
      } else {
        if (s$kind != "obs") stop(sprintf("jaba_model: loglik() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
        cn <- dsl_new_name(ctx, paste0(s$name, "_value"))
        dv_val <- data[[s$name]]
        if (anyNA(dv_val)) {
          dv_clean <- dv_val
          dv_clean[is.na(dv_clean)] <- 0
          ctx$constants[[cn]] <- dv_clean
        } else {
          ctx$constants[[cn]] <- dv_val
        }
        ctx$dims[[cn]] <- ctx$dims[[s$name]]
        s$args$ll <- do.call(substitute, list(s$args$ll, stats::setNames(list(as.name(cn)), s$name)))
      }
    }

    for (fn in c("fix", "tie", "ordered")) if (!is.null(s[[fn]]) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so %s() does not apply", s$name, fn), call. = FALSE)
    }
    if (s$kind == "obs" && !is.null(s$method) && !anyNA(data[[s$name]])) {
      stop(sprintf(paste0("jaba_model: `%s` is in `data` (observed), so it cannot be integrated out; ",
        "give NA for the elements to integrate"), s$name), call. = FALSE)
    }
    if (s$kind == "determ" && !is.null(data[[s$name]])) {
      stop(sprintf("jaba_model: `%s` is in `data`; observed variables are written `%s ~ dist(...) |> manifest()`",
        s$name, s$name), call. = FALSE)
    }

    # Check in strict mode: it must be visible that the cutpoints of ordered_logistic / ordered_probit increase
    # (dsl_check_cuts())
    if (isTRUE(strict) && s$kind %in% c("obs", "unknown") && s$dist %in% c("ordered_logistic", "ordered_probit") &&
      length(intersect(all.vars(s$args$cutpoints), c(stoch_unknown_declared, names(determ_values)))) > 0L) {
      dsl_check_cuts(s$args$cutpoints, s$dist, list(n = length(data[[s$name]]), sliced = dsl_has_slice(s$args$cutpoints),
        ctx = ctx, data = data, axis = ordered_axis_map, unknown = unknown_stmts, determ = determ_values))
    }

    # Record the unknown random variables and the ordered declarations
    if (s$kind == "unknown") {
      stoch_unknown_declared <- c(stoch_unknown_declared, s$name)
      unknown_stmts[[s$name]] <- s
    }

    if (s$kind == "determ") {
      determ_values[[s$name]] <- s$value
      n <- dsl_rows(s$value, ctx$dims)
      ctx$dims[[s$name]] <- n
      ctx$row_axis[[s$name]] <- dsl_row_axis(s$value, ctx, n, s$name)
      lhs <- if (n == 1L) as.name(s$name) else call("[", as.name(s$name), iv$i)
      stmt <- call("<-", lhs, dsl_index(s$value, ctx$dims, n, iv$i))
      out <- c(out, list(if (n == 1L) stmt else dsl_loop(stmt, iv$i, n)))
    } else if (!is.null(s$tie)) {
      ts <- dsl_tie_stmt(s, ctx, iv)
      out <- c(out, ts$code)
      # When everything is fixed there is no free parameter: not an equality constraint, only constants are left
      if (ts$n_free > 0L) {
        ties[[s$name]] <- list(free_var = ts$free_var, map = ts$map, n_free = ts$n_free, fixed = ts$fixed)
      }
      if (any(!is.na(ts$fixed))) {
        held[[s$name]] <- list(values = ts$fixed, as_data = s$as_data, free_var = ts$free_var, data_var = ts$data_var, stmt = s)
      }
      if (!is.null(ts$ordered_entry)) ordered_out[[ts$free_var]] <- ts$ordered_entry
      if (!is.null(ts$ordered_axis)) ordered_axis_map[[s$name]] <- ts$ordered_axis
    } else {
      if (!is.null(s$fix)) dsl_check_fix_dist(s)
      code_s <- dsl_dist_stmt(s, ctx, iv)
      if (!is.null(s$fix)) {
        dims_v <- ctx$dims[[s$name]]
        vals <- dsl_fix_values(s, dims_v, ctx)
        if (is.null(dsl_dist_table()[[s$dist]]$out)) dsl_check_fix(s$name, vals, dims_v, code_s[[1L]], s$dist, ctx)
        if (!all(is.na(vals))) {
          fx <- dsl_fix_stmt(s, code_s, vals, dims_v, ctx, iv)
          code_s <- fx$code
          held[[s$name]] <- list(values = if (length(dims_v) >= 2L) array(vals, dim = dims_v) else vals, as_data = s$as_data,
            free_var = if (anyNA(vals)) s$name, data_var = fx$data_var, stmt = s)
        }
      }
      out <- c(out, code_s)
    }

    if (!is.null(s$censor)) {
      if (s$kind != "obs") stop(sprintf("jaba_model: censor() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
      cs <- dsl_censor(s, ctx, iv, data[[s$name]])
      out <- c(out, cs$code)
      overrides <- c(overrides, cs$data)
    }
    if (!is.null(s$ordered) && is.null(s$tie)) {
      if (!is.null(dsl_dist_table()[[s$dist]]$out)) {
        stop(sprintf("jaba_model: ordered() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
      }
      ax <- dsl_resolve_ordered_axis(s$ordered, ctx$dims[[s$name]], ctx$dim_names[[s$name]], s$name, ctx)
      ordered_out[[s$name]] <- list(axis = ax)
      ordered_axis_map[[s$name]] <- ax
    }
    if (!is.null(s$method)) {
      m <- s$method
      latent[[dsl_methods[[m$name]]$latent]] <- c(latent[[dsl_methods[[m$name]]$latent]], s$name)
      opts[[m$name]][[s$name]] <- if (isTRUE(m$evaluated)) {
        m$args
      } else {
        lapply(m$args, dsl_eval, ctx = ctx, label = paste0(m$name, "() of `", s$name, "`"))
      }
    }
  }

  # The unknown is not in data and nothing in the model uses it: most likely the data were forgotten
  used <- unique(unlist(lapply(stmts, \(s) c(dsl_stmt_vars(s), all.vars(s$lower), all.vars(s$upper)))))
  unused <- vapply(stmts, \(s) s$kind == "stoch" && !isTRUE(s$standalone_ll) && is.null(data[[s$name]]) && !s$name %in% used, logical(1))
  if (any(unused)) {
    v <- defined[unused][1]
    stop(sprintf("jaba_model: `%s ~ ...` is not in `data` and nothing in the model uses it; if it is observed, give `%s` in `data` and mark it with `|> manifest()`",
      v, v), call. = FALSE)
  }

  # Table of inference rules per variable (rules[[var]] = list(rule = ..., ...)); allows quadrature with different numbers
  # of points mixed with vi()
  rules_out <- list()
  for (m_nm in names(opts)) {
    for (v_nm in names(opts[[m_nm]])) {
      rules_out[[v_nm]] <- c(list(rule = m_nm), opts[[m_nm]][[v_nm]])
    }
  }
  # Coords that nothing uses would be ignored without a word
  used <- c(ctx$named_dims, unlist(ctx$dim_names), unlist(lapply(stmts, dsl_stmt_vars)))
  if (length(coords) > 0L && !any(names(coords) %in% used)) {
    stop(sprintf("jaba_graph(): `coords` has %s, and no variable names such a dimension. Write dim = c(%s = J)",
      paste0("`", names(coords), "`", collapse = " and "), names(coords)[length(coords)]), call. = FALSE)
  }
  labels <- dsl_axis_labels(ctx)
  list(
    code = as.call(c(list(as.name("{")), out)),
    latent = if (length(latent) > 0L) latent,
    rules = if (length(rules_out) > 0L) rules_out,
    constants = ctx$constants,
    # The values of fix() are in held; in code the fixed elements are constants already
    held = lapply(stats::setNames(names(held), names(held)), \(v) {
      dsl_held_entry(v, held[[v]], dsl_prior_unknowns(held[[v]]$stmt, stmts, held, data))
    }),
    tie = ties,
    ordered = ordered_out,
    coords = coords,
    dim_names = ctx$dim_names,
    labels = labels,
    column_labels = dsl_column_labels(ctx, labels),
    data = utils::modifyList(ctx$overrides, overrides)
  )
}
