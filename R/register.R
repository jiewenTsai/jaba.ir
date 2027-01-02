# Registered distributions: each record has the fields of density_of() (R/distributions.R, as the built-in ones), and
# logd(x, a), center(a) and symmetric; a is the list of arguments.
# The name is the one in the IR, d_<name>. The language, ir_logjoint(), simulate() and the engines all read it with
# ir_dist()
registered <- new.env(parent = emptyenv())
kept_names <- names(bounded_normal) # what the export to jaba.torch calls a normal() with bounds (R/graph_gllvam.R)

#' Add a distribution to the model language
#'
#' After `register_distribution("gumbel", c("mu", "beta"), log_prob = ...)` a model can say
#' `y ~ gumbel(mu, beta) |> manifest()` or `b ~ gumbel(0, 1, dim = J)`. A distribution is for one number per row, with
#' arguments that are one number per row. The registration lasts for the R session.
#'
#' `half_t(df, scale)`, a prior for a standard deviation, and `half_t_var(df, scale)`, the same prior written for the
#' variance, are always there: `v ~ half_t_var(3, 1)` says that `sqrt(v)` is half-t with 3 degrees of freedom and scale 1.
#'
#' `jaba.rcpp` updates a variable with a registered prior by Metropolis-Hastings in `gibbs()` and by a numerical Newton
#' step in `ecm()`. `jaba.torch` takes a registered prior of a parameter under its own name, with the arguments in the order
#' of `args` and the transform that follows from `support` (all numbers, positive numbers, or between 0 and 1). It needs the
#' density in Python under the same name, written with `@register_prior` of pyjaba, and stops at a name that it does not know.
#' For a response or a latent variable it needs nothing in Python: it differentiates the formula of `log_prob`, when that is one
#' expression in `x` and the arguments (no braces, no assignment, no `ifelse()`) with functions that PyTorch has, such as `exp()`,
#' `log1p()`, `lgamma()` and `sinh()`. A latent variable also needs `location` and `scale`.
#'
#' `location`, `scale`, `symmetric` and `mean` say what the checks of a model cannot read from a function. With them a
#' registered distribution gets the same answers as a built-in one: `graph_symmetries()` sees a change of sign, `fit()`
#' with `objective = "ml"` can check that the origin and scale of a latent variable with this prior are fixed, and
#' `predict()` has its mean. What is not stated is not claimed: without `symmetric` no sign symmetry is reported, and
#' without `mean` `predict()` stops and says so.
#'
#' @param name The name in the model: letters, digits and `_`.
#' @param args Names of the arguments, in order.
#' @param log_prob `function(x, ...)` with the arguments in `args`: the log density, for vectors, with every term that
#'   depends on the arguments.
#' @param random `function(n, ...)`: `n` draws, for [simulate()][simulate.jaba_graph_fit].
#' @param support `c(lower, upper)` of `x`.
#' @param init `function(...)`: a typical value, the start of a search. By default one draw of `random`, or a point of
#'   the support.
#' @param discrete `TRUE` when `x` takes whole numbers only.
#' @param location,scale Text, written with the arguments: `x = location + scale * z`, where the distribution of `z` does
#'   not depend on the arguments in `location` and `scale`. For example `location = "mu"`, `scale = "1 / rate"`.
#' @param symmetric `TRUE` when the density is symmetric about `location`, which is then one argument or `"0"`.
#' @param mean `function(...)`: the mean, for [predict()][predict.jaba_graph_fit].
#' @return The name, invisibly. `registered_distributions()` gives a list with one element per distribution, named
#'   `d_<name>`, for engine packages.
#' @examples
#' register_distribution("gumbel", c("mu", "beta"),
#'   log_prob = \(x, mu, beta) -(x - mu) / beta - exp(-(x - mu) / beta) - log(beta),
#'   random = \(n, mu, beta) mu - beta * log(-log(runif(n))),
#'   location = "mu", scale = "beta", mean = \(mu, beta) mu - digamma(1) * beta)
#' m <- jaba_model({
#'   mu ~ normal(0, 5)
#'   y  ~ gumbel(mu, 1) |> manifest()
#' })
#' @export
register_distribution <- function(name, args, log_prob, random = NULL, support = c(-Inf, Inf), init = NULL, discrete = FALSE,
    location = NULL, scale = NULL, symmetric = FALSE, mean = NULL) {
  if (!is.character(name) || length(name) != 1L || !grepl("^[A-Za-z][A-Za-z0-9_]*$", name)) {
    stop("register_distribution: `name` must be one name made of letters, digits and _", call. = FALSE)
  }
  if (name %in% c(names(dsl_dists), kept_names)) stop(sprintf("register_distribution: %s() is built in", name), call. = FALSE)
  args <- as.character(args)
  takes <- \(f) "..." %in% names(formals(f)) || all(args %in% names(formals(f)))
  if (!is.function(log_prob) || !takes(log_prob)) {
    stop(sprintf("register_distribution: `log_prob` must be function(x, %s)", paste(args, collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(support) || length(support) != 2L || !(support[1L] < support[2L])) {
    stop("register_distribution: `support` must be c(lower, upper)", call. = FALSE)
  }
  # location and scale are expressions in the arguments and are read only once
  read <- function(text, what) {
    e <- if (is.character(text) && length(text) == 1L) tryCatch(str2lang(text), error = \(err) NULL)
    if (is.null(e) || !all(all.vars(e) %in% args)) {
      stop(sprintf("register_distribution: `%s` must be text written with the arguments %s, like \"%s\"", what,
        paste(args, collapse = ", "), if (what == "scale") paste("1 /", args[length(args)]) else args[1L]), call. = FALSE)
    }
    e
  }
  if (!is.null(location)) location <- read(location, "location")
  if (!is.null(scale)) scale <- read(scale, "scale")
  if (isTRUE(symmetric) && !(is.name(location) || identical(location, 0))) {
    stop(sprintf("register_distribution: `symmetric = TRUE` needs `location`: the argument that is the centre (location = \"%s\"), or \"0\"",
      args[1L]), call. = FALSE)
  }
  with_args <- function(f, first, a) do.call(f, c(first, if (takes(f)) a[args] else unname(a[args])))
  assign(paste0("d_", name), c(density_of(args, as.numeric(support), discrete = isTRUE(discrete), location = location, scale = scale,
    rand = function(n, a) {
      if (is.null(random)) stop(sprintf("%s() was registered without `random`, so it cannot be simulated", name), call. = FALSE)
      with_args(random, list(n), a)
    }, mean = if (!is.null(mean)) \(n, a) with_args(mean, list(), a),
    formula = if (identical(names(formals(log_prob)), c("x", args)) && !any(c("{", "<-", "function", "ifelse") %in% all.names(body(log_prob)))) body(log_prob)), list(
    logd = function(x, a) {
      out <- with_args(log_prob, list(x), a)
      if (length(out) != length(x)) {
        stop(sprintf("the log density of %s() returned %d values for %d rows", name, length(out), length(x)), call. = FALSE)
      }
      out
    },
    center = if (!is.null(init)) \(a) with_args(init, list(), a) else if (is.null(random)) \(a) {
      if (all(is.finite(support))) base::mean(support) else if (is.finite(support[1L])) support[1L] + 1 else if (is.finite(support[2L])) support[2L] - 1 else 0
    },
    symmetric = isTRUE(symmetric))), envir = registered)
  invisible(name)
}

#' @rdname register_distribution
#' @export
registered_distributions <- function() mget(ls(registered), envir = registered)

# Built-in registrations: half_t_var(df, scale) is the density of v = s^2 with s ~ half_t(df, scale),
# p(v) = 2 dt(sqrt(v) / A, df) / A / (2 sqrt(v))
register_distribution("half_t", c("df", "scale"),
  log_prob = \(x, df, scale) ifelse(x >= 0, log(2) + stats::dt(x / scale, df, log = TRUE) - log(scale), -Inf),
  random = \(n, df, scale) scale * abs(stats::rt(n, df)), support = c(0, Inf), init = \(df, scale) scale)
register_distribution("half_t_var", c("df", "scale"),
  log_prob = \(x, df, scale) ifelse(x > 0, stats::dt(sqrt(pmax(x, 0)) / scale, df, log = TRUE) - log(scale) - log(pmax(x, 0)) / 2, -Inf),
  random = \(n, df, scale) (scale * stats::rt(n, df))^2, support = c(0, Inf), init = \(df, scale) scale^2)
kept_names <- c(kept_names, "half_t", "half_t_var")
