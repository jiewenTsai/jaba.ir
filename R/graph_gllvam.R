# Declaration-level GLLVAM 5-slot canonical view & 4-flag structural-feature bitset.
# Operates on g$nodes and graph_size(g) in O(#decls) time.

gllvam_kinked <- c("abs", "max", "min", "pmax", "pmin", "step", "ifelse", "sign", "floor", "ceiling", "round", "trunc", "%%", "%/%",
  "<", ">", "<=", ">=", "==", "!=")

# The functions in an expression that are not smooth (and read an unknown) and the Markov chains, one sentence for each
gllvam_scan_expr_features <- function(expr, unknown_vars) {
  calls <- dsl_calls(expr)
  asked <- \(e) any(all.vars(if (identical(e[[1L]], quote(ifelse))) e[[2L]] else e) %in% unknown_vars)
  fn <- vapply(calls, \(e) if (is.name(e[[1L]])) as.character(e[[1L]]) else "", "")
  said <- \(keep) sprintf("%s() in %s", fn[keep], vapply(calls[keep], deparse1, ""))
  list(
    nonsmooth = said(fn %in% gllvam_kinked & vapply(calls, asked, NA)),
    markov = said(dist_is_chain(fn)))
}

# Character and factor index columns are replaced by the numbers that the graph has assigned (the order of the
# coordinates). Coding them again here would sort them alphabetically, and persons and items would be mismatched
gllvam_coded <- function(g) {
  used <- unique(unlist(lapply(g$nodes, \(x) all.vars(x$rhs))))
  words <- names(g$data)[vapply(g$data, \(v) is.character(v) || is.factor(v), NA)]
  words <- intersect(words, used)
  if (length(words) > 0L) g$data[words] <- graph_data(g)[words]
  for (v in names(Filter(\(x) !is.null(x$mixture), g$nodes))) {  # one probability, or a vector with one weight for each component
    m <- g$nodes[[v]]$mixture
    n <- length(m$comps)
    g$nodes[[v]]$mixture$wide <- n > 2L || identical(graph_width(m$weight, graph_dims(g), g$data), n)
  }
  g
}

# A part of an argument of a prior that reads data only and is built with a function of R, such as diag(3) or rep(0, K), is a constant:
# its value goes along as data
gllvam_constants <- function(g) {
  language <- c(dsl_elementwise, dsl_reducers, "[", "c", ":", "%*%", "t")
  put <- function(e, name) {
    if (!is.call(e)) return(e)
    known <- all(all.vars(e) %in% names(g$data))
    if (known && all(setdiff(all.names(e), all.vars(e)) %in% language)) return(e)
    if (!known) return(as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (dsl_is_empty(a)) a else put(a, name)))))
    v <- sprintf(".%s_%d", name, length(g$data))
    g$data[[v]] <<- eval(e, graph_data(g), g$model$env %||% baseenv())
    as.name(v)
  }
  for (x in g$nodes) if (x$op == "~" && !x$observed) g$nodes[[x$name]]$args <- lapply(x$args, put, name = x$name)
  g
}

# The gate before handing over to jaba.torch: every part of a statement must have a counterpart; stop if it has none,
# never skip it
gllvam_check_statements <- function(g, allow_3pl, disc_lats, inline_fn) {
  refuse <- function(v, what, write = NULL, other = "another method: ecm(), gibbs() or nuts()") {
    graph_stop(sprintf("jaba.torch does not take %s of `%s`.", what, v), more = c(write, sprintf("%s the model with %s.", if (is.null(write)) "Fit" else "Or fit", other)))
  }
  inside <- function(e, part) identical(e, part) || is.call(e) && any(vapply(as.list(e)[-1L], \(p) !identical(p, quote(expr = )) && inside(p, part), NA))
  latents <- graph_with(g, c("integrate_out", "condition_out"))
  for (x in g$nodes) {
    if (x$op != "~") next
    takes <- if (x$observed || x$name %in% latents) character() else c("ordered", "fix")
    e <- x$rhs
    while (is.call(e) && is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("fix", "tie", "ordered", "censor")) {
      fn <- as.character(e[[1L]])
      if (fn == "tie") refuse(x$name, "the tie()", "Give elements that are equal one index in `data`: with same = c(1, 1, 2), write dim = 2 and read b[same[item]].", "nuts()")
      if (!fn %in% takes && !(fn == "censor" && x$observed)) refuse(x$name, sprintf("the %s()", fn))
      e <- e[[2L]]
    }
    bound <- c(if (!is.null(x$lower)) "lower", if (!is.null(x$upper)) "upper")
    if (length(bound) > 0L && length(takes) == 0L) refuse(x$name, paste("the", paste0("`", bound, " =`", collapse = " and ")))
    if (length(bound) > 0L && is.null(gllvam_bounded(x, g$data))) {
      graph_stop(sprintf(paste("jaba.torch takes bounds on the prior of a parameter in two forms: normal(m, s, lower = 0), and normal(m, s, lower = a, upper = b)",
        "with two finite numbers. `%s` has %s."), x$name, deparse1(e)), more = "Write one of these, or uniform(a, b), or fit the model with ecm(), gibbs() or nuts().")
    }
    if (length(bound) == 2L && !is.null(x$ordered)) refuse(x$name, "ordered() with two bounds")
    if (isTRUE(x$as_data)) refuse(x$name, "the fix(as_data = TRUE)", "With fix(values) the fixed values are constants and not data for the prior.")
    if (!x$observed && !is.null(x$args$prec)) refuse(x$name, "the `prec =`", "Write cov =, or sd = with corr =.")
    if (!x$observed) next
    lk <- gllvam_extract_outcome_link(x, allow_3pl = allow_3pl, disc_lats = disc_lats, inline_fn = inline_fn)
    if (!isTRUE(lk$ok)) next
    parts <- Filter(Negate(is.null), c(list(lk$eta), unname(lk$extra)))
    if (lk$dist != "log_lik") for (a in names(x$args)) {
      if (!any(vapply(parts, \(p) inside(x$args[[a]], p), NA))) refuse(x$name, sprintf("the argument `%s =` in %s()", a, x$dist))
    }
    for (v in x$vars) gllvam_check_answers(g$data[[v]], v, x$dist, tryCatch(eval(x$args[["n"]], g$data), error = \(e) NULL))
  }
}

# The engine's names of a normal prior with bounds, and the transform of each
bounded_normal <- c(normal_above_0 = "log", normal_between = "interval")

# The name for a prior: lower = 0 alone, or two bounds that are one finite number each. NULL for other bounds and without bounds
gllvam_bounded <- function(x, data) {
  if (!identical(x$dist, "normal")) return(NULL)
  value <- \(b) if (is.null(b)) NULL else if (all(all.vars(b) %in% names(data))) as.numeric(eval(b, data, baseenv())) else NA_real_
  lower <- value(x$lower)
  upper <- value(x$upper)
  one <- \(v) length(v) == 1L && is.finite(v)
  if (one(lower) && one(upper) && lower >= upper) graph_stop(sprintf("`%s`: the lower bound must be below the upper bound.", x$name))
  if (is.null(upper) && one(lower) && lower == 0) "normal_above_0" else if (one(lower) && one(upper)) "normal_between"
}

# Responses must be in the range of the distribution. Responses out of range still give numbers, and the fit converges
gllvam_check_answers <- function(y, v, dist, size = NULL) {
  y <- y[!is.na(y)]
  if (!is.numeric(y) && !is.logical(y) || length(y) == 0L) return()
  y <- as.numeric(y)
  whole <- all(y == round(y))
  want <- if (dist == "bernoulli") {
    if (!all(y %in% 0:1)) "0 and 1"
  } else if (dist %in% c("poisson", "negative_binomial", "binomial")) {
    if (!whole || any(y < 0)) "whole numbers from 0" else if (dist == "binomial" && !is.null(size) && any(y > max(size))) "whole numbers from 0 to n"
  } else if (dist %in% c("ordered_logistic", "ordered_probit", "partial_credit", "categorical")) {
    if (!whole || any(y < 1)) "whole numbers from 1"
  } else if (dist == "lognormal") {
    if (any(y <= 0)) "numbers above 0"
  }
  # Any other distribution: its own range. The density at an end of the range is 0 or infinite, but for exponential()
  w <- if (is.null(want) && !dist %in% c("mixture", "loglik")) dist_of_word(dist)
  if (!is.null(w) && (any(y < w$support[1L] | y > w$support[2L]) || !w$discrete && dist != "exponential" && any(y %in% w$support))) {
    want <- if (is.finite(w$support[2L])) sprintf("numbers between %g and %g", w$support[1L], w$support[2L]) else sprintf("numbers above %g", w$support[1L])
  }
  if (is.null(want)) return()
  graded <- dist == "bernoulli" && whole && all(y >= 0)
  graph_stop(sprintf("`%s` has values from %g to %g, but %s() takes %s.", v, min(y), max(y), dist, want), more = c(
    if (graded) "Graded answers: use ordered_logistic() or partial_credit().",
    if (graded) "A column that is no item, such as an id, or a table with one row per answer? See ?jaba_data."))
}

# The distribution of an outcome -> link, linear predictor eta, other arguments. Arguments are read by their only
# name in the language (dsl_dists), with [[ ]]: $ matches the start of a name
gllvam_extract_outcome_link <- function(node, allow_3pl = TRUE, disc_lats = character(), inline_fn = identity) {
  dist <- node$dist %||% ""
  args <- node$args %||% list()
  hit <- \(link, eta, extra = list(), d = dist) list(ok = TRUE, dist = d, link = link, eta = eta, extra = extra)
  no <- \(flag, why) list(ok = FALSE, flag = flag, why = why)
  log_lik <- \(x) tryCatch(hit("identity", gllvam_log_density(x), d = "log_lik"), error = \(e) no("has_nonlinear_latent", conditionMessage(e)))
  if (dist %in% c("asymmetric_laplace", "double_exponential")) {
    return(no("has_nonsmooth", NULL))  # the scan of graph_gllvam_view() has named it, and the next one too
  }
  if (dist_is_chain(dist)) return(no("has_markov_ssm", NULL))
  if (dist == "bernoulli") {
    if (!is.null(args[["logit"]])) return(hit("logit", args[["logit"]]))
    if (!is.null(args[["probit"]])) return(hit("probit", args[["probit"]]))
    p_expr <- args[["p"]]
    if (is.call(p_expr) && is.name(p_expr[[1L]])) {
      fn <- as.character(p_expr[[1L]])
      if (fn %in% c("plogis", "ilogit")) return(hit("logit", p_expr[[2L]]))
      if (fn %in% c("pnorm", "phi", "iprobit")) return(hit("probit", p_expr[[2L]]))
    }
    # Recognize 3PL: g + (1 - g) * plogis(eta) AND 4PL: g + (u - g) * plogis(eta)
    if (is.call(p_expr) && identical(p_expr[[1L]], as.name("+")) && length(p_expr) == 3L) {
      unwrap_paren <- function(e) {
        while (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) e <- e[[2L]]
        e
      }
      check_34pl <- function(g_part, mul_part) {
        if (!is.call(mul_part) || !identical(mul_part[[1L]], as.name("*")) || length(mul_part) != 3L) return(NULL)
        for (pair in list(list(mul_part[[2L]], mul_part[[3L]]), list(mul_part[[3L]], mul_part[[2L]]))) {
          coef_e <- unwrap_paren(pair[[1L]])
          fn_call <- unwrap_paren(pair[[2L]])
          if (is.call(fn_call) && is.name(fn_call[[1L]]) && as.character(fn_call[[1L]]) %in% c("plogis", "ilogit")) {
            if (is.call(coef_e) && identical(coef_e[[1L]], as.name("-")) && length(coef_e) == 3L) {
              lhs_c <- unwrap_paren(coef_e[[2L]])
              if (!(is.numeric(lhs_c) && length(lhs_c) == 1L && lhs_c == 1)) {
                return(hit("logit_4pl", fn_call[[2L]], list(g = g_part, u = lhs_c), "bernoulli_4pl"))
              }
            }
            return(hit("logit_3pl", fn_call[[2L]], list(g = g_part), "bernoulli_3pl"))
          }
        }
        NULL
      }
      found <- check_34pl(p_expr[[2L]], p_expr[[3L]]) %||% check_34pl(p_expr[[3L]], p_expr[[2L]])
      if (!is.null(found) && isTRUE(allow_3pl)) return(found)
      if (!is.null(found)) return(no("has_nonlinear_latent", sprintf("outcome `%s` has a lower or upper asymptote, and allow_3pl = FALSE", node$name)))
    }
    return(hit("identity", p_expr))  # any other probability: that of a class, or a curve of one's own
  }
  if (!is.null(node$censor)) return(log_lik(node))
  if (dist == "normal") return(hit("identity", args[["mu"]], list(sd = args[["sigma"]])))
  if (dist == "lognormal") return(hit("log", args[["mu"]], list(sd = args[["sigma"]])))
  if (dist %in% c("poisson", "negative_binomial")) {
    extra <- args[setdiff(names(args), c("mu", "log"))]
    if (!is.null(args[["log"]])) return(hit("log", args[["log"]], extra))
    mu <- args[["mu"]]
    exp_of <- is.call(mu) && identical(mu[[1L]], as.name("exp"))
    return(hit(if (exp_of) "log" else "identity", if (exp_of) mu[[2L]] else mu, extra))
  }
  if (dist %in% c("ordered_logistic", "ordered_probit")) return(hit(dist, args[["eta"]], list(cut = args[["cutpoints"]])))
  if (dist == "partial_credit") {
    return(hit("partial_credit", args[["eta"]], c(list(cut = args[["steps"]]), if (!is.null(args[["disc"]])) list(disc = args[["disc"]]))))
  }
  if (dist == "categorical") return(hit(if (is.null(args[["logit"]])) "prob" else "logit", args[["logit"]] %||% args[["p"]]))
  if (dist == "binomial") {
    if (!is.null(args[["logit"]])) return(hit("logit", args[["logit"]], list(size = args[["n"]])))
    p_expr <- args[["p"]]
    if (is.call(p_expr) && is.name(p_expr[[1L]]) && as.character(p_expr[[1L]]) %in% c("plogis", "ilogit")) {
      return(hit("logit", p_expr[[2L]], list(size = args[["n"]])))
    }
    return(hit("identity", p_expr %||% call("pnorm", args[["probit"]]), list(size = args[["n"]])))
  }
  # Every other distribution, mixture() and loglik(): the log density is one expression, which the engine differentiates
  log_lik(node)
}

# Does jaba.torch have the density of this word: one number on a range without truncation, with a formula in its record
dist_is_smooth <- function(dist, args) {
  w <- dsl_dist_table()[[dist]]
  d <- if (is.function(w$ir)) as.character(w$ir(args)[[1L]]) else "T"
  d != "T" && !is.null(link_densities[[d]] %||% ir_dist(d)$formula)
}

# The log density of `of` under a statement, as one expression: the formula of the record with the arguments put in. With censor() a row at
# a limit has the probability beyond it; the columns .<y>_at_lower and .<y>_at_upper (gllvam_censored()) say which rows these are
gllvam_log_density <- function(x, of = as.name(x$vars[1L])) {
  if (!is.null(x$mixture)) {
    k <- seq_along(x$mixture$comps)
    lp <- lapply(x$mixture$comps, gllvam_write_densities)
    w <- x$mixture$weight
    lw <- if (isTRUE(x$mixture$wide)) lapply(k, \(i) call("log", gllvam_element(w, i, x$name))) else list(call("log", w), call("log1p", call("-", w)))
    return(Reduce(\(a, b) call("logaddexp", a, b), Map(\(a, b) call("+", a, b), lw, lp)))
  }
  if (x$dist == "loglik") return(gllvam_write_densities(x$args$ll))
  if (!dist_is_smooth(x$dist, x$args)) stop(sprintf("`%s` ~ %s(): jaba.torch does not have this distribution for data", deparse1(of), x$dist), call. = FALSE)
  e <- dsl_mix_comp_expr(as.call(c(as.name(x$dist), x$args)), default_obs = of, strict = FALSE)$expr
  lp <- gllvam_write_densities(e)
  if (is.null(x$censor)) return(lp)
  tail <- ir_dist(sub("lpdf_", "", e[[1L]]))$tails
  if (is.null(tail)) stop(sprintf("jaba.torch has no distribution function of %s(), so it does not take censor() of `%s`", x$dist, x$name), call. = FALSE)
  tail <- lapply(tail, \(f) gllvam_put(f, c(as.list(e)[-(1:2)], list(x = of))))
  at <- \(end) as.name(sprintf(".%s_at_%s", x$name, end))
  bquote((1 - .(at("lower")) - .(at("upper"))) * (.(lp)) + .(at("lower")) * .(tail$lower) + .(at("upper")) * .(tail$upper))
}

# The densities of a probability or a mean on its link scale, which mixture() writes
link_densities <- list(
  dbern_logit = quote(-softplus((1 - 2 * x) * eta)),
  dbern_probit = quote(log_pnorm((2 * x - 1) * eta)),
  dbern_cloglog = quote(x * log(-expm1(-exp(eta))) - (1 - x) * exp(eta)),
  dpois_log = quote(x * log_lambda - exp(log_lambda) - lgamma(x + 1)))

# Writes out every lpdf_<density>(y, arguments)
gllvam_write_densities <- function(e) {
  if (!is.call(e)) return(e)
  f <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  if (!startsWith(f, "lpdf_")) return(as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (dsl_is_empty(a)) a else gllvam_write_densities(a)))))
  d <- sub("lpdf_", "", f)
  formula <- link_densities[[d]] %||% ir_dist(d)$formula
  if (is.null(formula)) stop(sprintf("jaba.torch has no smooth log density of %s()", sub("^d_?", "", d)), call. = FALSE)
  gllvam_put(formula, c(as.list(e)[-(1:2)], list(x = e[[2L]])))
}

# Puts the arguments into a formula; log(exp(a)) is a
gllvam_put <- function(formula, args) {
  short <- function(e) {
    if (!is.call(e)) return(e)
    e <- as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (dsl_is_empty(a)) a else short(a))))
    if (identical(e[[1L]], quote(log)) && is.call(e[[2L]]) && identical(e[[2L]][[1L]], quote(exp))) e[[2L]][[2L]] else e
  }
  short(do.call(substitute, list(formula, args)))
}

# Element i of a vector that is written as w, w[g, ] or c(a, b)
gllvam_element <- function(w, i, of) {
  if (is.name(w)) return(call("[", w, i))
  if (identical(w[[1L]], quote(c))) return(w[[i + 1L]])
  if (!identical(w[[1L]], quote(`[`)) || !dsl_is_empty(w[[length(w)]])) {
    stop(sprintf("the weights of mixture() in `%s` must be a variable for jaba.torch, such as w or w[g, ]", of), call. = FALSE)
  }
  w[[length(w)]] <- i
  w
}

# A part of an expression that is not smooth reads data only (the scan stops at the others): its value becomes a column. A choice between
# two expressions, ifelse(column, a, b), is then column * a + (1 - column) * b. Returns list(e, data = the new columns)
gllvam_fold <- function(e, g, n, prefix) {
  data <- list()
  known <- \(e) length(all.vars(e)) > 0L && all(all.vars(e) %in% names(g$data))
  walk <- function(e) {
    if (!is.call(e)) return(e)
    kinked <- is.name(e[[1L]]) && as.character(e[[1L]]) %in% gllvam_kinked
    if (kinked && known(e)) {
      x <- as.numeric(eval(e, g$data, g$model$env %||% baseenv()))
      v <- sprintf(".%s_%d", prefix, length(data) + 1L)
      if (!length(x) %in% c(1L, n)) graph_stop(sprintf("`%s` has %d values for the %d rows of `%s`.", deparse1(e), length(x), n, prefix))
      data[[v]] <<- rep_len(x, n)
      return(as.name(v))
    }
    e <- as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (dsl_is_empty(a)) a else walk(a))))
    if (kinked && identical(e[[1L]], quote(ifelse))) bquote(.(e[[2L]]) * (.(e[[3L]])) + (1 - .(e[[2L]])) * (.(e[[4L]]))) else e
  }
  list(e = walk(e), data = data)
}

# The data of censored outcomes: a value beyond a limit is moved to the limit, and two columns mark those rows
gllvam_censored <- function(g) {
  for (x in g$nodes) if (!is.null(x$censor)) {
    y <- g$data[[x$name]]
    lim <- \(b, none) if (is.null(b)) none else eval(b, g$data, g$model$env %||% baseenv())
    low <- lim(x$censor$lower, -Inf)
    up <- lim(x$censor$upper, Inf)
    g$data[[sprintf(".%s_at_lower", x$name)]] <- as.numeric(!is.na(y) & y <= low)
    g$data[[sprintf(".%s_at_upper", x$name)]] <- as.numeric(!is.na(y) & y >= up)
    g$data[[x$name]] <- pmin(pmax(y, low), up)
  }
  g
}

# The normal distribution in which the nodes of a latent variable are placed: its own, or for another smooth density on all numbers one
# with the same location and three times its scale (the tails may be heavy). NULL when there is none
gllvam_base <- function(x) {
  if (x$dist == "normal") return(x$args)
  if (!dist_is_smooth(x$dist, x$args)) return(NULL)
  d <- dist_of_word(x$dist)
  if (d$discrete || !identical(d$support, c(-Inf, Inf)) || is.null(d$scale)) return(NULL)
  lapply(list(mu = d$location, sigma = call("*", 3, d$scale)), \(e) do.call(substitute, list(e, x$args)))
}

# The latent variables that an expression sums over units, such as sum(theta) or mean(theta[, 1]): then the units are not independent
gllvam_pools <- function(e, latents) {
  calls <- Filter(\(x) is.name(x[[1L]]) && as.character(x[[1L]]) %in% c("sum", "mean", "prod", "colSums"), dsl_calls(e))
  reads <- unlist(lapply(calls, graph_reads, nodes = latents), recursive = FALSE)
  unique(unlist(lapply(reads, \(r) if (length(r$index) == 0L || r$index[1L] == "") r$var)))
}

# Does the covariance matrix of a latent multi_normal() change from unit to unit? The translated statement is eta[i, 1:K] ~ dmnorm(mean, cov),
# and then `cov` reads the row i: through tau[grp, ], Phi[, , grp] or a covariate
gllvam_by_unit <- function(g, v) {
  lines <- Filter(\(e) identical(e[[1L]], as.name("~")) && v %in% all.vars(e[[2L]]), dsl_calls(graph_translated(g)$code))
  any(vapply(lines, \(e) any(setdiff(all.vars(e[[2L]]), v) %in% all.vars(e[[3L]]$cov)), NA))
}

# The transform of a parameter to a scale without bounds: from the range of the word and the shape of a draw, for
# registered distributions too. A normal() with bounds is in bounded_normal; the two ends of uniform() are its
# arguments and not in the support of the record. A range for which jaba.torch has no transform stops at the export
# (spec_canonical_prior_args())
gllvam_bijector_of <- function(dist) {
  if (dist %in% names(bounded_normal)) return(bounded_normal[[dist]])
  range <- dist_range(dist)
  out <- dist_out(dist)
  if (dist == "uniform") "interval" else if (out == "corr") "corr" else if (out == "matrix") "cov"
  else if (identical(range, c(0, 1))) (if (out == "vector") "simplex" else "logit")
  else if (identical(range, c(0, Inf))) "log" else "identity"
}

# The number of free values: K(K - 1) / 2 for a correlation matrix, K(K + 1) / 2 for a covariance matrix, one less
# per row for probability vectors (a row sums to 1); otherwise the number of elements
gllvam_free_dim <- function(bij, dm) {
  k <- dm[1L]
  as.integer(if (bij == "simplex") prod(dm) - prod(dm) / dm[length(dm)]
    else if (length(dm) != 2L || !bij %in% c("corr", "cov")) prod(dm) else if (bij == "corr") k * (k - 1L) / 2L else k * (k + 1L) / 2L)
}

# Which variables are in the first layer: those with one value per person (the kind with the most units). The others are
# parameters even if they are integrated out; their prior can be written in any way, and they always keep a distribution
gllvam_units <- function(g, latents, dims) {
  discrete <- Filter(\(v) isTRUE(dist_is_discrete(g$nodes[[v]]$dist)), latents)
  rest <- setdiff(latents, discrete)
  if (length(latents) < 2L || length(rest) == 0L) return(latents)
  marked <- Filter(\(v) !is.null(g$nodes[[v]]$mark), latents)
  size <- vapply(latents, \(v) as.integer((dims[[v]] %||% 1L)[1L]), 1L)
  most <- max(size[if (length(marked) > 0L) marked else latents])
  top <- names(size)[size == most]
  # When there are exactly as many persons as items, look at which index is used by the one marked with latent() (or by the
  # first one)
  cols <- lapply(graph_columns(g), graph_unit_of(g))
  own <- cols[[if (length(marked) > 0L) intersect(marked, top)[1L] else top[1L]]]
  top <- Filter(\(v) length(own) == 0L || length(cols[[v]]) == 0L || any(cols[[v]] %in% own), top)
  union(discrete, top)
}

# The arguments of a prior that only set the location. Unknowns read by other arguments (scale, shape, correlation) go to
# the outermost layer: maximised together with the variables they govern, they have no maximum
gllvam_shape_args <- function(x) x$args[setdiff(names(x$args), dist_place_args(x$dist))]

#' Build the compiled 5-slot GLLVAM view of a `jaba_graph`
#'
#' Performs declaration-level algebraic canonicalization in O(#decls) time without invoking
#' row-expanded [ir_compile()]. Returns a `jaba_gllvam_view` object (schema version `"1.0"`)
#' including both certified and uncertified diagnostics so callers can inspect all flags.
#'
#' @param g A `jaba_graph` from [jaba_graph()].
#' @param allow_3pl Logical; if `TRUE` (default), recognize 3PL guessing link expressions.
#' @return An object of class `jaba_gllvam_view`.
#' @export
graph_gllvam_view <- function(g, allow_3pl = TRUE) {
  if (!inherits(g, "jaba_graph")) stop("graph_gllvam_view: `g` must come from jaba_graph()", call. = FALSE)
  cache_key <- if (isTRUE(allow_3pl)) "gllvam_3pl" else "gllvam_strict"
  act_key <- paste(vapply(g$actions, \(a) paste(a$do, paste(a$vars, collapse = ","), a$from %||% "", sep = ":"), ""), collapse = "|")
  cached <- g$cache[[cache_key]]
  if (!is.null(cached) && identical(cached$act_key, act_key)) return(cached$view)
  g <- gllvam_coded(g)

  nodes <- g$nodes
  data <- g$data
  dims <- graph_dims(g)

  unknowns <- names(nodes)[vapply(nodes, \(x) x$op == "~" && !isTRUE(x$observed), logical(1))]
  observed <- names(nodes)[vapply(nodes, \(x) x$op == "~" && isTRUE(x$observed), logical(1))]
  integrated <- graph_with(g, "integrate_out")
  marked <- names(nodes)[vapply(nodes, \(x) !is.null(x$mark), logical(1))]
  latents <- gllvam_units(g, unique(c(integrated, marked)), dims)

  bitset <- c(
    has_nonlinear_latent = FALSE,
    has_markov_ssm = FALSE,
    has_nonsmooth = FALSE,
    has_undirected_or_cut = any(vapply(g$actions, \(a) identical(a$do, "cut_from"), logical(1)))
  )
  reasons <- character()

  # Step A: put the `<-` lines into their readers
  inline_all <- graph_inliner(g)

  # Scan all nodes for structural traits
  for (x in nodes) {
    if (isTRUE(dist_is_chain(x$dist)) && (x$observed || x$name %in% latents || x$dist == "markov")) {
      bitset[["has_markov_ssm"]] <- TRUE
      reasons <- c(reasons, sprintf("`%s` ~ %s(): %s", x$name, x$dist, if (x$dist == "markov") {
        paste("use nuts() when there is a chain for each person, dim = c(N, T); or write each occasion on its own line,",
          "z2 ~ categorical(P[z1, ], dim = N) |> enumerate(), and use ecm() or gibbs()")
      } else {
        "a series that is a latent variable or data needs nuts()"
      }))
    }
    if (isTRUE(x$dist %in% c("asymmetric_laplace", "double_exponential"))) {
      bitset[["has_nonsmooth"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: nonsmooth distribution `%s`", x$name, x$dist))
    }
    sf <- gllvam_scan_expr_features(inline_all(as.call(c(list(quote(c)), unname(x$args), x$mixture$weight, x$mixture$comps))), unknowns)
    if (length(sf$nonsmooth) > 0L) {
      bitset[["has_nonsmooth"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: %s", x$name, paste(sf$nonsmooth, collapse = "; ")))
    }
    if (length(sf$markov) > 0L) {
      bitset[["has_markov_ssm"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: %s", x$name, paste(sf$markov, collapse = "; ")))
    }
  }
  if (bitset[["has_undirected_or_cut"]] && any(vapply(g$actions, \(a) identical(a$do, "cut_from"), logical(1)))) {
    reasons <- c(reasons, "graph contains cut_from() feedback cut")
  }

  # Step B: Partition discrete vs continuous integrated latents; standardize continuous normal latents in topo order
  lat_order <- intersect(names(nodes), latents)
  disc_lats <- Filter(\(v) isTRUE(nodes[[v]]$dist %in% c("categorical", "bernoulli")), lat_order)
  cont_lats <- setdiff(lat_order, disc_lats)

  std_map <- list()
  std_bare <- list()
  z_syms <- character()
  for (lv in Filter(\(v) !dist_is_chain(nodes[[v]]$dist), cont_lats)) {
    nd <- nodes[[lv]]
    if (!isTRUE(nd$dist == "multi_normal") && is.null(nd$args <- gllvam_base(nd))) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("the latent variable `%s` ~ %s() is not one that jaba.torch integrates. Write it as a function of one that is, for example z ~ normal(0, 1) |> latent() and %s <- exp(z)",
        lv, nd$dist, lv))
      next
    }
    if (nd$dist == "multi_normal") {
      if (gllvam_by_unit(g, lv)) {
        bitset[["has_nonlinear_latent"]] <- TRUE
        reasons <- c(reasons, paste(c(sprintf("variational() takes one covariance matrix for all units, and that of `%s` changes from unit to unit; use nuts(), or another form.", lv),
          dsl_group_matrices), collapse = "\n  "))
      }
      z_nm <- paste0(".z_", lv)
      z_syms <- c(z_syms, z_nm)
      std_bare[[lv]] <- as.name(z_nm)
      next
    }
    mu_e <- graph_substitute(graph_substitute(inline_all(nd$args[["mu"]]), std_map), std_bare)
    sd_e <- graph_substitute(graph_substitute(inline_all(nd$args[["sigma"]]), std_map), std_bare)
    if (any(all.vars(sd_e) %in% z_syms)) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("latent `%s` SD depends on another latent `%s`", lv, deparse1(sd_e)))
    }
    z_nm <- paste0(".z_", lv)
    z_syms <- c(z_syms, z_nm)
    lv_len <- prod(dims[[lv]] %||% 1L)
    std_map[[lv]] <- local({
      mu_loc <- mu_e; sd_loc <- sd_e; z_loc <- as.name(z_nm); ll <- lv_len
      function(ix) {
        push_z <- function(e) {
          if (is.name(e)) {
            nm <- as.character(e)
            orig_nm <- sub("^\\.z_", "", nm)
            is_same_plate_z <- (nm %in% z_syms) && identical(as.integer(prod(dims[[orig_nm]] %||% 1L)), as.integer(ll))
            if (is_same_plate_z || (nm %in% names(data) && length(data[[nm]]) == ll && ll > 1L)) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            return(e)
          }
          if (!is.call(e) || identical(e[[1L]], as.name("["))) return(e)
          if (identical(e[[1L]], as.name("%*%"))) {
            return(as.call(c(list(as.name("["), e), ix)))
          }
          as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (missing(a)) quote(expr = ) else push_z(a))))
        }
        mu_ix <- push_z(mu_loc)
        z_ix <- as.call(c(list(as.name("["), z_loc), ix))
        term <- if (is.numeric(sd_loc) && sd_loc == 1) z_ix else call("*", sd_loc, z_ix)
        if (is.numeric(mu_ix) && mu_ix == 0) term else call("+", mu_ix, term)
      }
    })
    std_bare[[lv]] <- {
      z_name <- as.name(z_nm)
      term <- if (is.numeric(sd_e) && sd_e == 1) z_name else call("*", sd_e, z_name)
      if (is.numeric(mu_e) && mu_e == 0) term else call("+", mu_e, term)
    }
  }

  # Step C: the link and the expression of each outcome, and which latent variables it reads with which index
  outcomes <- list()
  latent_parts <- list()
  for (ov in observed) {
    nd <- nodes[[ov]]
    lk <- gllvam_extract_outcome_link(nd, allow_3pl = allow_3pl, disc_lats = disc_lats, inline_fn = inline_all)
    if (!lk$ok) {
      bitset[[lk$flag %||% "has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, lk$why)
      next
    }
    outcomes[[ov]] <- list(dist = lk$dist, link = lk$link)
    # Any smooth expression will do. Only which latent variables it reads is asked here, and by which index: u[person, block] belongs to
    # its first axis
    all <- as.call(c(quote(c), lapply(c(list(lk$eta), unname(lk$extra)), \(e) graph_substitute(graph_substitute(inline_all(e), std_map), std_bare))))
    by_plate <- list()
    for (r in graph_reads(all, z_syms)) {
      pl <- if (length(r$index) > 0L) r$index[1L] else ".global"
      by_plate[[pl]] <- union(by_plate[[pl]], sub("^\\.z_", "", r$var))
    }
    latent_parts[[ov]] <- by_plate
    pooled <- gllvam_pools(all, c(z_syms, disc_lats))
    if (length(pooled) > 0L) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("outcome `%s`: it sums `%s` over the units, so the units are not independent", ov, sub("^\\.z_", "", pooled[1L])))
    }
  }

  # Step D: Plate sizes, primary Layer 1 plate, bifactor star-tree check, Layer 2 (GMRF + smooth) & Layer 3 h
  plate_sizes <- list()
  for (ov in names(latent_parts)) {
    for (pl in names(latent_parts[[ov]])) {
      if (pl %in% names(data)) plate_sizes[[pl]] <- as.integer(max(as.integer(data[[pl]]), na.rm = TRUE))
    }
  }
  primary_plate <- if (length(plate_sizes) > 0L) names(which.max(unlist(plate_sizes))) else NA_character_

  non_lat_params <- setdiff(unknowns, latents)
  hyper_vars <- unique(unlist(lapply(cont_lats, function(lv) {
    nd <- nodes[[lv]]
    cands <- Filter(Negate(is.null), list(nd$args[["sd"]], nd$args[["sigma"]], nd$args[["cov"]], nd$args[["corr"]],
                                          if (length(nd$args) >= 2L) nd$args[[2L]] else NULL))
    unique(unlist(lapply(cands, \(e) intersect(all.vars(inline_all(e)), non_lat_params))))
  })))

  # The standard deviations of the abilities are not under this limit: the abilities are already integrated out. When there
  # are too many of them (for example one per group), they use the normal together with the other parameters
  wide <- sum(vapply(hyper_vars, \(v) prod(dims[[v]] %||% 1L), 1)) > 15
  if (wide) hyper_vars <- Filter(\(v) prod(dims[[v]] %||% 1L) == 1, hyper_vars)
  shaping <- unique(unlist(lapply(nodes[non_lat_params], \(x) lapply(gllvam_shape_args(x), \(e) all.vars(inline_all(e))))))
  hyper_vars <- union(hyper_vars, intersect(shaping, non_lat_params))

  # Parameters have two layers: h is the outermost one (hyperparameters, or a single number with a transform), the
  # others are u.
  # u is split again into those with a normal prior (gmrf) and the others (smooth)
  layer_of <- list()
  gmrf_blocks <- character()
  smooth_blocks <- character()
  h_dim <- integer()

  for (p in non_lat_params) {
    dist <- nodes[[p]]$dist %||% "normal"
    bij <- gllvam_bijector_of(dist)
    dm_p <- as.integer(dims[[p]] %||% 1L)
    if ((p %in% hyper_vars) || (prod(dm_p) == 1L && bij != "identity")) {
      layer_of[[p]] <- "layer3_h"
      h_dim[[p]] <- gllvam_free_dim(bij, dm_p)
    } else {
      layer_of[[p]] <- "layer2_u"
      if (bij == "identity" && dist == "normal") gmrf_blocks <- c(gmrf_blocks, p) else smooth_blocks <- c(smooth_blocks, p)
    }
  }

  l1_cont_vars <- character()
  prim_n <- if (!is.na(primary_plate)) plate_sizes[[primary_plate]] else NA_integer_
  for (ov in names(latent_parts)) {
    for (pl in names(latent_parts[[ov]])) {
      for (orig_v in latent_parts[[ov]][[pl]]) {
        v_n1 <- as.integer((dims[[orig_v]] %||% 1L)[1L])
        is_primary <- identical(pl, primary_plate) ||
          (!is.na(prim_n) && identical(v_n1, prim_n) &&
             (identical(pl, ".global") || identical(plate_sizes[[pl]], prim_n)))
        if (is_primary) {
          layer_of[[orig_v]] <- "layer1_theta_std"
          l1_cont_vars <- unique(c(l1_cont_vars, orig_v))
        } else if (!(orig_v %in% l1_cont_vars)) {
          layer_of[[orig_v]] <- "layer2_u_centered"
          gmrf_blocks <- union(gmrf_blocks, orig_v)
        }
      }
    }
  }

  # Higher-order continuous latents feeding discrete Layer 1 latents (e.g. HO-DINA theta -> alpha)
  if (length(disc_lats) > 0L) {
    disc_rhs_vars <- unique(unlist(lapply(disc_lats, \(dv) all.vars(inline_all(nodes[[dv]]$rhs)))))
    for (lv in setdiff(cont_lats, c(l1_cont_vars, gmrf_blocks))) {
      if (lv %in% disc_rhs_vars) {
        layer_of[[lv]] <- "layer1_theta_std"
        l1_cont_vars <- unique(c(l1_cont_vars, lv))
      }
    }
  }

  # Bifactor star-tree check (1 general factor + 1 multi-column specific factor indexed by (person, group))
  lens_l1 <- vapply(l1_cont_vars, \(v) length(dims[[v]] %||% 1L), integer(1))
  is_bifactor <- length(l1_cont_vars) >= 2L && sum(lens_l1 == 1L) == 1L && sum(lens_l1 >= 2L) >= 1L

  # Discrete Layer 1 class count (C = prod K_c for joint multi-attribute DCMs)
  C_classes <- 1L
  if (length(disc_lats) > 0L) {
    for (dv in disc_lats) {
      layer_of[[dv]] <- "layer1_disc"
      nd <- nodes[[dv]]
      k_c <- if (identical(nd$dist, "bernoulli")) {
        dm_d <- dims[[dv]] %||% 1L
        if (length(dm_d) >= 2L) as.integer(2L^as.integer(dm_d[2L])) else 2L
      } else {
        {
          p <- nd$args[["p"]] %||% nd$args[["logit"]]
          # When only a name is written, it is that vector itself, also when it is as long as the number of units
          graph_width(inline_all(p), dims, data, if (is.name(p)) -1L else as.integer((dims[[dv]] %||% 1L)[1L]))
        }
      }
      if (is.na(k_c)) {
        bitset[["has_nonlinear_latent"]] <- TRUE
        reasons <- c(reasons, sprintf("the number of classes of `%s` cannot be read from `%s`; write the probabilities as one variable, such as p or p[g, ]",
          dv, deparse1(nd$args[["p"]] %||% nd$args[["logit"]])))
        k_c <- 1L
      }
      C_classes <- as.integer(C_classes * k_c)
    }
  }

  d_theta <- as.integer(sum(vapply(l1_cont_vars, \(v) {
    dm <- dims[[v]] %||% 1L
    if (length(dm) >= 2L) as.integer(dm[2L]) else 1L
  }, integer(1))))

  view <- structure(list(
    schema_version = "1.0",
    certified = !any(bitset),
    feature_bitset = bitset,
    counts = list(d_theta = d_theta, is_bifactor = is_bifactor, C_classes = C_classes, dim_h = as.integer(sum(h_dim))),
    refusal_reasons = unique(reasons),
    slot1_outcomes = outcomes,
    slot3_latent = list(
      layer1_cont = list(vars = l1_cont_vars, plate = primary_plate),
      layer1_disc = list(vars = disc_lats),
      layer2_u = list(gmrf_blocks = gmrf_blocks, smooth_blocks = smooth_blocks)
    ),
    slot4_priors_hyper = list(names = names(h_dim)),
    slot5_structure = list(layer_of = layer_of)
  ), class = "jaba_gllvam_view")

  g$cache[[cache_key]] <- list(act_key = act_key, view = view)
  view
}

#' Validate a `jaba_gllvam_view` against structural rules and a method's capability limits
#'
#' Stops with a structured diagnostic naming offending nodes, active flags, and a runnable fallback
#' when the graph fails structural GLLVAM certification or exceeds the method's dimensional budget.
#'
#' @param view A `jaba_gllvam_view` from [graph_gllvam_view()].
#' @param method Optional `jaba_method` with `capabilities`.
#' @return Invisibly `TRUE` when valid.
#' @export
graph_gllvam_validate <- function(view, method = NULL) {
  if (!inherits(view, "jaba_gllvam_view")) {
    stop("graph_gllvam_validate: `view` must come from graph_gllvam_view()", call. = FALSE)
  }
  errs <- character()
  if (!isTRUE(view$certified)) {
    errs <- paste0("- ", view$refusal_reasons)
  }
  caps <- if (inherits(method, "jaba_method")) method$capabilities else NULL
  if (!is.null(caps)) {
    cnt <- view$counts
    mname <- method$name %||% "method"
    if (!is.null(caps$max_d_theta) && is.finite(caps$max_d_theta) &&
        !isTRUE(cnt$is_bifactor) && cnt$d_theta > caps$max_d_theta) {
      errs <- c(errs, sprintf("%s() requires d_theta <= %d (got %d); use variational(theta = \"normal\") or jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_d_theta), as.integer(cnt$d_theta)))
    }
    if (!is.null(caps$max_C) && is.finite(caps$max_C) && cnt$C_classes > caps$max_C) {
      errs <- c(errs, sprintf("%s() requires discrete classes C <= %d (got %d); use jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_C), as.integer(cnt$C_classes)))
    }
    if (!is.null(caps$max_dim_h) && is.finite(caps$max_dim_h) && cnt$dim_h > caps$max_dim_h) {
      errs <- c(errs, sprintf("%s() requires dim(h) <= %d (got %d); use jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_dim_h), as.integer(cnt$dim_h)))
    }
  }
  if (length(errs) > 0L) {
    graph_stop("jaba.torch cannot fit this model:", more = c(errs, if (!any(grepl("(needs|use) nuts\\(\\)", errs))) "Fit it with another method: ecm(), gibbs() or nuts()."))
  }
  invisible(TRUE)
}
