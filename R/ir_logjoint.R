# Joint log density for reference: computed directly row by row as the IR means it, without vectorizing, rewriting or
# caching.
# It is used to check the engines, so it has its own table of densities and borrows from no engine; if something cannot be
# computed it stops and does not guess.

# Scalar distributions: the a of logd(x, a) is the list of arguments with standard names, each one number; cdf is for
# truncation and censoring
ref_dists <- local({
  int <- function(x, lo = 0, hi = Inf) x == floor(x) && x >= lo && x <= hi
  lse <- function(v) {
    m <- max(v)
    if (!is.finite(m)) m else m + log(sum(exp(v - m)))
  }
  # Log of a category probability: from the two tails of cum(k) = P(y <= k), take the difference on the side that is
  # farther from 0
  ordinal <- function(x, eta, cut, p) {
    K <- length(cut) + 1L
    if (!int(x, 1, K)) return(-Inf)
    if (is.unsorted(cut)) stop("the cutpoints are not in ascending order", call. = FALSE)
    lo <- if (x == 1) -Inf else cut[x - 1] - eta
    hi <- if (x == K) Inf else cut[x] - eta
    ref_log_mass(function(q, lower) p(q, lower.tail = lower, log.p = TRUE), lo, hi)
  }
  list(
    dnorm = list(logd = \(x, a) stats::dnorm(x, a$mean, a$sd, log = TRUE),
      lcdf = \(q, a, lower) stats::pnorm(q, a$mean, a$sd, lower.tail = lower, log.p = TRUE)),
    dlnorm = list(logd = \(x, a) stats::dlnorm(x, a$meanlog, a$sdlog, log = TRUE),
      lcdf = \(q, a, lower) stats::plnorm(q, a$meanlog, a$sdlog, lower.tail = lower, log.p = TRUE)),
    dt = list(logd = \(x, a) stats::dt((x - a$mu) / a$sigma, a$df, log = TRUE) - log(a$sigma),
      lcdf = \(q, a, lower) stats::pt((q - a$mu) / a$sigma, a$df, lower.tail = lower, log.p = TRUE)),
    dexp = list(logd = \(x, a) stats::dexp(x, a$rate, log = TRUE),
      lcdf = \(q, a, lower) stats::pexp(q, a$rate, lower.tail = lower, log.p = TRUE)),
    dgamma = list(logd = \(x, a) stats::dgamma(x, shape = a$shape, scale = a$scale, log = TRUE),
      lcdf = \(q, a, lower) stats::pgamma(q, shape = a$shape, scale = a$scale, lower.tail = lower, log.p = TRUE)),
    # rate = 1 / beta, density beta^shape / Gamma(shape) x^(-shape - 1) exp(-beta / x)
    dinvgamma = list(logd = \(x, a) {
      if (x <= 0) return(-Inf)
      -a$shape * log(a$rate) - lgamma(a$shape) - (a$shape + 1) * log(x) - 1 / (a$rate * x)
    }, lcdf = \(q, a, lower) {
      if (q <= 0) return(if (lower) -Inf else 0)
      stats::pgamma(1 / q, shape = a$shape, scale = a$rate, lower.tail = !lower, log.p = TRUE)
    }),
    dbeta = list(logd = \(x, a) stats::dbeta(x, a$shape1, a$shape2, log = TRUE),
      lcdf = \(q, a, lower) stats::pbeta(q, a$shape1, a$shape2, lower.tail = lower, log.p = TRUE)),
    dunif = list(logd = \(x, a) stats::dunif(x, a$min, a$max, log = TRUE),
      lcdf = \(q, a, lower) stats::punif(q, a$min, a$max, lower.tail = lower, log.p = TRUE)),
    dlogis = list(logd = \(x, a) stats::dlogis(x, a$location, a$scale, log = TRUE),
      lcdf = \(q, a, lower) stats::plogis(q, a$location, a$scale, lower.tail = lower, log.p = TRUE)),
    dweib = list(logd = \(x, a) stats::dweibull(x, a$shape, a$scale, log = TRUE),
      lcdf = \(q, a, lower) stats::pweibull(q, a$shape, a$scale, lower.tail = lower, log.p = TRUE)),
    # The exponential distribution with P(sigma > u) = alpha; the version for the precision tau = 1 / sigma^2
    dpc_sd = list(logd = \(x, a) stats::dexp(x, -log(a$alpha) / a$u, log = TRUE),
      lcdf = \(q, a, lower) stats::pexp(q, -log(a$alpha) / a$u, lower.tail = lower, log.p = TRUE)),
    dpc_prec = list(logd = \(x, a) {
      if (x <= 0) return(-Inf)
      l <- -log(a$alpha) / a$u
      log(l / 2) - 1.5 * log(x) - l / sqrt(x)
    }),
    dflat = list(logd = \(x, a) 0),
    dhalfflat = list(logd = \(x, a) if (x > 0) 0 else -Inf),
    dbern = list(logd = \(x, a) stats::dbinom(x, 1, a$prob, log = TRUE)),
    dbin = list(logd = \(x, a) stats::dbinom(x, a$size, a$prob, log = TRUE)),
    dpois = list(logd = \(x, a) stats::dpois(x, a$lambda, log = TRUE)),
    dnegbin = list(logd = \(x, a) stats::dnbinom(x, size = a$size, prob = a$prob, log = TRUE)),
    dzipois = list(logd = \(x, a) log((x == 0) * a$zi + (1 - a$zi) * stats::dpois(x, a$lambda))),
    dbern_logit = list(logd = \(x, a) if (!int(x, 0, 1)) -Inf else stats::plogis(a$eta, lower.tail = x == 1, log.p = TRUE)),
    dbern_probit = list(logd = \(x, a) if (!int(x, 0, 1)) -Inf else stats::pnorm(a$eta, lower.tail = x == 1, log.p = TRUE)),
    dbern_cloglog = list(logd = \(x, a) if (!int(x, 0, 1)) -Inf else if (x == 1) log(-expm1(-exp(a$eta))) else -exp(a$eta)),
    dpois_log = list(logd = \(x, a) stats::dpois(x, exp(a$log_lambda), log = TRUE)),
    # u = tau * asinh(z) - nu, sinh(u) ~ N(0, 1)
    dshash = list(logd = \(x, a) {
      z <- (x - a$mu) / a$sigma
      u <- a$tau * asinh(z) - a$nu
      stats::dnorm(sinh(u), log = TRUE) + abs(u) + log1p(exp(-2 * abs(u))) - log(2) + log(a$tau) -
        0.5 * log1p(z^2) - log(a$sigma)
    }, lcdf = \(q, a, lower) {
      stats::pnorm(sinh(a$tau * asinh((q - a$mu) / a$sigma) - a$nu), lower.tail = lower, log.p = TRUE)
    }),
    dald = list(logd = \(x, a) {
      u <- (x - a$mu) / a$sigma
      log(a$tau * (1 - a$tau) / a$sigma) - u * (a$tau - (u < 0))
    }, lcdf = \(q, a, lower) {
      u <- (q - a$mu) / a$sigma
      if (u <= 0) {
        l <- log(a$tau) + (1 - a$tau) * u
        if (lower) l else log1p(-exp(l))
      } else {
        l <- log1p(-a$tau) - a$tau * u
        if (lower) log1p(-exp(l)) else l
      }
    }),
    dloglik = list(logd = \(x, a) a$ll),
    # Response distributions with vector arguments
    dcat = list(vec = "prob", logd = \(x, a) {
      if (any(a$prob < 0)) stop("a probability is negative", call. = FALSE)
      if (!int(x, 1, length(a$prob))) -Inf else log(a$prob[x]) - log(sum(a$prob))
    }),
    dcatlogit = list(vec = "z", logd = \(x, a) if (!int(x, 1, length(a$z))) -Inf else a$z[x] - lse(a$z)),
    dordlogit = list(vec = "cut", logd = \(x, a) ordinal(x, a$eta, a$cut, stats::plogis)),
    dordprobit = list(vec = "cut", logd = \(x, a) ordinal(x, a$eta, a$cut, stats::pnorm)),
    dpcm = list(vec = "cut", logd = \(x, a) {
      z <- cumsum(c(0, a$disc * (a$eta - a$cut)))
      if (!int(x, 1, length(z))) -Inf else z[x] - lse(z)
    }),
    dtppcm = list(vec = c("cut", "disc"), logd = \(x, a) {
      if (length(a$disc) != length(a$cut)) stop("`disc` and the steps have different lengths", call. = FALSE)
      z <- cumsum(c(0, a$disc * (a$eta - a$cut)))
      if (!int(x, 1, length(z))) -Inf else z[x] - lse(z)
    })
  )
})

# Multivariate distributions: x is a vector or a matrix
ref_mv_dists <- local({
  logdet <- function(m, what) {
    if (!isTRUE(all.equal(m, t(m), tolerance = 1e-8))) stop(sprintf("%s is not symmetric", what), call. = FALSE)
    ch <- tryCatch(chol(m), error = function(e) stop(sprintf("%s is not positive definite", what), call. = FALSE))
    2 * sum(log(diag(ch)))
  }
  lmgamma <- function(a, p) p * (p - 1) / 4 * log(pi) + sum(lgamma(a + (1 - seq_len(p)) / 2))
  list(
    ddirch = \(x, a) {
      if (length(a$alpha) != length(x)) stop("`alpha` has the wrong length", call. = FALSE)
      if (any(x <= 0) || abs(sum(x) - 1) > 1e-8) return(-Inf)
      lgamma(sum(a$alpha)) - sum(lgamma(a$alpha)) + sum((a$alpha - 1) * log(x))
    },
    dmnorm = \(x, a) {
      cov <- as.matrix(a$cov)
      if (length(a$mean) != length(x) || nrow(cov) != length(x)) stop("the mean or covariance has the wrong size", call. = FALSE)
      r <- x - a$mean
      -0.5 * (length(x) * log(2 * pi) + logdet(cov, "the covariance") + sum(r * solve(cov, r)))
    },
    dwish = \(x, a) {
      p <- nrow(x)
      (a$df - p - 1) / 2 * logdet(x, "the matrix") - sum(diag(solve(a$scale, x))) / 2 - a$df * p / 2 * log(2) -
        a$df / 2 * logdet(a$scale, "the scale matrix") - lmgamma(a$df / 2, p)
    },
    dinvwish = \(x, a) {
      p <- nrow(x)
      a$df / 2 * logdet(a$scale, "the scale matrix") - (a$df + p + 1) / 2 * logdet(x, "the matrix") -
        sum(diag(a$scale %*% solve(x))) / 2 - a$df * p / 2 * log(2) - lmgamma(a$df / 2, p)
    }
  )
})

# log(F(hi) - F(lo)): lcdf(q, lower) is log F or log(1 - F). When both are in the right tail, subtract right tails
ref_log_mass <- function(lcdf, lo, hi) {
  if (lo >= hi) return(-Inf)
  if (lo == -Inf) return(if (hi == Inf) 0 else lcdf(hi, TRUE))
  if (hi == Inf) return(lcdf(lo, FALSE))
  right <- lcdf(lo, TRUE) > log(0.5)
  big <- if (right) lcdf(lo, FALSE) else lcdf(hi, TRUE)
  small <- if (right) lcdf(hi, FALSE) else lcdf(lo, TRUE)
  if (big == -Inf) return(-Inf)
  big + log(-expm1(small - big))
}

#' Joint log density of a compiled model, row by row
#'
#' A slow and strict evaluation of the joint log density that a compiled model
#' describes. It reads the IR one row at a time, with its own table of
#' densities, and shares no code with the engines. Use it as the reference when
#' you test an engine: at the same parameter values the engine must give the
#' same number.
#'
#' The density is on the natural scale of the parameters. No Jacobian of a
#' transformation is added, and nothing is integrated out. Every normalizing
#' constant is included, also the probability of the truncation interval
#' (`lower =`, `upper =`, `half_normal()`). `flat()` and `half_flat()` count as 0.
#' Values censored with `censor()` count as the probability of their interval.
#' Rows whose observed value is `NA` count as 0 when no other row reads that value.
#'
#' The function covers the distributions of `dsl_dist_table()`. It stops, with the
#' name of the row, when a value is missing, when an argument has the wrong
#' length or is not a number, and for a function that it does not know.
#'
#' @param ir A model from [ir_compile()].
#' @param values Named list with the values of the unknown variables, each in
#'   the shape of the variable. Deterministic variables are computed; values
#'   given for them are not used. Observed data come from the IR.
#' @param by `"total"` for one number, `"row"` for a data frame with one line
#'   per `~` row.
#' @return A number, or a data frame with the columns `node`, `kind` (`"prior"`
#'   or `"lik"`), `dist` and `logdens`.
#' @examples
#' m <- jaba_model({
#'   b ~ normal(0, 2)
#'   s ~ half_normal(1)
#'   y ~ normal(b * x, s) |> manifest()
#' })
#' d <- list(x = c(-1, 0, 1), y = c(-0.8, 0.1, 1.3))
#' ir <- ir_compile(dsl_translate(m, d)$code, d)
#' ir_logjoint(ir, list(b = 1, s = 0.5))
#' ir_logjoint(ir, list(b = 1, s = 0.5), by = "row")
#' @export
ir_logjoint <- function(ir, values, by = c("total", "row")) {
  by <- match.arg(by)
  if (!is.list(ir) || is.null(ir$decls) || is.null(ir$inputs)) {
    stop("ir_logjoint: `ir` must come from ir_compile()", call. = FALSE)
  }
  if (!is.list(values) || (length(values) > 0L && (is.null(names(values)) || any(!nzchar(names(values)))))) {
    stop("ir_logjoint: `values` must be a named list, such as list(b = 0, s = 1)", call. = FALSE)
  }
  bad <- setdiff(names(values), names(ir$vars))
  if (length(bad) > 0L) stop(sprintf("ir_logjoint: the model has no variable `%s`", bad[1]), call. = FALSE)

  n_rows <- ir_n_rows(ir)
  row_name <- unlist(lapply(ir$decls, ir_node_names), use.names = FALSE)
  row_of <- function(g) list(d = ir$decls[[ir$row_decl[g]]], r = g - ir$gid0[ir$row_decl[g]])
  elems <- vector("list", n_rows)
  for (v in names(ir$def)) {
    sp <- split(seq_along(ir$def[[v]]), ir$def[[v]])
    elems[as.integer(names(sp))] <- sp
  }

  # Values: observed data as in the data; all other elements come from values
  fun_env <- list2env(ir_ref_funs(), parent = asNamespace("stats"))
  env <- list2env(ir$inputs, parent = fun_env)
  det_vars <- unique(vapply(Filter(\(d) d$type == "determ", ir$decls), `[[`, character(1), "target"))
  for (v in names(ir$vars)) {
    x <- ir$vars[[v]]
    out <- if (length(x$dims) > 1L) array(NA_real_, x$dims) else rep(NA_real_, x$dims)
    given <- values[[v]]
    if (!is.null(given)) {
      if (!is.numeric(given) || length(given) != length(out)) {
        stop(sprintf("ir_logjoint: `%s` needs %s numbers", v, paste(x$dims, collapse = " x ")), call. = FALSE)
      }
      out[] <- as.numeric(given)
    }
    if (x$data) {
      raw <- as.numeric(unlist(ir$inputs[[v]], use.names = FALSE))
      seen <- !is.na(raw)
      if (!is.null(given) && any(out[seen] != raw[seen], na.rm = TRUE)) {
        stop(sprintf("ir_logjoint: `%s` is data; leave it out of `values`", v), call. = FALSE)
      }
      out[seen] <- raw[seen]
    }
    # Deterministic elements are computed by the model
    if (v %in% det_vars) {
      d <- ir$def[[v]]
      out[!is.na(d) & !ir$row_stoch[ifelse(is.na(d), 1L, d)]] <- NA_real_
    }
    assign(v, out, envir = env)
  }

  known <- c(names(ir$inputs), names(ir$vars))
  for (d in ir$decls) {
    miss <- setdiff(all.vars(d$rhs), c(known, d$index_names))
    if (length(miss) > 0L) stop(sprintf("ir_logjoint: `%s` in %s has no value", miss[1], deparse1(d$code)), call. = FALSE)
  }
  frame_of <- function(rw) {
    list2env(as.list(stats::setNames(as.numeric(rw$d$grid[rw$r, ]), rw$d$index_names)), parent = env)
  }
  ev <- function(e, fr, what, g, len = NULL, na_ok = FALSE) {
    v <- tryCatch(eval(e, fr), error = function(err) {
      stop(sprintf("ir_logjoint: cannot evaluate %s of `%s`: %s", what, row_name[g], conditionMessage(err)), call. = FALSE)
    })
    if (is.logical(v)) v <- v + 0
    if (!is.numeric(v)) stop(sprintf("ir_logjoint: %s of `%s` is not a number", what, row_name[g]), call. = FALSE)
    if (!is.null(len) && length(v) != len) {
      stop(sprintf("ir_logjoint: %s of `%s` has %d values; it must have %d: %s", what, row_name[g], length(v), len, deparse1(e)),
        call. = FALSE)
    }
    if (!na_ok && anyNA(v)) {
      need <- ir_ref_missing(e, fr, ir)
      stop(sprintf("ir_logjoint: %s of `%s` is not a number%s: %s", what, row_name[g],
        if (length(need) > 0L) sprintf(" (give `%s` in `values`)", need[1]) else "", deparse1(e)), call. = FALSE)
    }
    v
  }

  det <- which(!ir$row_stoch)
  if (length(det) > 0L) {
    for (g in det[ir_topo_order(ir, det)]) {
      rw <- row_of(g)
      el <- elems[[g]]
      x <- env[[rw$d$target]]
      x[el] <- as.vector(ev(rw$d$rhs, frame_of(rw), "the value", g, len = length(el)))
      assign(rw$d$target, x, envir = env)
    }
  }

  # The distribution of one stochastic row: the values of its arguments, and logd / lcdf
  dist_of <- function(g) {
    rw <- row_of(g)
    fr <- frame_of(rw)
    args <- ir_dist_args(rw$d)
    sc <- ref_dists[[rw$d$dist]] %||% registered[[rw$d$dist]]
    if (is.null(sc) && is.null(ref_mv_dists[[rw$d$dist]])) {
      stop(sprintf("ir_logjoint: the distribution %s() of `%s` is not supported", rw$d$dist, row_name[g]), call. = FALSE)
    }
    vals <- lapply(stats::setNames(names(args), names(args)), \(a) {
      ev(args[[a]], fr, sprintf("the argument `%s`", a), g, len = if (is.null(sc) || a %in% sc$vec) NULL else 1L)
    })
    list(rw = rw, fr = fr, args = vals, sc = sc)
  }
  read_elems <- split(ir$reads$elem, ir$reads$var)
  interval_vars <- unique(vapply(Filter(\(d) identical(d$dist, "dinterval"), ir$decls), \(d) d$refs[[2]]$var, character(1)))

  stoch <- which(ir$row_stoch)
  logdens <- vapply(stoch, \(g) {
    rw <- row_of(g)
    v <- rw$d$target
    el <- elems[[g]]
    x <- env[[v]][el]
    if (identical(rw$d$dist, "dinterval")) return(ref_interval(ir, g, rw, frame_of(rw), x, ev, dist_of, elems))
    if (anyNA(x)) {
      if (ir$vars[[v]]$data && all(is.na(x)) && (v %in% interval_vars || !any(el %in% read_elems[[v]]))) return(0)
      stop(sprintf("ir_logjoint: `%s` has no value; give `%s` in `values`", row_name[g], v), call. = FALSE)
    }
    p <- dist_of(g)
    safe <- function(expr) tryCatch(suppressWarnings(expr), error = function(err) {
      stop(sprintf("ir_logjoint: `%s`: %s", row_name[g], conditionMessage(err)), call. = FALSE)
    })
    if (is.null(p$sc)) {
      if (rw$d$dist %in% c("dwish", "dinvwish")) x <- matrix(x, sqrt(length(x)))
      out <- safe(ref_mv_dists[[rw$d$dist]](x, p$args))
    } else {
      if (length(x) != 1L) stop(sprintf("ir_logjoint: `%s` has %d elements but %s() gives one number", row_name[g], length(x), rw$d$dist), call. = FALSE)
      out <- safe(p$sc$logd(x, p$args))
      if (rw$d$truncated) {
        lo <- ev(rw$d$rhs$lower_, p$fr, "the lower bound", g, len = 1L)
        hi <- ev(rw$d$rhs$upper_, p$fr, "the upper bound", g, len = 1L)
        if (is.null(p$sc$lcdf)) {
          stop(sprintf("ir_logjoint: truncation of %s() (`%s`) is not supported", rw$d$dist, row_name[g]), call. = FALSE)
        }
        if (lo >= hi) stop(sprintf("ir_logjoint: the lower bound of `%s` is not below the upper bound", row_name[g]), call. = FALSE)
        out <- if (x < lo || x > hi) -Inf else out - safe(ref_log_mass(\(q, lower) p$sc$lcdf(q, p$args, lower), lo, hi))
      }
    }
    if (length(out) != 1L || is.na(out)) {
      stop(sprintf("ir_logjoint: the log density of `%s` is not a number; check its arguments (%s)", row_name[g],
        paste(sprintf("%s = %s", names(p$args), vapply(p$args, \(a) paste(format(a, digits = 4), collapse = " "), "")), collapse = ", ")),
      call. = FALSE)
    }
    out
  }, numeric(1))
  if (by == "total") return(sum(logdens))
  kd <- ir$row_decl[stoch]
  data.frame(node = row_name[stoch], kind = vapply(ir$decls, `[[`, "", "kind")[kd],
    dist = vapply(ir$decls, `[[`, "", "dist")[kd], logdens = logdens)
}

# A dinterval row: when the response has a value, check that it is in the interval; when it is censored (NA), the
# probability that the distribution of the response falls in the interval
ref_interval <- function(ir, g, rw, fr, code, ev, dist_of, elems) {
  args <- ir_dist_args(rw$d)
  cuts <- ev(args$c, fr, "the limits", g)
  t_val <- ev(args$t, fr, "the response", g, len = 1L, na_ok = TRUE)
  lo <- c(-Inf, cuts)[code + 1]
  hi <- c(cuts, Inf)[code + 1]
  if (!is.na(t_val)) return(if (t_val >= lo && t_val <= hi) 0 else -Inf)
  ref <- rw$d$refs[[2]]
  el <- ir_ref_elems(ref, ir$vars[[ref$var]]$dims, rw$d$n_rows)$elem[rw$r]
  p <- dist_of(ir$def[[ref$var]][el])
  if (is.null(p$sc$lcdf) || p$rw$d$truncated) {
    stop(sprintf("ir_logjoint: censoring of %s() is not supported", p$rw$d$dist), call. = FALSE)
  }
  ref_log_mass(\(q, lower) p$sc$lcdf(q, p$args, lower), lo, hi)
}

# The variables that an expression reads but that have no value (for error messages)
ir_ref_missing <- function(e, fr, ir) {
  vars <- intersect(all.vars(e), names(ir$vars))
  vars[vapply(vars, \(v) anyNA(get(v, envir = fr)), logical(1))]
}

# Functions: the built-in functions of the IR, the functions registered by the user, and the lpdf_*, log_mix and log_mix_k
# used when mixture() is expanded (rewritten here)
ir_ref_funs <- function() {
  mix <- function(lw, lps) {
    v <- lw + lps
    m <- max(v)
    if (!is.finite(m)) m else m + log(sum(exp(v - m)))
  }
  one <- function(v) {
    if (length(v) != 1L) stop("a mixture component does not give one number", call. = FALSE)
    v
  }
  lp <- lapply(c(ref_dists, registered_distributions()), \(ds) function(x, ...) one(ds$logd(x, list(...))))
  names(lp) <- paste0("lpdf_", names(lp))
  utils::modifyList(c(ir_builtin_funs, lp), c(list(
    inprod = \(a, b) {
      if (length(a) != length(b)) stop(sprintf("inprod() of %d and %d numbers", length(a), length(b)), call. = FALSE)
      sum(a * b)
    },
    log_mix = \(p, a, b) mix(log(c(one(p), 1 - p)), c(one(a), one(b))),
    log_mix_k = \(w, ...) {
      lps <- vapply(list(...), one, numeric(1))
      if (length(w) != length(lps)) stop("the mixture weights have the wrong length", call. = FALSE)
      mix(log(w), lps)
    }
  ), getOption("jaba.graph.custom_funs", list())))
}
