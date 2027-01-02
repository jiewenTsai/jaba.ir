# The basis of a smooth curve (P-spline) -----------------------------------------------------------------
#
# Curve = a straight line + the bends. The prior of a P-spline is on the second differences of neighbouring coefficients,
# D beta ~ N(0, sd^2), which equals beta = straight line + P u, P = D'(DD')^-1, with u ~ N(0, sd^2) independent of each
# other. So it is enough to put two pieces of data into the model:
# line (the standardized x) and wiggle (the columns of B P after removing the mean and the straight line). The weights are
# an ordinary normal vector, and the engines need no new prior.
# wiggle is then rotated to its principal axes and scaled: the weights are still independent, and the standard deviation
# is the typical distance of the curve from the straight line.

#' A smooth curve for a covariate
#'
#' `smooth_basis()` makes the data for a smooth curve of an observed covariate
#' (age, time, position). The curve is a straight line plus bends:
#' `slope * line + wiggle %*% w`. The bends have the prior
#' `w ~ normal(0, curve_sd, dim = K)`, and `curve_sd` is learned from the data,
#' so the data decide how much the curve bends. This is a P-spline (cubic
#' B-splines with a penalty on the second differences of the weights).
#'
#' @section How to write the model:
#' Four lines make the curve: slope, SD, weights, curve. See the examples.
#'
#' * `curve_sd` is the typical distance of the curve from a straight line, in
#'   the unit of the curve.
#' * `curve_sd ~ gamma(2, 2)` is for logits, for an ability with SD 1, or for
#'   log time. If the curve is in another unit, use `gamma(2, 2 / S)`, where
#'   `S` is the SD of the response. For a response with mean `M` and SD `S`:
#'   `level ~ normal(M, 5 * S)`, `slope ~ normal(0, S)`,
#'   `curve_sd ~ gamma(2, 2 / S)`, `sigma ~ half_normal(S)`.
#' * `gamma(2, 2)` never gives exactly 0, so a true straight line keeps a
#'   little bend. To test linearity, compare the models with and without `w`.
#'   With `half_normal(1)` the estimate can be exactly 0.
#' * `|> laplace()` says that the weights are integrated out before the other
#'   parameters are estimated. Without it, `w` and `curve_sd` are estimated
#'   together, and `curve_sd` is then too small or 0. A Gibbs sampler draws
#'   the weights with or without it.
#' * The curve has mean 0 over the values of `x`. Give the response a `level`.
#'   In an item response model the item parameters hold the level.
#' * Give one value of `x` per unit that the curve belongs to: one age per
#'   person for a curve on ability, not one per response.
#' * With few data per bend use `gibbs()` of jaba.rcpp. This holds
#'   for small samples of any kind, not only for binary responses. The prior
#'   and the mode both pull `curve_sd` down when the data say little about
#'   it, and the band is then too narrow. For a wave of 3 periods the 95%
#'   band of `ecm()` contained the curve 63% of the time with 30 normal
#'   responses (`gibbs()`: 77%), and 96% with 300. In small samples also
#'   fit again with a larger starting value of `curve_sd` (`init`) and
#'   compare the objective: there can be two maxima.
#'
#' @section The size of `k`:
#' `k` is an upper limit for how much the curve can bend, not the amount. 20
#' is enough for about 4 periods of a wave. Raise it when the data support
#' more. The same `x` twice is no problem. For a covariate with few levels and
#' many rows, make the basis of the levels and write `curve[level]`.
#'
#' @section New values of `x`:
#' The curve is defined on `range`. `predict()` and `smooth_curve()` stop
#' outside it. To see the curve further out, make the basis with a wider
#' `range` and fit again. The band then gets wider where there are no data.
#'
#' @section One curve per group:
#' `by` gives every group its own weights. The data also need
#' `curve_id = basis$curve_id`, the group of each unit and the number of
#' groups `G`:
#'
#' ```
#' level    ~ normal(0, 5, dim = G)
#' slope    ~ normal(0, 1, dim = G)
#' curve_sd ~ gamma(2, 2, dim = G)          # or one curve_sd for all groups
#' w        ~ normal(0, curve_sd[curve_id], dim = K) |> laplace()
#' curve   <- level[group] + slope[group] * line + wiggle %*% w
#' ```
#'
#' Without a level per group, the difference in level is pushed into the
#' curves. `line` and `wiggle` are centred over all units together, so the
#' curve of one group need not have mean 0 in that group.
#'
#' @section Several measurements per person:
#' For a growth curve add an effect per person to the curve. With one row of
#' `line` and `wiggle` per occasion:
#'
#' ```
#' u_sd     ~ gamma(2, 2)
#' u        ~ normal(0, u_sd, dim = N) |> laplace()
#' theta    ~ normal(u[person] + curve, 1, dim = O) |> quadrature()
#' ```
#'
#' `ecm()` integrates `u` out together with `w`. Without `laplace()`,
#' `u_sd` goes to 0. With more than about 100 persons `gibbs()` is much
#' faster.
#'
#' @section Estimates of the SD:
#' `ecm()` and jaba.torch give the mode of `curve_sd` (0.263 in the first example),
#' `gibbs()` the posterior mean, which is larger. The curves agree
#' closely; the SDs do not have to.
#'
#' @param x Numbers, one per unit that the curve belongs to.
#' @param k Number of B-splines, a whole number of 5 or more.
#' @param range Two numbers that contain all of `x`. The curve is defined
#'   there. By default the range of `x`.
#' @param by Optional group 1, 2, ..., G of every value of `x`: one curve per
#'   group.
#' @param object Output of `smooth_basis()`.
#' @param newx New values of `x`, inside `range`.
#' @param ... Not used.
#' @return `smooth_basis()` gives an object with `line` (`(x - mean) / sd`),
#'   `wiggle` (a matrix with one row per value of `x` and `K` columns), `K`,
#'   with `by` also `curve_id` (the group of each column), and what is needed
#'   for new `x`. `predict()` gives a list with `line` and `wiggle`.
#' @references
#' Eilers, P. H. C., and Marx, B. D. (1996). Flexible smoothing with B-splines
#' and penalties. *Statistical Science*, 11(2), 89-121.
#' @examples
#' set.seed(1)
#' age <- runif(300, 6, 18)
#' y <- 1 + 0.8 * sin((age - 6) / 12 * 1.5 * pi) + rnorm(300, 0, 0.5)
#' sm <- smooth_basis(age)
#' sm
#'
#' # a curve on a response
#' m1 <- jaba_model({
#'   level    ~ normal(0, 5)
#'   slope    ~ normal(0, 1)
#'   curve_sd ~ gamma(2, 2)                                # typical distance of the curve from a straight line
#'   sigma    ~ half_normal(1)
#'   w        ~ normal(0, curve_sd, dim = K) |> laplace()  # the bends, integrated out
#'   curve   <- level + slope * line + wiggle %*% w
#'   y        ~ normal(curve, sigma) |> manifest()
#' })
#' dat <- list(y = y, line = sm$line, wiggle = sm$wiggle, K = sm$K)
#' \dontrun{
#' # needs the package jaba.rcpp
#' fit <- fit(jaba_graph(m1, dat) |> integrate_out(w), jaba.rcpp::ecm())
#' cv <- smooth_curve(fit, sm)
#' matplot(cv$x, cv[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1,
#'   xlab = "age", ylab = "curve")
#' }
#'
#' # a curve of ability on age in a 2PL: one age per person
#' m2 <- jaba_model({
#'   a ~ lognormal(0, 0.5, dim = J)
#'   d ~ normal(0, 2, dim = J)
#'   slope    ~ normal(0, 1)
#'   curve_sd ~ gamma(2, 2)
#'   w        ~ normal(0, curve_sd, dim = K) |> laplace()
#'   curve   <- slope * line + wiggle %*% w                # no level: d holds it
#'   theta    ~ normal(curve, 1, dim = N) |> quadrature()
#'   y        ~ bernoulli(logit = a[item] * theta[person] + d[item]) |> manifest()
#' })
#' @export
smooth_basis <- function(x, k = 20, range = NULL, by = NULL) {
  fail <- function(...) stop("smooth_basis: ", sprintf(...), call. = FALSE)
  if (inherits(x, c("Date", "POSIXt", "difftime"))) fail("`x` is a %s. Give numbers: smooth_basis(as.numeric(x))", class(x)[1])
  if (!is.numeric(x)) fail("`x` must be numeric. For categories write one parameter per level: b[group]")
  bad <- which(!is.finite(x))
  if (length(bad) > 0) {
    fail(paste("%d of the %d values of `x` are missing or infinite (first at position %d). Leave these units out of all the data,",
      "number the other units again from 1, and make the basis from them"), length(bad), length(x), bad[1])
  }
  x <- as.numeric(x)
  m <- length(unique(x))
  if (m < 4) {
    fail("`x` has %d different values; a curve needs at least 4. Write a straight line, or one parameter per value: b[level]", m)
  }
  if (!is.numeric(k) || length(k) != 1 || !is.finite(k) || k != round(k) || k < 5) fail("`k` must be one whole number, 5 or more")
  seen <- base::range(x)
  if (is.null(range)) range <- seen
  # Copying the printed range (which is rounded) also works
  slack <- 1e-6 * diff(seen)
  if (!is.numeric(range) || length(range) != 2 || !all(is.finite(range)) || min(range) > seen[1] + slack || max(range) < seen[2] - slack) {
    fail("`range` must be two numbers that contain all of `x` (%s to %s)", smooth_number(seen[1], seen), smooth_number(seen[2], seen))
  }
  range <- base::range(range, seen)
  if (!is.null(by)) {
    if (length(by) != length(x)) fail("`by` has %d values and `x` has %d", length(by), length(x))
    if (!is.numeric(by) || anyNA(by) || !setequal(by, seq_len(max(1, by)))) {
      fail("`by` must be whole numbers 1, 2, ... without missing values. For labels use by = as.integer(factor(group))")
    }
  }
  lim <- sort(as.numeric(range))
  # The knots are the same as for bs = "ps" in mgcv: the range is widened by 0.1% on both sides, equally spaced
  wide <- lim + c(-1, 1) * diff(lim) * 0.001
  b <- list(k = as.integer(k), range = lim, knots = wide[1] + diff(wide) / (k - 3) * (-3:k), centre = mean(x), scale = stats::sd(x))
  D <- diff(diag(k), differences = 2)
  b$P <- t(D) %*% solve(tcrossprod(D))
  L <- cbind(1, (x - b$centre) / b$scale)
  Z <- splines::splineDesign(b$knots, x, 4) %*% b$P
  b$A <- qr.coef(qr(L), Z)
  # Principal axes and scale: the mean of the row sums of squares is 1. The sign of each column follows the element with the
  # largest absolute value.
  # Always keep k - 2 columns (also when there are fewer values of x): a column that is 0 in the data is not 0 between the
  # observed values and at the edges of the range
  s <- svd(Z - L %*% b$A, nu = 0, nv = ncol(Z))
  V <- s$v
  V <- sweep(V, 2, sign(V[cbind(max.col(t(abs(V)), "first"), seq_len(ncol(V)))]), "*")
  b$R <- V / sqrt(sum(s$d^2) / length(x))
  if (!is.null(by)) b$G <- as.integer(max(by))
  out <- c(smooth_columns(b, x, by), list(K = ncol(b$R) * (b$G %||% 1L)))
  if (!is.null(by)) out$curve_id <- rep(seq_len(b$G), each = ncol(b$R))
  structure(c(out, b, list(n = length(x))), class = "smooth_basis")
}

# Print the numbers of the range: with enough digits that the error of copying them back is less than one millionth of the
# range
smooth_number <- function(v, lim) {
  format(v, digits = min(15, max(7, 7 + ceiling(log10(max(abs(lim)) / diff(lim))))))
}

# line and wiggle at x. With groups, each group takes k - 2 columns, and the columns of other groups are 0
smooth_columns <- function(b, x, by = NULL) {
  L <- cbind(1, (x - b$centre) / b$scale)
  W <- (splines::splineDesign(b$knots, x, 4) %*% b$P - L %*% b$A) %*% b$R
  if (!is.null(b$G)) {
    m <- ncol(W)
    Z <- matrix(0, length(x), m * b$G)
    for (g in unique(by)) Z[by == g, (g - 1) * m + seq_len(m)] <- W[by == g, ]
    W <- Z
  }
  list(line = L[, 2], wiggle = W)
}

#' @rdname smooth_basis
#' @export
predict.smooth_basis <- function(object, newx, by = NULL, ...) {
  fail <- function(...) stop("smooth_basis: ", sprintf(...), call. = FALSE)
  if (!is.numeric(newx) || length(newx) == 0 || !all(is.finite(newx))) {
    fail("the new `x` must be one or more finite numbers, without missing values")
  }
  lim <- object$range
  slack <- 1e-6 * diff(lim)
  out <- newx[newx < lim[1] - slack | newx > lim[2] + slack]
  if (length(out) > 0) {
    # The suggested range is rounded outward, so it can be copied as it is
    need <- base::range(lim, newx)
    unit <- 10^(floor(log10(diff(need))) - 2)
    need <- signif(c(floor(need[1] / unit + 1e-9), ceiling(need[2] / unit - 1e-9)) * unit, 10)
    fail("the curve is defined from %s to %s, and %s is outside. Make the basis with range = c(%s, %s) and fit again",
      smooth_number(lim[1], lim), smooth_number(lim[2], lim), smooth_number(out[1], lim), format(need[1], digits = 10),
      format(need[2], digits = 10))
  }
  if (is.null(object$G)) return(smooth_columns(object, as.numeric(newx)))
  if (!is.numeric(by) || !length(by) %in% c(1L, length(newx)) || !all(by %in% seq_len(object$G))) {
    fail("this basis has one curve per group. Give `by`: the group of every new `x`, from 1 to %d", object$G)
  }
  smooth_columns(object, as.numeric(newx), rep_len(by, length(newx)))
}

#' @export
print.smooth_basis <- function(x, ...) {
  cat(sprintf("smooth basis: %d values from %s to %s, %s1 line + %d wiggle columns\n", x$n,
    smooth_number(x$range[1], x$range), smooth_number(x$range[2], x$range), if (is.null(x$G)) "" else sprintf("%d curves, ", x$G), x$K))
  invisible(x)
}

#' The curve of a fit, with its band
#'
#' `smooth_curve()` puts the estimated slope and weights back on the axis of
#' the covariate: `slope * line + wiggle %*% w`, with a standard error and
#' an interval at every point. The curve has mean 0 over the units of the data.
#' A level of the model (`level`, or item parameters) is not included.
#'
#' The band contains the uncertainty of `curve_sd` too. When `curve_sd` is
#' estimated as 0, the curve is a straight line and the band ignores that a
#' bend is possible.
#'
#' @param fit A fit from `ecm()` or `gibbs()` (package jaba.rcpp), a
#'   matrix of draws whose column names are the parameters (`slope`, `w[1]`,
#'   ...), or a list with `estimate` (a named vector) and `vcov` (its
#'   covariance matrix, in the same order).
#' @param basis The [smooth_basis()] of this curve.
#' @param slope,w Names of the slope and of the weights in the model.
#' @param at Values of `x`; by default 101 points over the range of the basis.
#' @param level Probability of the interval.
#' @param ... Not used.
#' @return A data frame with `x`, `by` (only with groups; every group at every
#'   `x`), `curve`, `se`, `lower` and `upper`. From draws these are the mean,
#'   the SD and quantiles of the curve; otherwise the estimate, its standard
#'   error and a normal interval.
#' @examples
#' b <- smooth_basis(6:18, k = 6)
#' est <- c(slope = 0.5, "w[1]" = 0.2, "w[2]" = 0, "w[3]" = -0.1, "w[4]" = 0)
#' smooth_curve(list(estimate = est, vcov = diag(0.01, 5)), b, at = c(7, 10, 13))
#' @export
smooth_curve <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) UseMethod("smooth_curve")

#' @rdname smooth_curve
#' @export
smooth_curve.default <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) {
  fail <- function(...) stop("smooth_curve: ", sprintf(...), call. = FALSE)
  if (!inherits(basis, "smooth_basis")) fail("`basis` must come from smooth_basis()")
  if (!is.numeric(level) || length(level) != 1 || !isTRUE(level > 0 && level < 1)) fail("`level` must be one number between 0 and 1")
  is_draws <- is.matrix(fit) && is.numeric(fit)
  if (!is_draws && !(is.list(fit) && is.numeric(fit$estimate) && is.matrix(fit$vcov))) {
    fail("`fit` must be a fit, a matrix of draws, or list(estimate = , vcov = )")
  }
  nm <- if (is_draws) colnames(fit) else names(fit$estimate)
  if (is.null(nm)) fail("the %s need the names of the parameters", if (is_draws) "draws need column names:" else "estimates")
  if (!is_draws && !identical(dim(fit$vcov), rep(length(nm), 2))) fail("`vcov` must have one row and one column per estimate")
  # The positions of parameter v: v, or v[1], v[2], ...
  find <- function(v) {
    if (v %in% nm) return(match(v, nm))
    n <- sum(startsWith(nm, paste0(v, "[")))
    if (n == 0) fail("the fit has no parameter `%s`. Give the names used in the model: slope =, w =", v)
    match(sprintf("%s[%d]", v, seq_len(n)), nm)
  }
  j_slope <- find(slope)
  j_w <- find(w)
  if (length(j_w) != basis$K) {
    fail("`%s` has %d elements and the basis has %d columns. Is this the basis of this curve?", w, length(j_w), basis$K)
  }
  G <- basis$G %||% 1L
  if (!length(j_slope) %in% c(1L, G)) {
    fail("`%s` has %d elements and the basis has %d line%s", slope, length(j_slope), G, if (G > 1) "s" else "")
  }
  at <- at %||% seq(basis$range[1], basis$range[2], length.out = 101)
  x <- rep(at, G)
  by <- rep(seq_len(G), each = length(at))
  p <- stats::predict(basis, x, by = if (is.null(basis$G)) NULL else by)
  # Each point is a linear combination of the slope and the weights
  S <- if (length(j_slope) == 1) matrix(p$line) else p$line * outer(by, seq_len(G), "==")
  A <- cbind(S, p$wiggle)
  j <- c(j_slope, j_w)
  tail <- (1 - level) / 2
  out <- if (is_draws) {
    D <- fit[, j, drop = FALSE] %*% t(A)
    q <- apply(D, 2, stats::quantile, probs = c(tail, 1 - tail), names = FALSE, na.rm = TRUE)
    data.frame(curve = colMeans(D), se = apply(D, 2, stats::sd), lower = q[1, ], upper = q[2, ])
  } else {
    curve <- drop(A %*% fit$estimate[j])
    se <- sqrt(pmax(rowSums((A %*% fit$vcov[j, j]) * A), 0))
    data.frame(curve = curve, se = se, lower = curve + stats::qnorm(tail) * se, upper = curve - stats::qnorm(tail) * se)
  }
  if (is.null(basis$G)) cbind(x = x, out) else cbind(x = x, by = by, out)
}
