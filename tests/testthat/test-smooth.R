# The basis of a smooth curve, and the curve (R/smooth.R)

test_that("the columns are centred, have no linear trend, and have the scale of the curve", {
  set.seed(1)
  x <- runif(300, 6, 18)
  b <- smooth_basis(x)
  expect_s3_class(b, "smooth_basis")
  expect_equal(c(b$K, dim(b$wiggle)), c(18, 300, 18))
  expect_lt(max(abs(colMeans(b$wiggle))), 1e-12)
  expect_equal(mean(rowSums(b$wiggle^2)), 1)
  expect_lt(max(abs(crossprod(b$line, b$wiggle))) / 300, 1e-12)
  expect_equal(c(mean(b$line), sd(b$line)), c(0, 1))
  p <- predict(b, x)
  expect_lt(max(abs(p$wiggle - b$wiggle), abs(p$line - b$line)), 1e-10)
  # The unit has no effect
  b2 <- smooth_basis(1000 + 365 * x)
  expect_lt(max(abs(b2$wiggle - b$wiggle), abs(b2$line - b$line)), 1e-8)
  expect_output(print(b), "smooth basis: 300 values from 6[.0-9]* to 1[78][.0-9]*, 1 line \\+ 18 wiggle columns")
})

test_that("the prior of the columns is the P-spline prior: independent second differences", {
  # beta = P u + straight line, so D beta = u. After the change of basis, wiggle w = B P (R w) minus a straight line,
  # D P R w = R w, and R'R is a multiple of the identity matrix
  b <- smooth_basis(seq(0, 1, length.out = 50), k = 9)
  D <- diff(diag(9), differences = 2)
  expect_equal(D %*% b$P, diag(7), ignore_attr = TRUE)
  expect_equal(crossprod(b$R), diag(b$R[, 1] %*% b$R[, 1] |> drop(), 7), ignore_attr = TRUE)
})

test_that("few different values keep all columns", {
  for (m in c(4, 5, 7)) {
    b <- smooth_basis(rep(seq_len(m), length.out = 60))
    expect_equal(b$K, 18)
    expect_equal(sum(colSums(b$wiggle^2) > 1e-20), m - 2)
  }
})

test_that("the REML curve is that of mgcv", {
  skip_if_not_installed("mgcv")
  set.seed(3)
  x <- runif(300)
  y <- sin(2 * pi * x) + rnorm(300, 0, 0.3)
  s <- mgcv::s
  for (k in c(10, 20, 40)) {
    b <- smooth_basis(x, k = k)
    L <- cbind(1, b$line)
    ZZ <- tcrossprod(b$wiggle)
    at <- function(p) {
      V <- exp(2 * p[1]) * ZZ + diag(exp(2 * p[2]), 300)
      R <- chol(V)
      Ly <- backsolve(R, cbind(y, L), transpose = TRUE)
      fit <- qr(Ly[, -1])
      list(R = R, reml = sum(log(diag(R))) + sum(log(abs(diag(qr.R(fit))))) + sum(qr.resid(fit, Ly[, 1])^2) / 2,
        beta = qr.coef(fit, Ly[, 1]))
    }
    o <- nlminb(c(-1, -1), \(p) at(p)$reml, control = list(rel.tol = 1e-14))
    a <- at(o$par)
    r <- y - L %*% a$beta
    curve <- L %*% a$beta + exp(2 * o$par[1]) * ZZ %*% backsolve(a$R, backsolve(a$R, r, transpose = TRUE))
    g <- mgcv::gam(y ~ s(x, bs = "ps", k = k), method = "REML", data = list(x = x, y = y, k = k))
    expect_lt(max(abs(curve - fitted(g))), 1e-5)
  }
})

test_that("one curve per group: the columns of the other groups are 0", {
  set.seed(4)
  x <- runif(40, 6, 18)
  g <- rep(1:2, 20)
  b <- smooth_basis(x, k = 8, by = g)
  one <- smooth_basis(x, k = 8)
  expect_equal(c(b$K, b$G), c(12, 2))
  expect_equal(b$curve_id, rep(1:2, each = 6))
  expect_true(all(b$wiggle[g == 1, 7:12] == 0) && all(b$wiggle[g == 2, 1:6] == 0))
  expect_equal(b$wiggle[g == 2, 7:12], one$wiggle[g == 2, ])
  expect_null(one$curve_id)
  p <- predict(b, x[1:3], by = c(2, 2, 1))
  expect_equal(p$wiggle[3, 1:6], one$wiggle[3, ])
  expect_error(predict(b, 7), "`by`")
  expect_error(predict(b, 7, by = 3), "`by`.*1 to 2")
  expect_output(print(b), "2 curves")
})

test_that("smooth_basis() says what is wrong", {
  expect_error(smooth_basis(c("a", "b")), "`x` must be numeric. For categories write one parameter per level: b[group]", fixed = TRUE)
  expect_error(smooth_basis(replace(runif(300), c(17, 40), c(NA, Inf))),
    "2 of the 300 values of `x` are missing or infinite (first at position 17)", fixed = TRUE)
  expect_error(smooth_basis(rep(1:3, 9)), "`x` has 3 different values; a curve needs at least 4. Write a straight line, or one parameter per value: b[level]", fixed = TRUE)
  for (k in list(4, 5.5, c(5, 6), "a", NA)) expect_error(smooth_basis(1:9, k = k), "`k` must be one whole number, 5 or more", fixed = TRUE)
  for (r in list(c(7, 18), 6, c(6, NA), "a")) {
    expect_error(smooth_basis(6:18, range = r), "`range` must be two numbers that contain all of `x` (6 to 18)", fixed = TRUE)
  }
  expect_error(smooth_basis(1:9, by = 1:3), "`by` has 3 values and `x` has 9", fixed = TRUE)
  for (g in list(c(NA, 1:8), rep(0:2, 3), rep(c(1, 3), length.out = 9), letters[1:9])) {
    expect_error(smooth_basis(1:9, by = g), "`by` must be whole numbers 1, 2, ... without missing values", fixed = TRUE)
  }
})

test_that("a new x outside the range stops, and `range` makes room for it", {
  b <- smooth_basis(6:18)
  expect_error(predict(b, c(7, 20)), "the curve is defined from 6 to 18, and 20 is outside. Make the basis with range = c(6, 20) and fit again", fixed = TRUE)
  expect_error(predict(b, 1:3), "1 is outside. Make the basis with range = c(1, 18)", fixed = TRUE)
  expect_error(predict(b, NA_real_), "missing")
  expect_error(predict(smooth_basis(c(6.123456789, 7:18)), 20), "range = c(6.1, 20)", fixed = TRUE)
  w <- smooth_basis(6:18, range = c(20, 5))
  expect_equal(w$range, c(5, 20))
  expect_equal(dim(predict(w, c(5, 20))$wiggle), c(2, 18))
  # The prior standard deviation outside the data is larger than inside the data
  sd_at <- \(x) sqrt(rowSums(predict(w, x)$wiggle^2))
  expect_gt(sd_at(20), sd_at(12))
})

test_that("smooth_curve() from draws and from an estimate with its covariance", {
  b <- smooth_basis(6:18, k = 6)
  set.seed(1)
  M <- matrix(rnorm(400 * 6), 400, dimnames = list(NULL, c("a", "slope", sprintf("w[%d]", 1:4))))
  at <- c(7, 10, 13)
  p <- predict(b, at)
  D <- M[, 2, drop = FALSE] %*% t(p$line) + M[, 3:6] %*% t(p$wiggle)
  s <- smooth_curve(M, b, at = at)
  expect_equal(names(s), c("x", "curve", "se", "lower", "upper"))
  expect_equal(s$x, at)
  expect_equal(s$curve, colMeans(D))
  expect_equal(s$se, apply(D, 2, sd))
  expect_equal(s$upper, unname(apply(D, 2, quantile, 0.975)))
  est <- colMeans(M)
  V <- cov(M)
  f <- smooth_curve(list(estimate = est, vcov = V), b, at = at, level = 0.9)
  expect_equal(f$curve, s$curve)
  expect_equal(f$se, s$se)
  expect_equal(f$upper - f$curve, qnorm(0.95) * f$se)
  expect_equal(nrow(smooth_curve(M, b)), 101)
  # The mean of the curve over the data is 0
  expect_equal(mean(smooth_curve(M, b, at = 6:18)$curve), 0)
})

test_that("smooth_curve() with groups gives every group at every x", {
  b <- smooth_basis(6:18, k = 5, by = rep(1:2, length.out = 13))
  nm <- c("sl[1]", "sl[2]", sprintf("v[%d]", 1:6))
  M <- matrix(rnorm(80), 10, dimnames = list(NULL, nm))
  s <- smooth_curve(M, b, slope = "sl", w = "v", at = c(8, 9))
  expect_equal(s$x, c(8, 9, 8, 9))
  expect_equal(s$by, c(1, 1, 2, 2))
  p <- predict(b, 9, by = 2)
  expect_equal(s$curve[4], mean(M[, "sl[2]"] * p$line + M[, 3:8] %*% drop(p$wiggle)))
  # All groups share one slope
  M1 <- M[, -2]
  colnames(M1)[1] <- "sl"
  expect_equal(smooth_curve(M1, b, slope = "sl", w = "v", at = 9)$curve[1], mean(M[, 1] * p$line + M[, 3:5] %*% p$wiggle[4:6]))
})

test_that("smooth_curve() says what is wrong", {
  b <- smooth_basis(6:18)
  M <- matrix(0, 3, 11, dimnames = list(NULL, c("slope", sprintf("w[%d]", 1:10))))
  expect_error(smooth_curve(M, b), "`w` has 10 elements and the basis has 18 columns. Is this the basis of this curve?", fixed = TRUE)
  expect_error(smooth_curve(M, b, w = "u"), "the fit has no parameter `u`. Give the names used in the model: slope =, w =", fixed = TRUE)
  expect_error(smooth_curve(M, b, slope = "s1"), "no parameter `s1`", fixed = TRUE)
  expect_error(smooth_curve(M, smooth_basis(6:18, k = 12), slope = "w"), "`w` has 10 elements and the basis has 1 line", fixed = TRUE)
  expect_error(smooth_curve(unname(M), b), "column names")
  expect_error(smooth_curve(M, list(1)), "smooth_basis()", fixed = TRUE)
  expect_error(smooth_curve(M, smooth_basis(6:18, k = 12), at = 20), "20 is outside", fixed = TRUE)
  expect_error(smooth_curve(1:3, b), "matrix of draws")
})

test_that("the printed range can be copied, and other input says what to do", {
  set.seed(2)
  x <- runif(50, 6, 18)
  b <- smooth_basis(x)
  shown <- as.numeric(regmatches(out <- capture.output(print(b)), gregexpr("[0-9]+[.][0-9]+", out))[[1]])
  expect_equal(dim(predict(b, shown)$wiggle), c(2, 18))
  expect_equal(smooth_basis(x, range = shown)$range, range(x), tolerance = 1e-6)
  # The same for large numbers (with too few digits the error would be larger than the range)
  big <- smooth_basis(1.7e9 + x)
  shown <- as.numeric(regmatches(out <- capture.output(print(big)), gregexpr("[0-9]{6,}[.]?[0-9]*", out))[[1]])
  expect_equal(nrow(predict(big, shown)$wiggle), 2)
  for (bad in list(Inf, numeric(0), c(7, NA), "7")) expect_error(predict(b, bad), "one or more finite numbers", fixed = TRUE)
  M <- matrix(0, 2, 19, dimnames = list(NULL, c("slope", sprintf("w[%d]", 1:18))))
  expect_error(smooth_curve(M, b, at = Inf), "finite numbers", fixed = TRUE)
  expect_error(smooth_basis(as.Date("2020-01-01") + 1:9), "`x` is a Date. Give numbers: smooth_basis(as.numeric(x))", fixed = TRUE)
  expect_error(smooth_basis(c(x, NA)), "Leave these units out of all the data", fixed = TRUE)
  expect_error(smooth_basis(1:9, by = factor(rep(c("a", "b", "c"), 3))), "as.integer(factor(group))", fixed = TRUE)
  g <- smooth_basis(x, by = rep(1:2, 25))
  expect_error(predict(g, c(7, 8), by = c("1", "2")), "Give `by`", fixed = TRUE)
})

test_that("a vector with one value per row, read by an index of the units, gives a warning", {
  set.seed(3)
  person <- sample(rep(1:20, 5))
  age <- runif(20, 6, 18)
  code <- jaba_model({
    slope ~ normal(0, 1)
    s ~ gamma(2, 2)
    w ~ normal(0, s, dim = K)
    curve <- slope * line + wiggle %*% w
    y ~ normal(curve[person], 1) |> manifest()
  })
  dat <- \(x) {
    b <- smooth_basis(x, k = 6)
    list(y = rnorm(100), person = person, line = b$line, wiggle = b$wiggle, K = b$K)
  }
  expect_silent(dsl_translate(code, dat(age)))
  expect_warning(dsl_translate(code, dat(age[person])),
    "`curve` has 100 values, one per row of `person`, but `curve[person]` reads only the first 20. Give one value per `person` (20 values)", fixed = TRUE)
  # The value of the previous row is a reasonable form
  lag <- jaba_model({
    r ~ normal(0, 1)
    mu <- r * x
    y ~ normal(mu[prev], 1) |> manifest()
  })
  expect_silent(dsl_translate(lag, list(x = rnorm(10), y = rnorm(10), prev = c(1, 1:9))))
})

test_that("the help pages keep the model text", {
  skip_if_not(file.exists("../../man/smooth_basis.Rd"))
  text <- paste(capture.output(tools::Rd2txt("../../man/smooth_basis.Rd", options = list(underline_titles = FALSE))), collapse = "\n")
  expect_match(text, "slope * line + wiggle %*% w", fixed = TRUE)
  expect_match(text, "curve   <- level[group] + slope[group] * line + wiggle %*% w", fixed = TRUE)
  expect_no_match(text, "`", fixed = TRUE)
})
