# fix() and the range of the prior; bounds of matrix parameters; rounding functions

rr_ir <- function(m, d) {
  tr <- dsl_translate(m, d)
  ir_compile(tr$code, utils::modifyList(d, tr$constants %||% list()))
}

test_that("fix() outside the range of the prior stops and names the element, the value and the range", {
  d <- list(y = c(0.1, 0.2, 0.3), item = 1:3, J = 3L, lo = c(-1, 0, 1), L = matrix(c(0, 1, 2, 0, 1, 2), 3))
  run <- function(prior, fix, dim = quote(J)) {
    m <- eval(call("jaba_model", bquote({
      b ~ .(prior) |> fix(.(fix))
      y ~ normal(sum(b), 1) |> manifest()
    })))
    dsl_translate(m, d)
  }
  expect_error(run(quote(normal(0, 2, lower = -.2, upper = .3, dim = J)), quote(c(1, NA, NA))),
    "fix\\(\\) for `b` is outside the range of its prior: b\\[1\\] = 1, but its prior allows values between -0.2 and 0.3")
  expect_error(run(quote(normal(0, 2, lower = lo, dim = J)), quote(c(NA, -.5, 2))), "b\\[2\\] = -0.5.*from 0")
  expect_error(run(quote(normal(0, 2, lower = L, dim = c(J, 2))), quote(matrix(c(NA, NA, 3, NA, .5, NA), 3))), "b\\[2, 2\\] = 0.5.*from 1")
  expect_error(run(quote(uniform(0, lo + 2, dim = J)), quote(c(1, 2, 4))), "b\\[3\\] = 4.*between 0 and 3")
  expect_error(run(quote(lognormal(0, 1, dim = J)), quote(c(1, 0, NA))), "b\\[2\\] = 0.*above 0")
  expect_error(run(quote(gamma(2, 1, lower = .5, upper = 2, dim = J)), quote(c(NA, NA, 3))), "between 0.5 and 2")
  expect_error(run(quote(beta(2, 1)), quote(1.5)), "b = 1.5.*between 0 and 1")
  expect_error(run(quote(half_normal(1, dim = J)), quote(c(-1, NA, NA))), "from 0")
  # On the bounds and inside the range
  for (v in list(quote(c(-.2, NA, .3)), quote(c(0, 0, NA)))) expect_no_error(run(quote(normal(0, 2, lower = -.2, upper = .3, dim = J)), v))
  expect_no_error(run(quote(half_normal(1, dim = J)), quote(c(0, NA, NA))))
  expect_no_error(run(quote(normal(0, 2, dim = J)), quote(c(-50, NA, NA))))
  # tie() together with fix()
  m <- jaba_model({
    b ~ normal(0, 2, lower = 0, dim = J) |> tie(c("a", "a", NA)) |> fix(c(NA, NA, -1))
    y ~ normal(b[item], 1) |> manifest()
  })
  expect_error(dsl_translate(m, d), "b\\[3\\] = -1.*from 0")
  # Not checked when the bounds contain unknowns
  m <- jaba_model({
    s ~ normal(0, 1)
    b ~ normal(0, 2, lower = s, dim = J) |> fix(c(-9, NA, NA))
    y ~ normal(b[item], 1) |> manifest()
  })
  expect_no_error(dsl_translate(m, d))
})

test_that("bounds of a matrix parameter: a number, a matrix, or a vector for one axis", {
  J <- 3L
  K <- 2L
  d <- list(y = c(1L, 2L, 3L), item = 1:3, J = J, K = K, L = matrix(c(-1, -.5, 0, .2, .4, .6), 3), lj = c(-1, -.5, 0), lk = c(-1, 0), bad = 1:4,
    long = seq(-1, 0, length.out = 6))
  k <- matrix(c(.5, .6, .7, .8, .9, 1), 3)
  value <- function(lower) {
    m <- eval(call("jaba_model", bquote({
      k ~ normal(0, 2, lower = .(lower), upper = 3, dim = c(J, K))
      y ~ partial_credit(0, k[item, ]) |> manifest()
    })))
    ir_logjoint(rr_ir(m, d), list(k = k))
  }
  z <- cbind(0, t(apply(-k, 1, cumsum)))
  lik <- sum(z[cbind(1:3, d$y)] - log(rowSums(exp(z))))
  hand <- function(lo) lik + sum(dnorm(k, 0, 2, log = TRUE) - log(pnorm(3, 0, 2) - pnorm(lo, 0, 2)))
  expect_equal(value(quote(L)), hand(d$L), tolerance = 1e-10)
  expect_equal(value(quote(lj)), hand(matrix(d$lj, J, K)), tolerance = 1e-10)
  expect_equal(value(quote(lk)), hand(matrix(d$lk, J, K, byrow = TRUE)), tolerance = 1e-10)
  expect_equal(value(quote(L - 1)), hand(d$L - 1), tolerance = 1e-10)
  expect_equal(value(-1), hand(-1), tolerance = 1e-10)
  expect_error(value(quote(long)), "`lower` of `k` does not fit its dimensions 3 x 2, and `long` has 6. It can be one number, a 3 x 2 array.*a vector as long as one axis \\(3 or 2\\)")
  expect_error(value(quote(bad)), "`bad` has 4")
})

test_that("rounding of a continuous unknown stops; of data and classes it works", {
  d <- list(y = c(0, 1, 1, 0), person = c(1L, 1L, 2L, 2L), N = 2L, x = c(1.2, 2.7, 3.1, 4), p = rep(.25, 4), w = c(.3, .6))
  run <- function(e) {
    m <- eval(call("jaba_model", bquote({
      b ~ normal(0, 2)
      theta ~ normal(0, 1, dim = N) |> quadrature()
      z ~ categorical(p[1:4], dim = N) |> enumerate()
      eta <- theta[person] - b
      y ~ bernoulli(logit = .(e) + eta + z[person]) |> manifest()
    })))
    rr_ir(m, d)
  }
  for (e in expression(as.integer(theta[person]), round(theta[person]), floor(eta), ceiling(theta[person] + x), trunc(b), signif(b, 1),
    theta[person] %% 1, theta[person] %/% 2, x %% b, w[round(b)])) {
    expect_error(run(e), "The result jumps and is flat between the jumps", label = deparse1(e))
  }
  expect_error(run(quote(as.integer(theta[person]))), "`as.integer\\(theta\\[person\\]\\)` in `y` applies `as.integer\\(\\)` to the unknown `theta`")
  expect_error(run(quote(floor(eta))), "unknown `theta`, `b`")
  for (e in expression(round(x), x %% 2, w[(z[person] - 1) %% 2 + 1], w[(z[person] - 1) %/% 2 + 1])) expect_no_error(run(e))
  old <- options(jaba.graph.custom_funs = list(near = function(a) round(a), soft = function(a) log1p(exp(a))))
  on.exit(options(old))
  expect_error(run(quote(near(theta[person]))), "uses `round\\(\\)` on the unknown `theta`")
  expect_no_error(run(quote(near(x) + soft(theta[person]))))
})
