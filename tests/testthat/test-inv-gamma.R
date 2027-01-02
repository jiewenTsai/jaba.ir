# inv_gamma(alpha, beta): the parameterization of Stan, density ∝ x^(-alpha-1) exp(-beta / x)

test_that("inv_gamma() lowers to dinvgamma(shape = alpha, rate = 1 / beta)", {
  m <- jaba_model({
    s2 ~ inv_gamma(3, 2)
    y ~ normal(0, sqrt(s2)) |> manifest()
  })
  tr <- dsl_translate(m, list(y = c(-0.5, 0.3, 1.2)))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "s2 ~ dinvgamma(shape = 3, rate = 1/2)", fixed = TRUE)
})

test_that("inv_gamma() takes dim = and named arguments like gamma()", {
  m <- jaba_model({
    s2 ~ inv_gamma(beta = 2, alpha = 3, dim = J)
    y ~ normal(0, sqrt(s2[item])) |> manifest()
  })
  tr <- dsl_translate(m, list(y = rnorm(6), item = rep(1:3, 2), J = 3L))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "dinvgamma(shape = 3, rate = 1/2)", fixed = TRUE)
})


test_that("ir_logjoint() uses the documented inv_gamma() and double_exponential() densities", {
  lj <- function(m, d, v) {
    ir <- ir_compile(dsl_translate(m, d)$code, d)
    ir_logjoint(ir, v)
  }
  d <- list(y = c(-0.5, 0.3, 1.2))
  m1 <- jaba_model({
    s2 ~ inv_gamma(3, 2)
    y ~ normal(0, sqrt(s2)) |> manifest()
  })
  m2 <- jaba_model({
    b ~ double_exponential(0.3, 0.7)
    y ~ normal(b, 1) |> manifest()
  })
  for (x in c(0.2, 1, 3.7)) {
    expect_equal(lj(m1, d, list(s2 = x)),
                 3 * log(2) - lgamma(3) - 4 * log(x) - 2 / x + sum(dnorm(d$y, 0, sqrt(x), log = TRUE)))
    expect_equal(lj(m2, d, list(b = x)), -abs(x - 0.3) / 0.7 - log(1.4) + sum(dnorm(d$y, x, 1, log = TRUE)))
  }
})
