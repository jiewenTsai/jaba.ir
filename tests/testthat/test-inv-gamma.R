# inv_gamma(alpha, beta)：Stan 的參數化，密度 ∝ x^(-alpha-1) exp(-beta / x)

test_that("inv_gamma() lowers to dinvgamma(shape = alpha, rate = 1 / beta)", {
  m <- jaba_model({
    s2 ~ inv_gamma(3, 2)
    y ~ normal(0, sqrt(s2), observed = TRUE)
  })
  tr <- dsl_translate(m, list(y = c(-0.5, 0.3, 1.2)))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "s2 ~ dinvgamma(shape = 3, rate = 1/2)", fixed = TRUE)
})

test_that("inv_gamma() takes dim = and named arguments like gamma()", {
  m <- jaba_model({
    s2 ~ inv_gamma(beta = 2, alpha = 3, dim = J)
    y ~ normal(0, sqrt(s2[item]), observed = TRUE)
  })
  tr <- dsl_translate(m, list(y = rnorm(6), item = rep(1:3, 2), J = 3L))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "dinvgamma(shape = 3, rate = 1/2)", fixed = TRUE)
})

test_that("the IR row density of inv_gamma() equals Stan's inv_gamma density", {
  skip_if_not_installed("jaba.rtmb")
  ns <- asNamespace("jaba.rtmb")
  skip_if(is.null(get0("vec_dist", ns)$dinvgamma), "jaba has no dinvgamma density")
  m <- jaba_model({
    s2 ~ inv_gamma(3, 2)
    y ~ normal(0, sqrt(s2), observed = TRUE)
  })
  tr <- dsl_translate(m, list(y = c(-0.5, 0.3, 1.2)))
  ir <- ir_compile(tr$code, list(y = c(-0.5, 0.3, 1.2)))
  g <- ir_var_rows(ir, "s2")
  stan_inv_gamma <- \(x, alpha, beta) alpha * log(beta) - lgamma(alpha) - (alpha + 1) * log(x) - beta / x
  for (x in c(0.2, 1, 3.7)) {
    values <- ir$values
    values$s2 <- x
    expect_equal(ir_row_logdens(ir, g, values), stan_inv_gamma(x, 3, 2), tolerance = 1e-12)
  }
})

test_that("jaba_to_stan() and jaba_to_pymc() map inv_gamma()", {
  m <- jaba_model({
    s2 ~ inv_gamma(3, 2)
    mu ~ normal(0, 1)
    y ~ normal(mu, sqrt(s2), observed = TRUE)
  })
  d <- list(y = c(-0.5, 0.3, 1.2))
  st <- jaba_to_stan(m, d)$code
  expect_match(st, "real<lower=0> s2;", fixed = TRUE)
  expect_match(st, "s2 ~ inv_gamma(3", fixed = TRUE)
  py <- jaba_to_pymc(m, d)
  py <- if (is.list(py)) py$code else py
  expect_match(py, "pm.InverseGamma(\"s2\", alpha=3", fixed = TRUE)
})
