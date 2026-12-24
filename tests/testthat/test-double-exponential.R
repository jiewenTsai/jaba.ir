# double_exponential(mu, sigma)：Stan 的 Laplace，密度 exp(-|x - mu| / sigma) / (2 sigma)

test_that("double_exponential() lowers to dald(mu, sigma / 2, tau = 0.5)", {
  m <- jaba_model({
    b ~ double_exponential(0, 0.4, dim = J)
    y ~ normal(b[item], 1, observed = TRUE)
  })
  tr <- dsl_translate(m, list(y = rnorm(6), item = rep(1:3, 2), J = 3L))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "dald(mu = 0, sigma = 0.4/2, tau = 0.5)", fixed = TRUE)
})

test_that("the IR row density of double_exponential() is the Laplace density", {
  skip_if_not_installed("jaba.rtmb")
  ns <- asNamespace("jaba.rtmb")
  skip_if(is.null(get0("vec_dist", ns)$dald), "jaba has no dald density")
  m <- jaba_model({
    b ~ double_exponential(0.3, 0.7)
    y ~ normal(b, 1, observed = TRUE)
  })
  d <- list(y = c(-0.5, 0.3, 1.2))
  ir <- ir_compile(dsl_translate(m, d)$code, d)
  g <- ir_var_rows(ir, "b")
  for (x in c(-1.4, 0.3, 0.31, 2.5)) {
    values <- ir$values
    values$b <- x
    expect_equal(ir_row_logdens(ir, g, values), -abs(x - 0.3) / 0.7 - log(2 * 0.7), tolerance = 1e-12)
  }
})

test_that("jaba_to_stan() and jaba_to_pymc() map double_exponential()", {
  m <- jaba_model({
    b ~ double_exponential(0, 0.5)
    y ~ normal(b, 1, observed = TRUE)
  })
  d <- list(y = c(-0.5, 0.3, 1.2))
  expect_match(jaba_to_stan(m, d)$code, "b ~ double_exponential(0.0, 0.5)", fixed = TRUE)
  py <- jaba_to_pymc(m, d)
  py <- if (is.list(py)) py$code else py
  expect_match(py, "pm.Laplace(\"b\", mu=0.0, b=0.5", fixed = TRUE)
})
