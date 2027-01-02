# double_exponential(mu, sigma): the Laplace of Stan, density exp(-|x - mu| / sigma) / (2 sigma)

test_that("double_exponential() lowers to dald(mu, sigma / 2, tau = 0.5)", {
  m <- jaba_model({
    b ~ double_exponential(0, 0.4, dim = J)
    y ~ normal(b[item], 1) |> manifest()
  })
  tr <- dsl_translate(m, list(y = rnorm(6), item = rep(1:3, 2), J = 3L))
  code <- paste(deparse(tr$code), collapse = " ")
  expect_match(code, "dald(mu = 0, sigma = 0.4/2, tau = 0.5)", fixed = TRUE)
})

