# Labels of the axes: factor levels and coords (the back ends use them to name the parameter elements)
test_that("dsl_translate() reports the labels of each axis: factor levels or coords", {
  d <- list(y = rnorm(6), g = factor(c("b", "a", "c", "a", "b", "c")), G = 3L)
  tr <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = G)
    y ~ normal(mu[g], 1) |> manifest()
  }), d)
  expect_identical(tr$labels$mu, list(c("a", "b", "c")))
  # Integer index: no labels
  tr2 <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = G)
    y ~ normal(mu[g], 1) |> manifest()
  }), list(y = d$y, g = as.integer(d$g), G = 3L))
  expect_null(tr2$labels$mu)
  # coords: an axis that is not indexed by a factor also has labels
  tr3 <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = "school")
    y ~ normal(mu[g], 1) |> manifest()
  }), list(y = d$y, g = as.integer(d$g)), coords = list(school = c("north", "mid", "south")))
  expect_identical(tr3$labels$mu, list(c("north", "mid", "south")))
})

test_that("a model prints its statements", {
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    eta <- b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  })
  out <- capture.output(print(m))
  expect_match(out[1], "jaba model: 3 statements \\(2 with `~`, 1 deterministic\\)")
  expect_true(any(out == "  y ~ bernoulli(logit = eta) |> manifest()"))
  # Several modifiers are printed in the order in which they are written
  out <- capture.output(print(jaba_model({
    theta ~ normal(0, 1, dim = N) |> latent()
    x ~ normal(theta[person], 1) |> censor(upper = U) |> manifest()
  })))
  expect_identical(out[2:3], c("  theta ~ normal(0, 1, dim = N) |> latent()", "  x ~ normal(theta[person], 1) |> censor(upper = U) |> manifest()"))
  capture.output(r <- print(m))
  expect_identical(r, m)
})
