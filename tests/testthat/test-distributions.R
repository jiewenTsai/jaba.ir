# register_distribution(): the syntax, the log joint and the simulation all read from the same registry

test_that("half_t() and half_t_var() are there without an engine package", {
  m <- jaba_model({
    s ~ half_t(3, 2)
    v ~ half_t_var(3, 2)
    y ~ normal(0, s + v) |> manifest()
  })
  ir <- ir_compile(dsl_translate(m, list(y = 1))$code, list(y = 1))
  expect_equal(ir_var_support(ir, "v")$support, c(0, Inf))
  # The density of the variance, converted back to the standard deviation, must be equal
  at <- ir_logjoint(ir, list(s = 1.3, v = 1.7), by = "row")
  expect_equal(at$logdens[at$node == "s"], log(2) + dt(1.3 / 2, 3, log = TRUE) - log(2))
  expect_equal(at$logdens[at$node == "v"], log(2) + dt(sqrt(1.7) / 2, 3, log = TRUE) - log(2) - log(2 * sqrt(1.7)))
  for (d in c("d_half_t", "d_half_t_var")) {
    p <- registered_distributions()[[d]]
    expect_equal(integrate(\(x) exp(p$logd(x, list(df = 3, scale = 2))), 0, Inf)$value, 1, tolerance = 1e-5)
  }
})

test_that("a registered distribution can be a prior or a likelihood", {
  register_distribution("t_gumbel", c("mu", "beta"), log_prob = \(x, mu, beta) -(x - mu) / beta - exp(-(x - mu) / beta) - log(beta),
    random = \(n, mu, beta) mu - beta * log(-log(runif(n))))
  m <- jaba_model({
    mu ~ t_gumbel(0, 1)
    y ~ t_gumbel(beta = 2, mu = mu) |> manifest()
  })
  ir <- ir_compile(dsl_translate(m, list(y = c(1, 3)))$code, list(y = c(1, 3)))
  g <- \(x, mu, beta) -(x - mu) / beta - exp(-(x - mu) / beta) - log(beta)
  expect_equal(ir_logjoint(ir, list(mu = 0.4)), g(0.4, 0, 1) + sum(g(c(1, 3), 0.4, 2)))
  expect_error(dsl_translate(jaba_model({
    y ~ t_gumbel(1) |> manifest()
  }), list(y = 1)), "t_gumbel() needs beta; write t_gumbel(mu, beta)", fixed = TRUE)
})

test_that("a registration is checked", {
  expect_error(register_distribution("bad name", "mu", \(x, mu) 0), "letters, digits")
  expect_error(register_distribution("normal", "mu", \(x, mu) 0), "built in")
  expect_error(register_distribution("t_x", c("mu", "s"), \(x, mu) 0), "function\\(x, mu, s\\)")
  expect_error(register_distribution("t_x", "mu", \(x, mu) 0, support = 1), "lower, upper")
  register_distribution("t_norand", "mu", \(x, mu) dnorm(x, mu, log = TRUE))
  expect_error(registered_distributions()$d_t_norand$rand(1, list(mu = 0)), "without `random`")
})

test_that("a name that is always there cannot be registered again", {
  for (nm in c("normal", "half_t", "half_t_var", "normal_above_0")) {
    expect_error(register_distribution(nm, "s", log_prob = \(x, s) -x / s), "is built in")
  }
})

test_that("inv_wishart() with the matrix first says the order of the arguments", {
  d <- list(y = rnorm(20), p = rep(1:10, 2), k = rep(1:2, each = 10), N = 10)
  expect_error(jaba_graph(jaba_model({
    Phi ~ inv_wishart(diag(2), 4)
    f ~ multi_normal(c(0, 0), cov = Phi, dim = N) |> latent()
    y ~ normal(f[p, k], 1) |> manifest()
  }), d), "first the degrees of freedom")
})
