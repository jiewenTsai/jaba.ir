# start_from_data(): the mean and the sd of the data for the parameters that are the mean or sd of an outcome
data_start <- function(model, data) {
  g <- jaba_graph(model, data)
  start_from_data(graph_ir(g), graph_with(g, "integrate_out"))
}

test_that("item means, class means and sds start at the data", {
  set.seed(1)
  Y <- matrix(rnorm(300, 500, 50), 100) + rep(c(0, 100, 200), each = 100)
  d <- c(jaba_data(Y), list(K = 2, one = c(1, 1)))
  items <- unname(colMeans(Y))
  sds <- unname(apply(Y, 2, sd))
  cfa <- data_start(jaba_model({
    mu ~ normal(0, 1000, dim = J)
    a ~ half_normal(100, dim = J)
    s ~ half_normal(100, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ normal(mu[item] + a[item] * theta[person], s[item]) |> manifest()
  }), d)
  expect_named(cfa, c("mu", "s"), ignore.order = TRUE)
  expect_equal(cfa$mu, list(start = items, size = sds))
  expect_equal(cfa$s$start, sds)
  lpa <- data_start(jaba_model({
    w ~ dirichlet(one)
    mu ~ normal(0, 1000, dim = c(J, K))
    s ~ half_normal(100, dim = J)
    z ~ categorical(w, dim = N) |> latent()
    y ~ normal(mu[item, z[person]], s[item]) |> manifest()
  }), d)
  expect_equal(lpa$mu$start, rep(items, 2))
})

test_that("a parameter whose prior has unknowns is left out, and so is an outcome of categories", {
  set.seed(1)
  Y <- matrix(rnorm(60), 20)
  expect_length(data_start(jaba_model({
    m ~ normal(0, 5)
    mu ~ normal(m, 1, dim = J)
    y ~ normal(mu[item], 1) |> manifest()
  }), jaba_data(Y)), 0)
  expect_length(data_start(jaba_model({
    b ~ normal(0, 2, dim = J)
    y ~ bernoulli(logit = b[item]) |> manifest()
  }), jaba_data((Y > 0) * 1)), 0)
})

test_that("a class variable with one class stops with what to write", {
  d <- c(jaba_data(matrix(rbinom(60, 1, 0.5), 20)), list(K = 1, one = 1))
  m <- jaba_model({
    w ~ dirichlet(one)
    p ~ beta(1, 1, dim = c(J, K))
    z ~ categorical(w, dim = N) |> latent()
    y ~ bernoulli(p = p[item, z[person]]) |> manifest()
  })
  expect_error(fit(jaba_graph(m, d), graph_method("ecm", "ml")), "`z` has one class")
})
