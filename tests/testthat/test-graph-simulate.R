# With a fake fit: the values are given directly, without an engine
sim_fit <- function(model, data, values, ..., name = "ecm") {
  g <- jaba_graph(model, data)
  if (...length() > 0L) g <- integrate_out(g, ...)
  f <- structure(list(values = values), jaba_graph = g, jaba_method = graph_method(name, if (name != "gibbs") "ml"), class = c("jaba_graph_fit", "fake_fit"))
  f
}
registerS3method("fit_values", "fake_fit", \(f, n = 1) if (is.null(names(f$values))) f$values[seq_len(n)] else rep(list(f$values), n), envir = asNamespace("jaba.graph"))

test_that("simulate() draws what was integrated out, and keeps the rest", {
  N <- 20000
  d <- list(N = N, J = 2, y = rep(0, 2 * N), person = rep(seq_len(N), 2), item = rep(1:2, each = N))
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, s, dim = N)
    y ~ normal(theta[person] - b[item], 1) |> manifest()
  })
  f <- sim_fit(m, d, list(b = c(-1, 2), s = 1.5), theta)
  expect_message(new <- simulate(f, nsim = 2, seed = 1), "`theta` is drawn again, so every person is new", fixed = TRUE)
  y <- matrix(new[[1L]]$y, N)
  expect_equal(colMeans(y), c(1, -2), tolerance = .03)
  expect_equal(cov(y), matrix(c(3.25, 2.25, 2.25, 3.25), 2), tolerance = .03)
  expect_identical(attr(new[[1L]], "truth")$b, c(-1, 2))
  expect_false(identical(new[[1L]]$y, new[[2L]]$y))
  expect_message(again <- simulate(f, nsim = 2, seed = 1))
  expect_identical(again, new)
})

test_that("missing answers stay missing, and a sampler gives one draw for each data set", {
  d <- list(N = 4, y = c(1, NA, 3, 4), person = 1:4)
  m <- jaba_model({
    mu ~ normal(0, 1, dim = N)
    y ~ normal(mu[person], .001) |> manifest()
  })
  f <- sim_fit(m, d, list(list(mu = c(1, 2, 3, 4)), list(mu = c(5, 6, 7, 8))), name = "gibbs")
  expect_message(new <- simulate(f, nsim = 2, seed = 1), "New data for the same units: every variable keeps its values from the fit. For new units write |> latent()", fixed = TRUE)
  expect_equal(new[[1L]]$y, c(1, NA, 3, 4), tolerance = .01)
  expect_equal(new[[2L]]$y, c(5, NA, 7, 8), tolerance = .01)
})

test_that("each distribution has the right mean and SD", {
  n <- 40000
  d <- list(y = rep(1, n), n = n)
  check <- function(model, mean, sd) {
    f <- sim_fit(model, d, list())
    y <- suppressMessages(simulate(f, seed = 1))[[1L]]$y
    expect_lt(abs(mean(y) - mean), 5 * sd / sqrt(n))
    expect_equal(stats::sd(y), sd, tolerance = .05)
  }
  check(jaba_model({y ~ poisson(3) |> manifest()}), 3, sqrt(3))
  check(jaba_model({y ~ gamma(4, 2) |> manifest()}), 2, 1)
  check(jaba_model({y ~ inv_gamma(6, 10) |> manifest()}), 2, 1)
  check(jaba_model({y ~ student_t(10, 1, 2) |> manifest()}), 1, 2 * sqrt(10 / 8))
  check(jaba_model({y ~ negative_binomial(3, 2) |> manifest()}), 3, sqrt(3 + 9 / 2))
  check(jaba_model({y ~ lognormal(0, .5) |> manifest()}), exp(.125), sqrt((exp(.25) - 1) * exp(.25)))
  check(jaba_model({y ~ zero_inflated_poisson(3, .25) |> manifest()}), 2.25, sqrt(.75 * (3 + .25 * 9)))
  # The proportion below quantile p is p
  al <- jaba_model({y ~ asymmetric_laplace(1, 2, .8) |> manifest()})
  expect_error(simulate(sim_fit(al, d, list())), "is not available for asymmetric_laplace()", fixed = TRUE)
  f <- sim_fit(al, d, list(list()), name = "gibbs")
  expect_equal(mean(suppressMessages(simulate(f, seed = 1))[[1L]]$y < 1), .8, tolerance = .02)
})

test_that("ordered and unordered categories have the right frequencies", {
  n <- 20000
  share <- function(model, d) as.vector(prop.table(table(factor(suppressMessages(simulate(sim_fit(model, d, list()), seed = 1))[[1L]]$y, 1:3))))
  d <- list(y = rep(1:2, length.out = n), n = n, K = 3, cp = c(-.5, 1), p = c(.2, .3, .5))
  z <- cumsum(c(0, 1.5 * (.4 - d$cp)))
  expect_equal(share(jaba_model({y ~ ordered_logistic(.4, cp) |> manifest()}), d), diff(c(0, plogis(d$cp - .4), 1)), tolerance = .03)
  expect_equal(share(jaba_model({y ~ partial_credit(.4, cp, disc = 1.5) |> manifest()}), d), exp(z) / sum(exp(z)), tolerance = .03)
  expect_equal(share(jaba_model({y ~ categorical(p) |> manifest()}), d), d$p, tolerance = .03)
})

test_that("a missing answer is not an unknown, unless another line reads it", {
  d <- list(N = 4, x = c(1, NA, 3, 4), y = c(1, 2, NA, 4))
  g <- jaba_graph(jaba_model({
    b ~ normal(0, 1)
    x ~ normal(0, 1) |> manifest()
    y ~ normal(b * x, 1) |> manifest()
  }), d)
  expect_setequal(jaba.graph:::graph_unknown(g), c("b", "x"))
})

test_that("simulate() stops when the data cannot be drawn", {
  d <- list(N = 4, y = c(1, 2, 3, 4), person = 1:4)
  m <- jaba_model({
    mu ~ normal(0, 1)
    y ~ loglik(-(y - mu)^2) |> manifest()
  })
  f <- sim_fit(m, d, list(mu = 0))
  expect_error(simulate(f), "its rows are written with loglik()", fixed = TRUE)
})

test_that("the mean of each distribution is the mean of its draws", {
  n <- 50000
  a <- list(
    dnorm = list(mean = 1, sd = 2), dlnorm = list(meanlog = .2, sdlog = .5), dbern = list(prob = .3),
    dbin = list(size = 5, prob = .3), dpois = list(lambda = 3), dexp = list(rate = 2), dgamma = list(shape = 3, scale = .5),
    dbeta = list(shape1 = 2, shape2 = 3), dunif = list(min = 1, max = 4), dlogis = list(location = 1, scale = .5), dt = list(mu = 1, sigma = 2, df = 8),
    dweib = list(shape = 1.5, scale = 2), dnegbin = list(size = 3, prob = .4), dald = list(mu = 1, sigma = .5, tau = .8),
    dinvgamma = list(shape = 6, rate = .1), dzipois = list(zi = .2, lambda = 3))
  expect_setequal(names(a), names(Filter(\(r) !is.null(r$mean) && is.null(r$vec), dist_spec)))
  set.seed(1)
  for (d in names(a)) {
    x <- ir_dist(d)$rand(n, a[[d]])
    expect_lt(abs(mean(x) - ir_dist(d)$mean(1, a[[d]])), 5 * stats::sd(x) / sqrt(n), label = d)
  }
})

test_that("a graph gives data before any fit: true values in `at`, the rest from the priors", {
  m <- jaba_model({
    a ~ lognormal(0, 0.3, dim = J)
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
    t ~ normal(3 - theta[person], 0.5) |> manifest()
  })
  N <- 20000
  g <- jaba_graph(m, list(N = N, J = 3, person = rep(1:N, 3), item = rep(1:3, each = N), y = rep(NA, 3 * N), t = rep(NA, 3 * N)))
  at <- list(a = c(0.8, 1.2, 1.6), b = c(-1, 0, 0.7))
  d <- simulate(g, seed = 1, at = at)[[1]]
  p <- vapply(1:3, \(j) integrate(\(x) plogis(at$a[j] * (x - at$b[j])) * dnorm(x), -8, 8)$value, 0)
  expect_equal(as.numeric(tapply(d$y, d$item, mean)), p, tolerance = 0.02)
  expect_equal(cor(d$t[1:N], attr(d, "truth")$theta), -1 / sqrt(1.25), tolerance = 0.02)
  two <- simulate(g, nsim = 2, seed = 1, at = at)
  expect_identical(two[[1]], d)
  expect_false(identical(two[[2]]$y, d$y))
  same <- simulate(g, at = c(at, attr(d, "truth")["theta"]))[[1]]
  expect_identical(attr(same, "truth")$theta, attr(d, "truth")$theta)
  expect_error(simulate(g, at = list(bb = 1)), "no unknown `bb`. The unknowns are `a`, `b`, `theta`")
  expect_error(simulate(g, at = list(b = 1:2)), "must have 1 or 3 numbers")
  expect_error(simulate(g, at = list(1)), "named list")
})

test_that("priors in simulate(graph): ordered cutpoints, fixed elements, missing answers, flat priors", {
  m <- jaba_model({
    cut ~ normal(0, 2, dim = c(J, 3)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N) |> fix(known)
    y ~ ordered_logistic(theta[person], cut[item, ]) |> manifest()
  })
  known <- c(rep(9, 200), rep(NA, 200))
  y <- rep(c(1, 2, NA, 3), 200)
  g <- jaba_graph(m, list(N = 400, J = 2, person = rep(1:400, 2), item = rep(1:2, each = 400), known = known, y = y))
  s <- simulate(g, nsim = 300, seed = 3)
  cut <- sapply(s, \(d) attr(d, "truth")$cut)
  expect_true(all(cut[1:2, ] < cut[3:4, ] & cut[3:4, ] < cut[5:6, ]))
  # The order statistics of three N(0, 2)
  expect_equal(mean(cut[5:6, ]), 2 * 0.8463, tolerance = 0.1)
  expect_identical(is.na(s[[1]]$y), is.na(y))
  expect_equal(unique(attr(s[[1]], "truth")$theta[1:200]), 9)
  expect_gt(mean(sapply(s, \(d) mean(d$y[d$person <= 200] == 4, na.rm = TRUE))), 0.95)
  flat <- jaba_graph(jaba_model({
    mu ~ flat()
    y ~ normal(mu, 1) |> manifest()
  }), list(y = c(NA, NA)))
  expect_error(simulate(flat), "not available for `mu`")
  expect_length(simulate(flat, at = list(mu = 2))[[1]]$y, 2)
})

test_that("ordered() with different priors for its elements needs values in `at`", {
  m <- jaba_model({
    k ~ normal(x, 1, dim = 3) |> ordered()
    y ~ normal(k[g], 1) |> manifest()
  })
  g <- jaba_graph(m, list(y = rep(NA, 6), g = rep(1:3, 2), x = c(1, 0, -1)))
  expect_error(simulate(g), "elements of `k` have different priors")
  expect_length(simulate(g, at = list(k = 1:3))[[1]]$y, 6)
})
