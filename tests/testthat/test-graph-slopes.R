# The derivatives used for person fit: against differences
test_that("the derivative of every category probability is the difference quotient", {
  set.seed(4)
  N <- 20
  J <- 6
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J, block = rep(rep(1:3, each = 2), each = N), B = 3)
  check <- function(m, y, values) {
    g <- jaba_graph(m, c(d, list(y = y)))
    ir <- graph_ir(g)
    given <- graph_unknown(g)
    at <- ir$values
    for (v in names(values)) at[[v]][] <- values[[v]]
    own <- Filter(\(v) "person" %in% graph_columns(g)[[v]], given)
    for (cells in fit_directions(g, ir, own, "person")) {
      run <- function(h) {
        x <- at
        for (v in names(cells)) x[[v]][cells[[v]]] <- x[[v]][cells[[v]]] + h
        b <- slope_rows(ir, sim_plan(ir), x, given, cells, "y", globalenv())[[1L]]
        if (b$dist == "dnorm") list(p = do.call(cbind, b$v), dp = do.call(cbind, b$d)) else slope_categories[[b$dist]](b$v, b$d)
      }
      expect_equal(run(0)$dp, (run(1e-5)$p - run(-1e-5)$p) / 2e-5, tolerance = 1e-7, ignore_attr = TRUE)
    }
  }
  cut <- t(sapply(1:J, \(j) sort(rnorm(3))))
  values <- list(a = runif(J, .5, 2), b = cut, theta = rnorm(N))
  four <- sample(1:4, N * J, TRUE)
  two <- rbinom(N * J, 1, .5)
  check(jaba_model({
    a ~ lognormal(0, .5, dim = J)
    b ~ normal(0, 3, dim = c(J, 3)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(a[item] * theta[person], b[item, ]) |> manifest()
  }), four, values)
  check(jaba_model({
    a ~ lognormal(0, .5, dim = J)
    b ~ normal(0, 3, dim = c(J, 3))
    theta ~ normal(0, 1, dim = N)
    y ~ partial_credit(theta[person], b[item, ], a[item]) |> manifest()
  }), four, values)
  check(jaba_model({
    a ~ lognormal(0, .5, dim = J)
    b ~ normal(0, 3, dim = J)
    c ~ beta(5, 17, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(c[item] + (1 - c[item]) * plogis(a[item] * (theta[person] - b[item]))) |> manifest()
  }), two, list(a = values$a, b = rnorm(J), c = runif(J, .1, .3), theta = values$theta))
  check(jaba_model({
    b ~ normal(0, 3, dim = J)
    s ~ half_normal(1)
    u ~ normal(0, 1, dim = c(N, B))
    theta ~ normal(0, 1, dim = N)
    eta <- theta[person] + s * u[person, block] - b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  }), two, list(b = rnorm(J), s = .8, theta = values$theta, u = matrix(rnorm(N * 3), N)))
  check(jaba_model({
    b ~ normal(0, 3, dim = J)
    u ~ normal(0, 1, dim = N)
    theta ~ normal(0, 1, dim = N)
    y ~ normal(theta[person] * b[item], exp(.3 * u[person])) |> manifest()
  }), rnorm(N * J), list(b = rnorm(J), theta = values$theta, u = rnorm(N)))
})

test_that("the mean of a truncated normal and lognormal is the numerical integral, also far in the tail", {
  for (at in list(c(-1, 2), c(0, Inf), c(-Inf, 1), c(3, 4), c(6, Inf), c(-8, -6.5))) {
    num <- \(f) integrate(\(x) f(x) * dnorm(x), max(at[1], -12), min(at[2], 12), rel.tol = 1e-10, abs.tol = 0)$value
    expect_equal(mean_inside$dnorm(1L, list(mean = 1, sd = 2), 1 + 2 * at[1], 1 + 2 * at[2]), 1 + 2 * num(identity) / num(\(x) 1), tolerance = 1e-7)
  }
  m <- mean_inside$dnorm(1L, list(mean = 0, sd = 1), 50, Inf)
  expect_true(m > 50 && m < 50.03)
  num <- \(f) integrate(\(x) f(x) * dlnorm(x, .2, .7), .5, 3, rel.tol = 1e-10)$value
  expect_equal(mean_inside$dlnorm(1L, list(meanlog = .2, sdlog = .7), .5, 3), num(identity) / num(\(x) 1), tolerance = 1e-7)
})
