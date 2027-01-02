# The number of independent units, crossed random effects, cutpoints that are only data

crossed <- function(two = TRUE) {
  d <- c(list(N = 30, J = 6, y = rep_len(c(0, 1, 1), 180)), as.list(expand.grid(person = 1:30, item = 1:6)))
  g <- jaba_graph(jaba_model({
    st ~ half_normal(2)
    sb ~ half_normal(2)
    b ~ normal(0, sb, dim = J)
    th ~ normal(0, st, dim = N)
    y ~ bernoulli(logit = th[person] - b[item]) |> manifest()
  }), d)
  if (two) integrate_out(g, th, b) else integrate_out(g, th)
}

test_that("the sample size is the number of units, the largest one when units are crossed", {
  expect_identical(jaba.graph:::graph_nobs(crossed(FALSE)), list(n = 30L, what = "person"))
  expect_identical(jaba.graph:::graph_nobs(crossed()), list(n = 30L, what = "person"))
  g <- crossed()
  g$actions <- list()
  expect_identical(jaba.graph:::graph_nobs(g), list(n = 180L, what = "observed values"))
})

test_that("crossed variables use laplace(), nested ones do not", {
  m <- graph_method("ecm", "ml")
  expect_message(new <- jaba.graph:::graph_default_crossed(crossed(), m), "`th` and `b` are integrated with laplace(), because they are crossed", fixed = TRUE)
  expect_identical(new$integral, list(th = laplace(), b = laplace()))
  expect_identical(jaba.graph:::graph_default_crossed(crossed(FALSE), m), m)
  m$integral <- list(th = quadrature())
  expect_error(jaba.graph:::graph_default_crossed(crossed(), m), "ecm(objective = \"ml\", integral = list(th = laplace(), b = laplace()))", fixed = TRUE)
  d <- list(N = 30, G = 5, person = rep(1:30, 6), school = rep_len(1:5, 30), y = rep_len(c(0, 1, 1), 180))
  nested <- jaba_graph(jaba_model({
    su ~ half_normal(2)
    u ~ normal(0, su, dim = G)
    th ~ normal(u[school], 1, dim = N)
    y ~ bernoulli(logit = th[person]) |> manifest()
  }), d) |> integrate_out(th, u)
  expect_identical(jaba.graph:::graph_default_crossed(nested, graph_method("ecm", "ml")), graph_method("ecm", "ml"))
})

test_that("cutpoints that are only data must increase in every row that is used", {
  cuts <- \(M) jaba.graph:::graph_ir(jaba_graph(jaba_model({
    th ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(th[person], M[item, ]) |> manifest()
  }), c(list(N = 4, M = M, y = rep_len(1:4, 12)), as.list(expand.grid(person = 1:4, item = 1:3)))))
  up <- rbind(c(-1, 0, 1), c(-2, 0, 1), c(-1, 1, 1.5))
  expect_no_error(cuts(up))
  # The row that no item uses does not matter
  expect_no_error(cuts(rbind(up, c(1, -1, 0))))
  up[3, ] <- c(1, -1, 1.5)
  expect_error(cuts(up), "the cutpoints of `y` must increase, but in row 9 they are 1.0, -1.0, 1.5", fixed = TRUE)
})
