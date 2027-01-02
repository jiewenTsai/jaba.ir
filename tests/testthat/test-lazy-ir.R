test_that("ir_expand_rows(ir_compile_decls(...)) is bit-identical to ir_compile()", {
  d <- list(y = rbinom(20, 1L, 0.5), person = rep(1:5, each = 4), item = rep(1:4, 5), N = 5L, J = 4L)
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  tr <- dsl_translate(m, d)
  d2 <- d; d2[names(tr$data)] <- tr$data; d2[names(tr$constants)] <- tr$constants
  ir1 <- ir_compile(tr$code, d2)
  ir2 <- ir_expand_rows(ir_compile_decls(tr$code, d2))
  expect_identical(ir1$vars, ir2$vars)
  expect_identical(ir1$edges, ir2$edges)
  expect_identical(ir1$row_decl, ir2$row_decl)
  expect_identical(ir1$row_obs, ir2$row_obs)
})

test_that("jaba_graph(), graph_crossed(), and graph_nobs() stay lazy without calling ir_compile()", {
  d <- list(y = rbinom(100, 1L, 0.5), person = rep(1:20, each = 5), item = rep(1:5, 20), N = 20L, J = 5L)
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  g <- jaba_graph(m, d) |> integrate_out(theta)
  expect_null(g$cache$ir)
  expect_equal(graph_nobs(g)$n, 20L)
  expect_null(g$cache$ir)
  expect_identical(graph_crossed(g), character())
  expect_null(g$cache$ir)
})

test_that("graph_method() fills in what a method named only by its name can do", {
  nu <- graph_method("nuts")
  expect_equal(nu$capabilities$mode, "mcmc")
  expect_false(nu$capabilities$has_marginal_lik)
})


test_that("names of the index columns become numbers without an expansion to rows", {
  m <- jaba_model({
    th ~ normal(0, 1, dim = "pid")
    y ~ normal(th[person], 1) |> manifest()
  })
  g <- jaba_graph(m, list(y = c(0, 1, 2), person = c("u", "v", "u")), coords = list(pid = c("u", "v")))
  expect_equal(as.vector(jaba.graph:::graph_data(g)$person), c(1, 2, 1))
  expect_null(g$cache$ir)
})
