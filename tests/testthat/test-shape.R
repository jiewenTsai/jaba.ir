# The shape of a variable is computed in one way only (graph_shapes()): the written dim plus the shape of one draw,
# as in the translated model
dims_of <- function(g) lapply(graph_size(g), `[[`, "dim")

test_that("the shape of a variable is its dim plus the shape of one draw, as in the compiled model", {
  m <- jaba_model({
    R ~ lkj_corr(2, dim = 2)
    s ~ half_normal(1, dim = 2)
    th ~ multi_normal(zero, sd = s, corr = R, dim = N)
    one ~ multi_normal(zero, cov = I2)
    W ~ inv_wishart(4, I2)
    V ~ wishart(4, I2)
    q ~ dirichlet(alpha, dim = J)
    p ~ dirichlet(alpha)
    y ~ normal(th[person, 1] + one[1] + W[1, 2] + V[1, 2] + q[1, 1] + p[1], 1) |> manifest()
  })
  d <- list(y = c(0.3, -1, 0.5, 2, 0, 1, -0.4, 0.2, 1.5, -2, 0.1, 0.7), person = rep(1:6, 2), N = 6, J = 4, zero = c(0, 0), I2 = diag(2),
    alpha = c(1, 1, 1))
  g <- jaba_graph(m, d)
  expect_null(g$cache$ir)  # only statements and data are read
  expect_identical(dims_of(g)[c("R", "s", "th", "one", "W", "V", "q", "p")],
    list(R = c(2L, 2L), s = 2L, th = c(6L, 2L), one = 2L, W = c(2L, 2L), V = c(2L, 2L), q = c(4L, 3L), p = 3L))
  expect_identical(dims_of(g), lapply(graph_ir(g)$vars[names(g$nodes)], \(v) as.integer(v$dims)))
  expect_identical(stats::setNames(as.data.frame(g)$values, names(g$nodes))[c("R", "th", "W", "q")], c(R = 4L, th = 12L, W = 4L, q = 12L))
  shown <- capture.output(print(g))
  for (tag in c("th ~ multi_normal(zero, sd = s, corr = R)  [6 x 2 values, by person]", "R ~ lkj_corr(2)  [2 x 2 values]", "q ~ dirichlet(alpha)  [4 x 3 values]")) {
    expect_true(any(grepl(tag, shown, fixed = TRUE)), label = tag)
  }
  # The export to jaba.torch has the same shape
  m2 <- jaba_model({
    w ~ dirichlet(alpha, dim = G)
    mu ~ normal(0, 2, dim = 3)
    z ~ categorical(w[group, ], dim = N) |> latent()
    y ~ normal(mu[z[person]], 1) |> manifest()
  })
  s <- graph_gllvam_spec(jaba_graph(m2, c(d, list(G = 2, group = rep(1:2, 3)))))$spec
  expect_identical(unclass(c(s$layer2_u, s$layer3_h)[[1L]][c("var", "shape", "dim", "unc_dim")]), list(var = "w", shape = I(2:3), dim = 6L, unc_dim = 4L))
})

test_that("the size of a vector is not read through a computed variable: the compiled model says it", {
  m <- jaba_model({
    g ~ normal(0, 1, dim = 2)
    al <- exp(X %*% g)
    w ~ dirichlet(al)
    y ~ categorical(w) |> manifest()
  })
  g <- jaba_graph(m, list(X = matrix(c(1, 1, 1, 0, 1, 2), 3, 2), y = c(1, 2, 3, 3)))
  expect_identical(dims_of(g)$w, 3L)
})

test_that("a covariate has one value for each element of the unknown that the same index reads", {
  m <- jaba_model({
    g ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] + g * x[person] + e[item, kind]) |> manifest()
  })
  d <- list(y = rep(0:1, 3), person = rep(1:3, 2), item = rep(1:2, each = 3), kind = rep(1, 6), N = 3, x = c(1, 2, 3), e = matrix(0, 2, 2))
  expect_s3_class(jaba_graph(m, d), "jaba_graph")
  # A person without answers was dropped and the others were numbered again, but x still has the old rows
  expect_error(jaba_graph(m, modifyList(d, list(x = 1:4))), "`x` has 4 values and `theta` has 3, but `person` is the index of both", fixed = TRUE)
  expect_error(jaba_graph(m, modifyList(d, list(x = 1:2))), "`x` has 2 values and `theta` has 3")
})
