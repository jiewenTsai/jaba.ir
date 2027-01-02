test_that("ordered() on 2D defaults to axis = 2 and accepts positional axis", {
  N <- 10L
  J <- 4L
  d <- expand.grid(person = seq_len(N), item = seq_len(J))
  d$y <- sample.int(3L, nrow(d), replace = TRUE)
  d_list <- list(person = d$person, item = d$item, y = d$y, N = N, J = J)

  m_def <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    a ~ lognormal(0, 0.5, dim = J)
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    y ~ ordered_logistic(a[item] * theta[person], k[item, ]) |> manifest()
  })
  g_def <- jaba_graph(m_def, d_list) |> integrate_out(theta)
  sp_def <- graph_gllvam_spec(g_def)$spec
  k_blk <- Filter(\(b) identical(b$var, "k"), sp_def$layer2_u)[[1L]]
  expect_identical(as.integer(k_blk$ordered_axis), 2L)

  m_pos <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    a ~ lognormal(0, 0.5, dim = J)
    k ~ ordered(normal(0, 2, dim = c(J, 2)), 2)
    y ~ ordered_logistic(a[item] * theta[person], k[item, ]) |> manifest()
  })
  g_pos <- jaba_graph(m_pos, d_list) |> integrate_out(theta)
  sp_pos <- graph_gllvam_spec(g_pos)$spec
  k_pos <- Filter(\(b) identical(b$var, "k"), sp_pos$layer2_u)[[1L]]
  expect_identical(as.integer(k_pos$ordered_axis), 2L)
})

test_that("the arguments of a prior reach the spec in the order of the language, however they are written", {
  N <- 10L
  J <- 4L
  d <- expand.grid(person = seq_len(N), item = seq_len(J))
  m <- jaba_model({
    mu ~ student_t(nu = 3, 0, 2)
    s ~ inv_gamma(beta = 2, alpha = 5)
    tau ~ pc_sd(alpha = 0.05, u = 2)
    a ~ uniform(upper = 3, lower = 0.5, dim = J)
    c0 ~ uniform(-2, 3)
    b ~ normal(0, tau, dim = J)
    theta ~ normal(0, s, dim = N) |> latent()
    y ~ bernoulli(logit = mu + c0 + a[item] * theta[person] - b[item]) |> manifest()
  })
  sp <- graph_gllvam_spec(jaba_graph(m, list(person = d$person, item = d$item, y = rep(0:1, 20), N = N, J = J)))$spec
  blocks <- c(sp$layer2_u, sp$layer3_h)
  vals <- \(v) vapply(Filter(\(b) identical(b$var, v), blocks)[[1L]]$arg_asts, `[[`, numeric(1), "val")
  expect_equal(vals("mu"), c(3, 0, 2))
  expect_equal(vals("s"), c(5, 2))
  expect_equal(vals("tau"), c(2, 0.05))
  expect_equal(vals("a"), c(0.5, 3))
  low <- Filter(\(b) identical(b$var, "c0"), blocks)[[1L]]$arg_asts[[1L]]
  expect_identical(c(low$fn, low$args[[1L]]$val), c("neg", "2")) # a negative bound keeps its sign
})

test_that("graph_gllvam_spec errors explicitly instead of silently dropping unsupported features", {
  N <- 10L
  J <- 4L
  d <- expand.grid(person = seq_len(N), item = seq_len(J))
  d$y <- rbinom(nrow(d), 1L, 0.5)
  d_list <- list(person = d$person, item = d$item, y = d$y, N = N, J = J,
                 P0 = diag(2), fl = c(1, NA, NA, NA))

  # Truncated bounds on non-uniform prior must error
  m_bnd <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    b ~ normal(0, 1, upper = 0, dim = J)
    y ~ bernoulli(logit = theta[person] + b[item]) |> manifest()
  })
  g_bnd <- jaba_graph(m_bnd, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_bnd), "upper")

  # fix(..., as_data = TRUE) must error
  m_fixd <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    b ~ normal(0, 1, dim = J) |> fix(fl, as_data = TRUE)
    y ~ bernoulli(logit = theta[person] + b[item]) |> manifest()
  })
  g_fixd <- jaba_graph(m_fixd, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_fixd), "as_data")

  # multi_normal(prec = ...) on Layer 1 must error instead of substituting I
  m_prec <- jaba_model({
    theta ~ multi_normal(c(0, 0), prec = P0, dim = N)
    b ~ normal(0, 1, dim = J)
    y ~ bernoulli(logit = theta[person, 1] + theta[person, 2] + b[item]) |> manifest()
  })
  g_prec <- jaba_graph(m_prec, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_prec), "prec")
})
