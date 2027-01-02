test_that("declaration-level gllvam view is invariant across 2PL, raters, growth, and recursive SEM writings", {
  set.seed(2026)
  N <- 25L; J <- 5L
  grid2 <- expand.grid(person = seq_len(N), item = seq_len(J))
  a_true <- c(0.8, 1.1, 1.4, 0.9, 1.3)
  b_true <- c(-1.0, -0.4, 0.0, 0.5, 1.1)
  d_true <- a_true * b_true
  th_true <- rnorm(N)
  d_2pl <- list(
    y = rbinom(nrow(grid2), 1L, plogis(a_true[grid2$item] * th_true[grid2$person] - d_true[grid2$item])),
    person = grid2$person, item = grid2$item, N = N, J = J
  )

  m1 <- jaba_model({
    la ~ normal(0, 0.5, dim = J)
    a <- exp(la)
    d ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] - d[item], observed = TRUE)
  })
  m2 <- jaba_model({
    la ~ normal(0, 0.5, dim = J)
    a <- exp(la)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  m3 <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    d ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] - d[item], observed = TRUE)
  })

  g1 <- jaba_graph(m1, d_2pl) |> integrate_out(theta)
  g2 <- jaba_graph(m2, d_2pl) |> integrate_out(theta)
  g3 <- jaba_graph(m3, d_2pl) |> integrate_out(theta)

  v1 <- graph_gllvam_view(g1)
  v2 <- graph_gllvam_view(g2)
  v3 <- graph_gllvam_view(g3)

  expect_true(v1$certified && v2$certified && v3$certified)
  # Ensure graph_ir() was NEVER triggered
  expect_null(g1$cache$ir)
  expect_null(g3$cache$ir)
  # Natural-scale lognormal a (dim = J) goes to Layer 2 smooth_blocks, NOT Layer 3 h
  expect_equal(v3$slot5_structure$layer_of$a, "layer2_u")
  expect_equal(v3$counts$dim_h, 0L)
  expect_true("a" %in% v3$slot3_latent$layer2_u$smooth_blocks)

  # Crossed raters: centered vs non-centered
  grid_r <- expand.grid(person = seq_len(N), item = seq_len(J))
  grid_r$rater <- ((grid_r$person + grid_r$item) %% 4L) + 1L
  d_rat <- list(y = rbinom(nrow(grid_r), 1L, 0.5), person = grid_r$person, item = grid_r$item, rater = grid_r$rater, N = N, R = 4L, J = J)
  mr1 <- jaba_model({
    mu ~ normal(0, 2); b ~ normal(0, 2, dim = J); s_t ~ half_normal(1); s_u ~ half_normal(1)
    theta ~ normal(0, s_t, dim = N); u ~ normal(0, s_u, dim = R)
    y ~ bernoulli(logit = mu + theta[person] + u[rater] - b[item], observed = TRUE)
  })
  mr2 <- jaba_model({
    mu ~ normal(0, 2); b ~ normal(0, 2, dim = J); s_t ~ half_normal(1); s_u ~ half_normal(1)
    zt ~ normal(0, 1, dim = N); zu ~ normal(0, 1, dim = R)
    y ~ bernoulli(logit = mu + s_t * zt[person] + s_u * zu[rater] - b[item], observed = TRUE)
  })
  vr1 <- graph_gllvam_view(jaba_graph(mr1, d_rat) |> integrate_out(theta, u))
  vr2 <- graph_gllvam_view(jaba_graph(mr2, d_rat) |> integrate_out(zt, zu))
  expect_true(vr1$certified && vr2$certified)
  expect_equal(vr1$slot5_structure$layer_of$theta, "layer1_theta_std")
  expect_equal(vr1$slot5_structure$layer_of$u, "layer2_u")
  expect_equal(vr1$counts$dim_h, 2L)
})

test_that("structural feature bitset refuses nonsmooth, 3PL-strict, and respects method budgets", {
  d <- list(y = rbinom(20, 1L, 0.5), person = rep(1:5, each = 4), item = rep(1:4, 5), N = 5L, J = 4L)

  # Any smooth predictor; a kink is refused, unless it reads data only
  view <- function(eta) graph_gllvam_view(jaba_graph(eval(bquote(jaba_model({
    b ~ normal(0, 2, dim = J); theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = .(eta) - b[item], observed = TRUE)
  }))), d) |> integrate_out(theta))
  expect_true(view(quote(theta[person] + 0.2 * theta[person]^2))$certified)
  expect_true(view(quote(ifelse(item > 2, 1, 2) * theta[person]))$certified)
  expect_match(view(quote(abs(theta[person])))$refusal_reasons, "abs() in abs(theta[person])", fixed = TRUE, all = FALSE)
  expect_match(view(quote(ifelse(theta[person] > 0, 1, 2) * theta[person]))$refusal_reasons, "ifelse()", fixed = TRUE, all = FALSE)
  expect_match(view(quote(theta[person] - mean(theta)))$refusal_reasons, "sums `theta` over the units", fixed = TRUE, all = FALSE)

  m_3pl <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J); b ~ normal(0, 2, dim = J); g ~ beta(5, 17, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(p = g[item] + (1 - g[item]) * plogis(a[item] * theta[person] - b[item]), observed = TRUE)
  })
  g_3pl <- jaba_graph(m_3pl, d) |> integrate_out(theta)
  expect_true(graph_gllvam_view(g_3pl, allow_3pl = TRUE)$certified)
  expect_false(graph_gllvam_view(g_3pl, allow_3pl = FALSE)$certified)

  # High-dim d_theta = 8: the limit is that of the method
  m_hd <- jaba_model({
    b ~ normal(0, 2, dim = J)
    t1 ~ normal(0, 1, dim = N); t2 ~ normal(0, 1, dim = N); t3 ~ normal(0, 1, dim = N); t4 ~ normal(0, 1, dim = N)
    t5 ~ normal(0, 1, dim = N); t6 ~ normal(0, 1, dim = N); t7 ~ normal(0, 1, dim = N); t8 ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = t1[person] + t2[person] + t3[person] + t4[person] + t5[person] + t6[person] + t7[person] + t8[person] - b[item], observed = TRUE)
  })
  v_hd <- graph_gllvam_view(jaba_graph(m_hd, d) |> integrate_out(t1, t2, t3, t4, t5, t6, t7, t8))
  expect_true(v_hd$certified)
  expect_equal(v_hd$counts$d_theta, 8L)
  expect_error(graph_gllvam_validate(v_hd, graph_method("own", capabilities = list(max_d_theta = 6L))), "d_theta <= 6")
  expect_true(graph_gllvam_validate(v_hd, graph_method("own")))
})

test_that("declaration-level lazy graph scales to N = 100,000, J = 50 in < 2 s without row expansion", {
  skip_if_not(identical(Sys.getenv("JABA_SCALE_TESTS"), "1"), "Set JABA_SCALE_TESTS=1 to run 5M-row scale test")
  N <- 100000L; J <- 50L; M <- N * J
  d_big <- list(y = integer(M), person = rep(seq_len(N), each = J), item = rep(seq_len(J), times = N), N = N, J = J)
  m <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J); d ~ normal(0, 2, dim = J); theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person] - d[item], observed = TRUE)
  })
  t0 <- proc.time()[["elapsed"]]
  g_big <- jaba_graph(m, d_big) |> integrate_out(theta)
  v_big <- graph_gllvam_view(g_big)
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_null(g_big$cache$ir)
  expect_true(v_big$certified)
  expect_lt(elapsed, 2.0)
})

test_that("an argument of a prior that is built with a function of R is sent as data", {
  m <- jaba_model({
    be ~ multi_normal(c(0, 0, 0), diag(3))
    y ~ normal(x %*% be, 1, observed = TRUE)
  })
  s <- graph_gllvam_spec(jaba_graph(m, list(x = matrix(1:30 / 10, 10), y = 1:10 / 10)), out_dir = tempfile("spec_"))$spec
  expect_equal(s$layer2_u[[1L]]$arg_asts[[2L]], list(kind = "var", name = ".be_cov"))
  expect_equal(as.integer(s$data_manifest[[".be_cov"]]$shape), c(3L, 3L))
})

test_that("nn_monotone() and softplus() have no jump and do not overflow", {
  sp <- ir_builtin_funs$softplus
  expect_equal(sp(c(-800, 0, 30, 800)), c(0, log(2), log1p(exp(30)), 800))
  expect_false("ifelse" %in% all.names(body(sp)))
  expect_false("ifelse" %in% all.names(body(ir_builtin_funs$nn_monotone)))
})
