test_that("dsl_translate emits per-variable rules and preserves jaba compatibility", {
  dat <- list(
    N = 4L, J = 3L, S = 2L,
    person = rep(1:4, each = 3L),
    item = rep(1:3, times = 4L),
    sub = c(1L, 1L, 2L)[rep(1:3, times = 4L)],
    y = c(1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 0L, 1L)
  )

  # 1. Mixed vi() + quadrature() + different quadrature(n_points = ...)
  m_mix <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1, dim = N) |> vi(method = "dadvi", S = 16)
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature(n_points = 7)
    y ~ bernoulli(logit = a[item] * (g[person] + s[person, sub] - b[item])) |> manifest()
  })
  tr_mix <- dsl_translate(m_mix, dat)
  expect_equal(tr_mix$rules$g, list(rule = "vi", method = "dadvi", S = 16))
  expect_equal(tr_mix$rules$s, list(rule = "quadrature", n_points = 7))
  # jaba compatibility: tr$latent keys stay strictly within c("quadrature","grid","laplace","sum","auto")
  expect_true(all(names(tr_mix$latent) %in% c("quadrature", "grid", "laplace", "sum", "auto")))

  # 2. Two quadrature variables with distinct point counts
  m_q2 <- jaba_model({
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1, dim = N) |> quadrature(n_points = 15)
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature(n_points = 5)
    y ~ bernoulli(logit = g[person] + s[person, sub] - b[item]) |> manifest()
  })
  tr_q2 <- dsl_translate(m_q2, dat)
  expect_equal(tr_q2$rules$g$n_points, 15)
  expect_equal(tr_q2$rules$s$n_points, 5)
})

test_that("ir_transform v2 handles static/dynamic bounds, Jacobians, open support, and ordered(lower)", {
  dat <- list(
    N = 4L, J = 3L, K = 3L,
    lo_vec = c(0.1, 0.2, 0.3),
    person = rep(1:4, each = 3L),
    item = rep(1:3, times = 4L),
    y = c(1L, 2L, 3L, 2L, 1L, 2L, 3L, 3L, 1L, 1L, 2L, 3L)
  )
  m <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J, upper = 5)
    b ~ normal(0, 2, dim = J, lower = -1)
    c_dyn ~ normal(0, 1, dim = J, lower = b)
    kap ~ normal(0, 2, dim = c(J, 2), lower = 2) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature(n_points = 7)
    y ~ ordered_logistic(a[item] * (theta[person] + c_dyn[item] - b[item]), kap[item, ]) |> manifest()
  })
  tr <- dsl_translate(m, dat)
  used <- all.names(tr$code)
  dat_all <- c(dat[names(dat) %in% used], tr$constants[names(tr$constants) %in% used])
  ir <- ir_compile(tr$code, dat_all)

  # Support intersection & dynamic bound flag
  sup_a <- ir_var_support(ir, "a")
  expect_equal(sup_a$support, c(0, 5))
  expect_false(sup_a$dynamic_bounds)

  sup_b <- ir_var_support(ir, "b")
  expect_equal(sup_b$support, c(-1, Inf))
  expect_false(sup_b$dynamic_bounds)

  sup_c <- ir_var_support(ir, "c_dyn")
  expect_equal(sup_c$support, c(-Inf, Inf))
  expect_true(sup_c$dynamic_bounds)

  # the kind of transformation of a variable, and what it needs
  expect_equal(ir_var_transform(ir, "a")$kind, "bounds")
  vt_kap <- ir_var_transform(ir, "kap", ordered = tr$ordered$kap)
  expect_equal(vt_kap$kind, "ordered")
  expect_equal(vt_kap$info$lower, 2)
  expect_equal(vt_kap$info$blocks, list(c(1L, 4L), c(2L, 5L), c(3L, 6L)), ignore_attr = TRUE)

  # Boundary collapse guard in IEEE-754 double precision
  collapsed <- ir_from_free(-500, c(100, 200))
  expect_equal(collapsed, 100)
  expect_false(ir_in_open_support(collapsed, c(100, 200)))
  expect_true(ir_in_open_support(150, c(100, 200)))

})

test_that("symbolic expression traits work without jitter_values numerical probing", {
  # 1. ir_linear_form: single-element affine, multi-element linear, range expansion, nonlinear
  lf1 <- ir_linear_form(quote(a[item[i]] * (theta[person[i]] - b[item[i]])), "theta")
  expect_true(lf1$ok)
  expect_true(lf1$single_elem)
  expect_equal(lf1$degree, 1L)
  expect_equal(lf1$c1, quote(a[item[i]]))

  lf_bt <- ir_linear_form(quote(theta[home[i]] - theta[away[i]]), "theta")
  expect_true(lf_bt$ok)
  expect_false(lf_bt$single_elem)
  expect_equal(length(lf_bt$terms), 2L)

  env_k <- list2env(list(K = 2L), parent = baseenv())
  lf_ip <- ir_linear_form(quote(inprod(X[i, 1:K], beta[1:K])), "beta", env = env_k)
  expect_true(lf_ip$ok)
  expect_false(lf_ip$single_elem)
  expect_equal(length(lf_ip$terms), 2L)

  expect_false(ir_linear_form(quote(exp(theta[i])), "theta")$ok)
  expect_false(ir_linear_form(quote(a * theta[i]^2), "theta")$ok)

  # 2. ir_scale_trait: precision vs variance vs direct sd
  st_prec <- ir_scale_trait(quote(1 / sqrt(tau[item[i]])), "tau")
  expect_true(st_prec$ok)
  expect_equal(st_prec$kind, "precision")
  expect_equal(st_prec$sd_power, -2)

  st_var <- ir_scale_trait(quote(2 * sqrt(s2[item[i]])), "s2")
  expect_true(st_var$ok)
  expect_equal(st_var$kind, "variance")
  expect_equal(st_var$sd_power, 2)

  st_sd <- ir_scale_trait(quote(sigma[item[i]]), "sigma")
  expect_false(st_sd$ok)
  expect_equal(st_sd$kind, "sd")

  # 3. ir_rasch_trait rejects 2PL even when initial slope a == 1, accepts Rasch
  dat_2pl <- list(N = 4L, J = 2L, person = rep(1:4, each = 2L), item = rep(1:2, times = 4L),
                  y = c(1L, 0L, 1L, 0L, 0L, 1L, 1L, 0L))
  m_2pl <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    eta <- a[item] * (theta[person] - b[item])
    y ~ bernoulli(logit = eta) |> manifest()
  })
  tr_2pl <- dsl_translate(m_2pl, dat_2pl)
  ir_2pl <- ir_compile(tr_2pl$code, dat_2pl, inits = list(a = c(1, 1), b = c(0, 0)))
  k_y2 <- which(vapply(ir_2pl$decls, \(d) identical(d$target, "y"), logical(1)))
  expect_false(ir_rasch_trait(ir_2pl, k_y2, "theta")$ok)
  expect_true(ir_rasch_trait(ir_2pl, k_y2, "theta", any_slope = TRUE)$ok)

  m_1pl <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  tr_1pl <- dsl_translate(m_1pl, dat_2pl)
  ir_1pl <- ir_compile(tr_1pl$code, dat_2pl)
  k_y1 <- which(vapply(ir_1pl$decls, \(d) identical(d$target, "y"), logical(1)))
  rt1 <- ir_rasch_trait(ir_1pl, k_y1, "theta")
  expect_true(rt1$ok)
  expect_equal(rt1$c1, 1)
})
