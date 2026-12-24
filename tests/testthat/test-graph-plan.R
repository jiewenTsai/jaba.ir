test_that("dsl_translate emits per-variable rules and preserves jaba compatibility", {
  dat <- list(
    N = 4L, J = 3L, S = 2L,
    person = rep(1:4, each = 3L),
    item = rep(1:3, times = 4L),
    sub = c(1L, 1L, 2L)[rep(1:3, times = 4L)],
    y = c(1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 0L, 1L)
  )

  # 1. Mixed vi() + quadrature() + different quadrature(points = ...)
  m_mix <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1, dim = N) |> vi(method = "dadvi", S = 16)
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature(points = 7)
    y ~ bernoulli(logit = a[item] * (g[person] + s[person, sub] - b[item]), observed = TRUE)
  })
  tr_mix <- dsl_translate(m_mix, dat)
  expect_equal(tr_mix$rules$g, list(rule = "vi", method = "dadvi", S = 16))
  expect_equal(tr_mix$rules$s, list(rule = "quadrature", points = 7))
  # jaba compatibility: tr$latent keys stay strictly within c("quadrature","grid","laplace","sum","auto")
  expect_true(all(names(tr_mix$latent) %in% c("quadrature", "grid", "laplace", "sum", "auto")))
  expect_equal(tr_mix$sr_adaptive, 7)
  expect_equal(tr_mix$vi, list(vi_method = "dadvi", S = 16))

  # 2. Two quadrature variables with distinct point counts
  m_q2 <- jaba_model({
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1, dim = N) |> quadrature(points = 15)
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature(points = 5)
    y ~ bernoulli(logit = g[person] + s[person, sub] - b[item], observed = TRUE)
  })
  tr_q2 <- dsl_translate(m_q2, dat)
  expect_equal(tr_q2$rules$g$points, 15)
  expect_equal(tr_q2$rules$s$points, 5)
  expect_equal(tr_q2$sr_adaptive, c(g = 15L, s = 5L))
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
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
    y ~ ordered_logistic(a[item] * (theta[person] + c_dyn[item] - b[item]), kap[item, ], observed = TRUE)
  })
  tr <- dsl_translate(m, dat)
  used <- all.names(tr$code)
  dat_all <- c(dat[names(dat) %in% used], tr$constants[names(tr$constants) %in% used])
  ir <- ir_compile(tr$code, dat_all)
  ir <- ir_fill_inits(ir, ordered = tr$ordered)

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

  # ir_var_transform & value_tr roundtrip + finite-difference Jacobian
  vt_a <- ir_var_transform(ir, "a")
  expect_equal(vt_a$kind, "bounds")
  th_a <- value_tr$bounds$forward(ir$values$a, vt_a$info, "a")
  bk_a <- value_tr$bounds$backward(th_a, ir$values$a, vt_a$info)
  expect_equal(as.numeric(bk_a$x), as.numeric(ir$values$a), tolerance = 1e-12)
  eps <- 1e-6
  num_jac_a <- sum(vapply(seq_along(th_a), \(i) {
    tp <- th_a; tm <- th_a; tp[i] <- tp[i] + eps; tm[i] <- tm[i] - eps
    xp <- value_tr$bounds$backward(tp, ir$values$a, vt_a$info)$x[i]
    xm <- value_tr$bounds$backward(tm, ir$values$a, vt_a$info)$x[i]
    log((xp - xm) / (2 * eps))
  }, numeric(1)))
  expect_equal(bk_a$jac, num_jac_a, tolerance = 1e-7)

  vt_kap <- ir_var_transform(ir, "kap", ordered = tr$ordered$kap)
  expect_equal(vt_kap$kind, "ordered")
  expect_equal(vt_kap$info$lower, 2)
  expect_true(all(ir$values$kap > 2))
  for (blk in vt_kap$info$blocks) expect_true(all(diff(ir$values$kap[blk]) > 0))
  th_kap <- value_tr$ordered$forward(ir$values$kap, vt_kap$info, "kap")
  bk_kap <- value_tr$ordered$backward(th_kap, ir$values$kap, vt_kap$info)
  expect_equal(as.numeric(bk_kap$x), as.numeric(ir$values$kap), tolerance = 1e-12)

  # Boundary collapse guard in IEEE-754 double precision
  collapsed <- ir_from_free(-500, c(100, 200))
  expect_equal(collapsed, 100)
  expect_false(ir_in_open_support(collapsed, c(100, 200)))
  expect_true(ir_in_open_support(150, c(100, 200)))

  # transform_values(..., with_jacobian = FALSE)
  ir_lay <- list(values = list(a = ir$values$a), layer = list(transform = list(a = vt_a)))
  ir_validate(ir_lay)
  p_named <- stats::setNames(th_a, rep("a", length(th_a)))
  tv_with <- transform_values(ir_lay, p_named, with_jacobian = TRUE)
  tv_no <- transform_values(ir_lay, p_named, with_jacobian = FALSE)
  expect_equal(tv_no$values, tv_with$values)
  expect_equal(tv_no$jac, 0)
  expect_true(tv_with$jac != 0)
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

  # 3. ir_cat_deps on NRM even when slope initial values are identically 0
  dat_nrm <- list(
    N = 4L, J = 2L, K = 3L,
    person = rep(1:4, each = 2L),
    item = rep(1:2, times = 4L),
    y = c(1L, 2L, 3L, 1L, 2L, 3L, 1L, 2L)
  )
  m_nrm <- jaba_model({
    sl ~ normal(0, 1, dim = c(J, K))
    ic ~ normal(0, 1, dim = c(J, K))
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
    y ~ categorical(logit = sl[item, ] * theta[person] + ic[item, ], observed = TRUE)
  })
  tr_nrm <- dsl_translate(m_nrm, dat_nrm)
  ir_nrm <- ir_compile(tr_nrm$code, c(dat_nrm, tr_nrm$constants),
                       inits = list(sl = matrix(0, 2, 3), ic = matrix(0, 2, 3)))
  k_obs <- which(vapply(ir_nrm$decls, \(d) identical(d$dist, "dcatlogit"), logical(1)))
  cd <- ir_cat_deps(ir_nrm, k_obs, "theta")
  expect_true(cd$affine)
  expect_equal(cd$est_z0, "ic")
  expect_equal(cd$est_z1, "sl")

  # 4. ir_rasch_trait rejects 2PL even when initial slope a == 1, accepts Rasch
  dat_2pl <- list(N = 4L, J = 2L, person = rep(1:4, each = 2L), item = rep(1:2, times = 4L),
                  y = c(1L, 0L, 1L, 0L, 0L, 1L, 1L, 0L))
  m_2pl <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    eta <- a[item] * (theta[person] - b[item])
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  tr_2pl <- dsl_translate(m_2pl, dat_2pl)
  ir_2pl <- ir_compile(tr_2pl$code, dat_2pl, inits = list(a = c(1, 1), b = c(0, 0)))
  k_y2 <- which(vapply(ir_2pl$decls, \(d) identical(d$target, "y"), logical(1)))
  expect_false(ir_rasch_trait(ir_2pl, k_y2, "theta")$ok)
  expect_true(ir_rasch_trait(ir_2pl, k_y2, "theta", any_slope = TRUE)$ok)

  m_1pl <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  tr_1pl <- dsl_translate(m_1pl, dat_2pl)
  ir_1pl <- ir_compile(tr_1pl$code, dat_2pl)
  k_y1 <- which(vapply(ir_1pl$decls, \(d) identical(d$target, "y"), logical(1)))
  rt1 <- ir_rasch_trait(ir_1pl, k_y1, "theta")
  expect_true(rt1$ok)
  expect_equal(rt1$c1, 1)
})

test_that("ir_graph_plan classifies elimination trees, ML vs MAP scopes, and polytomous bifactor", {
  # 1. Polytomous GRM Bifactor + ir_auto_layers bifactor recognition
  dat_bf <- list(
    N = 4L, J = 4L, S = 2L,
    person = rep(1:4, each = 4L),
    item = rep(1:4, times = 4L),
    sub = c(1L, 1L, 2L, 2L)[rep(1:4, times = 4L)],
    y = rep(1:3, length.out = 16L)
  )
  m_bf <- jaba_model({
    a_g ~ lognormal(0, 0.5, dim = J)
    a_s ~ lognormal(0, 0.5, dim = J)
    kap ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    g ~ normal(0, 1, dim = N) |> quadrature(points = 5)
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature(points = 5)
    eta <- a_g[item] * g[person] + a_s[item] * s[person, sub]
    y ~ ordered_logistic(eta, kap[item, ], observed = TRUE)
  })
  tr_bf <- dsl_translate(m_bf, dat_bf)
  used_bf <- all.names(tr_bf$code)
  ir_bf <- ir_compile(tr_bf$code, c(dat_bf[names(dat_bf) %in% used_bf], tr_bf$constants))
  gp_bf <- ir_graph_plan(ir_bf, rules = tr_bf$rules, ordered = tr_bf$ordered)
  expect_equal(gp_bf$elim_tree$kind, "bifactor")
  expect_equal(gp_bf$elim_tree$gen, "g")
  expect_equal(gp_bf$elim_tree$spec, "s")
  expect_equal(gp_bf$elim_tree$person, rep(1:4, times = 2L))
  # ir_auto_layers keeps both g and s in sr rather than demoting g to random
  al_bf <- ir_auto_layers(ir_bf, names(dat_bf), latent = c("g", "s"))
  expect_setequal(al_bf$sr, c("g", "s"))
  expect_length(al_bf$random, 0L)

  # 2. Hierarchical ML vs MAP active_decls vs EMVS spike-and-slab
  dat_h <- list(
    N = 4L, J = 3L,
    person = rep(1:4, each = 3L),
    item = rep(1:3, times = 4L),
    X = seq(-1, 1, length.out = 12L),
    y = c(1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 0L, 1L)
  )
  m_h <- jaba_model({
    mu_b ~ normal(0, 5)
    sigma_b ~ lognormal(0, 0.5)
    b ~ normal(mu_b, sigma_b, dim = J) |> laplace()
    beta ~ normal(0, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 5)
    y ~ bernoulli(logit = theta[person] - b[item] + beta * X, observed = TRUE)
  })
  tr_h <- dsl_translate(m_h, dat_h)
  ir_h <- ir_compile(tr_h$code, dat_h)
  gp_ml <- ir_graph_plan(ir_h, rules = tr_h$rules, prior = "ml")
  gp_map <- ir_graph_plan(ir_h, rules = tr_h$rules, prior = "map")
  k_b <- which(vapply(ir_h$decls, \(d) identical(d$target, "b"), logical(1)))
  k_mub <- which(vapply(ir_h$decls, \(d) identical(d$target, "mu_b"), logical(1)))
  k_beta <- which(vapply(ir_h$decls, \(d) identical(d$target, "beta"), logical(1)))
  expect_true(k_b %in% gp_ml$active_decls)
  expect_false(k_mub %in% gp_ml$active_decls)
  expect_false(k_beta %in% gp_ml$active_decls)
  expect_true(k_mub %in% gp_map$active_decls)
  expect_true(k_beta %in% gp_map$active_decls)
  # Data covariate vs index-only data
  k_y <- which(vapply(ir_h$decls, \(d) identical(d$target, "y"), logical(1)))
  expect_equal(gp_ml$decls[[k_y]]$data_covariates, "X")
  expect_setequal(gp_ml$decls[[k_y]]$data_reads, c("person", "item", "X"))
  # Sparsity pattern: mu_b and sigma_b co-occur in b, not with beta
  expect_true(gp_ml$nz_pattern["mu_b", "sigma_b"])
  expect_false(gp_ml$nz_pattern["mu_b", "beta"])

  # 3. HO-DINA product (quadrature + enumerate -> has_discrete = TRUE)
  dat_hd <- list(N = 4L, J = 2L, K = 2L, person = rep(1:4, each = 2L), item = rep(1:2, times = 4L),
                 y = c(1L, 0L, 1L, 1L, 0L, 0L, 1L, 0L))
  m_hd <- jaba_model({
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 5)
    alpha ~ bernoulli(logit = theta, dim = c(N, K)) |> enumerate()
    slip ~ beta(1, 5, dim = J)
    y ~ bernoulli(p = (1 - slip[item]) * alpha[person, 1] + 0.1 * (1 - alpha[person, 1]), observed = TRUE)
  })
  tr_hd <- dsl_translate(m_hd, dat_hd)
  ir_hd <- ir_compile(tr_hd$code, dat_hd)
  gp_hd <- ir_graph_plan(ir_hd, rules = tr_hd$rules)
  expect_equal(gp_hd$elim_tree$kind, "product")
  expect_true(gp_hd$elim_tree$has_discrete)
})

test_that("ir_graph_plan scales O(#decls) on a 1,000,000-row model", {
  N <- 50000L
  J <- 20L
  n_obs <- N * J
  dat_1m <- list(
    N = N, J = J,
    person = rep.int(seq_len(N), J),
    item = rep(seq_len(J), each = N),
    y = rep_len(c(0L, 1L), n_obs)
  )
  m_1m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  tr_1m <- dsl_translate(m_1m, dat_1m)
  ir_1m <- ir_compile(tr_1m$code, dat_1m)
  t0 <- proc.time()[["elapsed"]]
  gp_1m <- ir_graph_plan(ir_1m, rules = tr_1m$rules)
  dt <- proc.time()[["elapsed"]] - t0
  expect_equal(gp_1m$elim_tree$kind, "independent_1d")
  expect_equal(gp_1m$elim_tree$n_units, N)
  # 0.7 s on Apple M4, 2.6 s on a GitHub runner; an R loop over the rows would take far longer than the limit
  expect_lt(dt, 10)
})
