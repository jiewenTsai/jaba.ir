# ==============================================================================
# Knife 1: One Obvious Way + Composable Pipes + First-Class cut() + K-component mixture()
# ==============================================================================

test_that("Knife 1: composable pipes work in arbitrary order and reject duplicates/conflicts", {
  dat <- list(y = c(1L, 0L, 1L, 0L), item = c(1L, 2L, 1L, 2L), cohort = c(1L, 1L, 2L, 2L), J = 2L)

  m1 <- jaba_model({
    a ~ normal(0, 5, dim = J) |> fix(c(1, NA)) |> cut(se = "md", from = y[cohort == 1])
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  m2 <- jaba_model({
    a ~ normal(0, 5, dim = J) |> cut(se = "md", from = y[cohort == 1]) |> fix(c(1, NA))
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  tr1 <- dsl_translate(m1, dat)
  tr2 <- dsl_translate(m2, dat)
  expect_identical(tr1$cut$vars, "a")
  expect_identical(tr1$cut$args$se, "md")
  expect_identical(deparse1(tr1$cut$from), "y[cohort == 1]")
  expect_identical(tr1$cut, tr2$cut)
  expect_identical(tr1$fix, tr2$fix)

  # Duplicate modifier rejected
  m_dup <- jaba_model({
    a ~ normal(0, 5, dim = J) |> fix(c(1, NA)) |> fix(c(1, NA))
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  expect_error(dsl_translate(m_dup, dat), "repeats")

  # Conflict: method + fix rejected
  m_conf <- jaba_model({
    a ~ normal(0, 5, dim = J) |> fix(c(1, NA)) |> quadrature()
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  expect_error(dsl_translate(m_conf, dat), "cannot combine integration")

  # Invalid cut(se = ...) rejected
  m_bad_se <- jaba_model({
    a ~ normal(0, 5, dim = J) |> cut(se = "bogus")
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_se, dat), "cut\\(se =\\)")
})

test_that("Knife 1: strict mode rejects integrate(), legacy link aliases, and bare mixture()/loglik(); strict = FALSE allows them", {
  dat <- list(y = c(1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L), N = 2L)

  m_int <- jaba_model({
    theta ~ normal(0, 1, dim = N) |> integrate(points = 11)
    y ~ bernoulli(logit = theta[person], observed = TRUE)
  })
  expect_error(dsl_translate(m_int, dat), "integrate\\(\\)` is removed")
  tr_int_leg <- dsl_translate(m_int, dat, strict = FALSE)
  expect_identical(tr_int_leg$latent$quadrature, "theta")
  expect_identical(tr_int_leg$sr_adaptive, 11)

  m_link_bad <- jaba_model({
    mu ~ normal(0, 1)
    p <- inv_logit(mu)
    y ~ bernoulli(p = p, observed = TRUE)
  })
  expect_error(dsl_translate(m_link_bad, dat), "plogis\\(\\)")
  tr_link_leg <- dsl_translate(m_link_bad, dat, strict = FALSE)
  expect_true(grepl("ilogit", deparse1(tr_link_leg$code)))

  m_link_ok <- jaba_model({
    mu ~ normal(0, 1)
    p <- plogis(mu)
    y ~ bernoulli(p = p, observed = TRUE)
  })
  tr_link_ok <- dsl_translate(m_link_ok, dat)
  expect_true(grepl("ilogit", deparse1(tr_link_ok$code)))

  # Bare loglik / mixture fail in strict mode, pass in strict = FALSE
  dat_m <- list(y = c(0.1, 0.2, 2.1, 2.3), rt = c(1.0, 1.1, 0.4, 0.5))
  m_bare_ll <- jaba_model({
    mu ~ normal(0, 1)
    loglik(-0.5 * (y - mu)^2)
  })
  expect_error(dsl_translate(m_bare_ll, dat_m), "bare `loglik")
  expect_silent(dsl_translate(m_bare_ll, dat_m, strict = FALSE))

  m_bare_mix <- jaba_model({
    w ~ beta(1, 1)
    m1 ~ normal(0, 2)
    m2 ~ normal(2, 2)
    mixture(w, { y ~ normal(m1, 1); rt ~ normal(1, 0.5) }, { y ~ normal(m2, 1); rt ~ normal(0.5, 0.5) })
  })
  expect_error(dsl_translate(m_bare_mix, dat_m), "bare `mixture")
  expect_silent(dsl_translate(m_bare_mix, dat_m, strict = FALSE))
})

test_that("Knife 1: general K >= 3 single-outcome and multi-outcome c(y, rt) ~ mixture(..., observed = TRUE) lowers cleanly", {
  dat <- list(
    y = c(-2.0, 0.1, 2.5, -1.8, 0.2, 2.2),
    rt = c(1.5, 1.0, 0.5, 1.4, 0.9, 0.6),
    alpha = c(1, 1, 1)
  )
  # 3-component single outcome
  m3_single <- jaba_model({
    w ~ dirichlet(alpha)
    mu ~ normal(0, 3, dim = 3)
    y ~ mixture(w, normal(mu[1], 1), normal(mu[2], 1), normal(mu[3], 1), observed = TRUE)
  })
  tr_s <- dsl_translate(m3_single, dat)
  expect_true(grepl("log_mix_k", deparse1(tr_s$code)))
  ir_s <- ir_compile(tr_s$code, utils::modifyList(dat, c(tr_s$constants, tr_s$data)),
    inits = list(w = c(0.3, 0.4, 0.3), mu = c(-2, 0, 2)))
  expect_true(ir_validate(ir_layer(ir_s, utils::modifyList(dat, c(tr_s$constants, tr_s$data)),
    fixed = c("w", "mu"), bayes = TRUE)))

  # 3-component multi-outcome joint mixture
  m3_joint <- jaba_model({
    w ~ dirichlet(alpha)
    mu_y ~ normal(0, 3, dim = 3)
    mu_rt ~ normal(1, 1, dim = 3)
    c(y, rt) ~ mixture(
      w,
      { y ~ normal(mu_y[1], 1); rt ~ normal(mu_rt[1], 0.5) },
      { y ~ normal(mu_y[2], 1); rt ~ normal(mu_rt[2], 0.5) },
      { y ~ normal(mu_y[3], 1); rt ~ normal(mu_rt[3], 0.5) },
      observed = TRUE
    )
  })
  tr_j <- dsl_translate(m3_joint, dat)
  expect_true(grepl("log_mix_k", deparse1(tr_j$code)))

  # Mismatched LHS targets in a component block fails fast
  m3_bad <- jaba_model({
    w ~ dirichlet(alpha)
    mu_y ~ normal(0, 3, dim = 3)
    c(y, rt) ~ mixture(
      w,
      { y ~ normal(mu_y[1], 1) },
      { y ~ normal(mu_y[2], 1); rt ~ normal(1, 0.5) },
      { y ~ normal(mu_y[3], 1); rt ~ normal(1, 0.5) },
      observed = TRUE
    )
  })
  expect_error(dsl_translate(m3_bad, dat), "does not match LHS")

  # Verify log_mix_k numerical accuracy matches exact logsumexp
  w_num <- c(0.2, 0.5, 0.3)
  lp1 <- dnorm(0.5, -1, 1, log = TRUE)
  lp2 <- dnorm(0.5, 0, 1, log = TRUE)
  lp3 <- dnorm(0.5, 2, 1, log = TRUE)
  got <- jaba.ir:::ir_builtin_funs$log_mix_k(w_num, lp1, lp2, lp3)
  ref <- log(w_num[1] * exp(lp1) + w_num[2] * exp(lp2) + w_num[3] * exp(lp3))
  expect_equal(got, ref, tolerance = 1e-13)
})

# ==============================================================================
# Knife 2: ordered(), tie(), multi_normal(mu, sd =, corr =)
# ==============================================================================

test_that("Knife 2: |> ordered() transform round-trips with exact Jacobian and strict GRM enforces it", {
  dat <- list(y = c(1L, 2L, 3L, 2L), person = c(1L, 1L, 2L, 2L), item = c(1L, 2L, 1L, 2L), N = 2L, J = 2L, K = 2L)

  # Strict mode rejects GRM cutpoints without |> ordered()
  m_unord <- jaba_model({
    cut ~ normal(0, 5, dim = c(J, K))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(theta[person], cut[item, ], observed = TRUE)
  })
  expect_error(dsl_translate(m_unord, dat), "must be constrained with `\\|> ordered\\(\\)`")

  # With |> ordered(): translates, compiles, plans ordered transform, and passes ir_validate()
  m_ord <- jaba_model({
    cut ~ normal(0, 5, dim = c(J, K)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(theta[person], cut[item, ], observed = TRUE)
  })
  tr <- dsl_translate(m_ord, dat)
  expect_identical(tr$ordered$cut$axis, 2L)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  init_cut <- matrix(c(-1.0, -0.5, 0.8, 1.2), nrow = 2, ncol = 2)
  ir <- ir_compile(tr$code, ir_data, inits = list(cut = init_cut))
  ir <- ir_layer(ir, ir_data, fixed = "cut", sr = "theta", ordered_par = tr$ordered, bayes = TRUE)
  expect_true(ir_validate(ir))
  expect_identical(ir$layer$transform$cut$kind, "ordered")

  # Numerical round-trip & exact Jacobian (finite-difference determinant check)
  info <- ir$layer$transform$cut$info
  th <- value_tr$ordered$forward(init_cut, info, "cut")
  back <- value_tr$ordered$backward(th, array(0, dim = c(2, 2)), info)
  expect_equal(back$x, init_cut, tolerance = 1e-12)
  # Numerical Jacobian matrix d(vec(x))/d(th)
  eps <- 1e-7
  J_mat <- sapply(seq_along(th), \(m) {
    tp <- th; tp[m] <- tp[m] + eps
    tm <- th; tm[m] <- tm[m] - eps
    (as.numeric(value_tr$ordered$backward(tp, array(0, c(2, 2)), info)$x) -
     as.numeric(value_tr$ordered$backward(tm, array(0, c(2, 2)), info)$x)) / (2 * eps)
  })
  expect_equal(back$jac, log(abs(det(J_mat))), tolerance = 1e-7)

  # Non-ascending starting values fail fast
  bad_cut <- matrix(c(1.0, -0.5, 0.2, 1.2), nrow = 2, ncol = 2)
  expect_error(value_tr$ordered$forward(bad_cut, info, "cut"), "strictly ascending")
})

test_that("Knife 2: |> tie(map) and |> fix() lower to single free param per group with zero prior double-counting", {
  # Multi-group loading invariance: J = 4 items, G = 2 groups
  # Item 1 fixed to 1 in both groups; items 2-3 tied across groups; item 4 free across groups
  fix_mat <- matrix(c(1, NA, NA, NA, 1, NA, NA, NA), nrow = 4, ncol = 2)
  tie_mat <- matrix(c(NA, "i2", "i3", NA, NA, "i2", "i3", NA), nrow = 4, ncol = 2)
  dat <- list(
    y = rnorm(8),
    item = rep(1:4, 2),
    group = rep(1:2, each = 4),
    person = rep(1:2, each = 4),
    J = 4L, G = 2L, N = 2L,
    fix_mat = fix_mat, tie_mat = tie_mat
  )
  m_mg <- jaba_model({
    lam ~ normal(1, 2, dim = c(J, G)) |> fix(fix_mat) |> tie(tie_mat)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ normal(lam[item, group] * theta[person], 1, observed = TRUE)
  })
  tr <- dsl_translate(m_mg, dat)
  expect_identical(tr$tie$lam$free_var, "lam_free")
  expect_identical(tr$tie$lam$n_free, 4L) # i2, i3, (4,1), (4,2)

  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list(lam_free = c(0.8, 1.2, 0.7, 1.5)))
  # Verify ONLY 4 stochastic prior rows exist for lam_free (zero prior double-counting!)
  prior_rows <- ir_var_rows(ir, "lam_free")
  expect_length(prior_rows, 4L)
  expect_true(all(ir$row_stoch[prior_rows]))

  # Verify deterministic reconstruction of lam matrix via ir_calculate()
  det_rows <- ir_var_rows(ir, "lam")
  vals <- ir_calculate(ir, det_rows)
  expected_lam <- matrix(c(1.0, 0.8, 1.2, 0.7, 1.0, 0.8, 1.2, 1.5), nrow = 4, ncol = 2)
  expect_equal(vals$lam, expected_lam, tolerance = 1e-12)

  # Tie label mixing fixed and free slots fails fast
  bad_tie <- matrix(c("mix", "mix", "i3", NA, NA, "i2", "i3", NA), nrow = 4, ncol = 2)
  expect_error(
    dsl_translate(m_mg, utils::modifyList(dat, list(tie_mat = bad_tie))),
    "mixes fixed and free"
  )
})

test_that("Knife 2: multi_normal(mu, sd = s, corr = R) connects lkj_corr() and constructs exact Sigma", {
  dat <- list(
    Y = matrix(c(0.2, -0.3, 0.5, 0.1, -0.4, 0.6), nrow = 3, ncol = 2),
    mu0 = c(0, 0),
    K = 2L
  )
  m_lkj <- jaba_model({
    s ~ half_normal(2, dim = K)
    R ~ lkj_corr(2, dim = K)
    Y ~ multi_normal(mu0, sd = s, corr = R, observed = TRUE)
  })
  tr <- dsl_translate(m_lkj, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  # CPC u = 0.75 => z = 2*0.75 - 1 = 0.5 => R[2,1] = R[1,2] = 0.5
  ir <- ir_compile(tr$code, ir_data, inits = list(s = c(2.0, 3.0), R_cpc = 0.75))
  ir <- ir_layer(ir, ir_data, fixed = c("s", "R_cpc"), log_par = "s", bayes = TRUE)
  expect_true(ir_validate(ir))

  det_rows <- which(!ir$row_stoch)
  vals <- ir_calculate(ir, det_rows)
  expected_R <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  expected_cov <- diag(c(2, 3)) %*% expected_R %*% diag(c(2, 3))
  expect_equal(vals$R, expected_R, tolerance = 1e-12)
  expect_equal(vals$Y_cov, expected_cov, tolerance = 1e-12)

  # Providing sd without corr fails fast
  m_bad_mn <- jaba_model({
    s ~ half_normal(2, dim = K)
    Y ~ multi_normal(mu0, sd = s, observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_mn, dat), "both `sd =` and `corr =`")
})

# ==============================================================================
# Knife 3: observed = TRUE, Closed Lexical Scope, Named Dims & coords
# ==============================================================================

test_that("Knife 3: strict mode enforces explicit observed = TRUE and fails fast on missing data", {
  dat <- list(y = c(0.1, 0.2, 0.3))

  m_missing_obs_flag <- jaba_model({
    mu ~ normal(0, 5)
    y ~ normal(mu, 1)
  })
  expect_error(dsl_translate(m_missing_obs_flag, dat), "observed = TRUE")
  expect_silent(dsl_translate(m_missing_obs_flag, dat, strict = FALSE))

  m_typo_data <- jaba_model({
    mu ~ normal(0, 5)
    y_typo ~ normal(mu, 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_typo_data, dat), "not in `data`")

  # Partially observed latent variable with NA + quadrature is allowed without observed = TRUE
  dat_part <- list(theta = c(0.0, NA_real_, NA_real_), y = c(1L, 0L, 1L), person = 1:3)
  m_part <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature()
    y ~ bernoulli(logit = theta[person], observed = TRUE)
  })
  expect_silent(dsl_translate(m_part, dat_part))
})

test_that("Knife 3: strict mode closes lexical scope (no .GlobalEnv leakage)", {
  leaked_N <- 4L
  m_leak <- jaba_model({
    b ~ normal(0, 2, dim = leaked_N)
    y ~ normal(b[item], 1, observed = TRUE)
  })
  dat <- list(y = c(0.1, -0.1, 0.2, -0.2), item = 1:4)
  expect_error(dsl_translate(m_leak, dat), "outer R environment is closed")
  # Legacy mode allows outer scope
  expect_silent(dsl_translate(m_leak, dat, strict = FALSE))
})

test_that("Knife 3: named dims & coords disambiguate square N == J broadcasting and reject axis mismatch", {
  coords <- list(person = paste0("P", 1:5), item = paste0("I", 1:5), school = paste0("S", 1:5))
  dat <- list(y = rnorm(25), person = rep(1:5, 5), item = rep(1:5, each = 5))

  # Square N == J == 5: unnamed dims fail with ambiguity, named coords disambiguate!
  m_named <- jaba_model({
    mu_p ~ normal(0, 1, dim = "person")
    mu_i ~ normal(0, 1, dim = "item")
    eta_mat ~ normal(mu_p + mu_i, 1, dim = c("person", "item"))
    y ~ normal(eta_mat[person, item], 1, observed = TRUE)
  })
  tr <- dsl_translate(m_named, dat, coords = coords)
  expect_identical(tr$dim_names$eta_mat, c("person", "item"))
  code_txt <- deparse1(tr$code)
  expect_true(grepl("mu_p\\[i\\] \\+ mu_i\\[j\\]", code_txt))

  # Mismatched axis name (`school` inside `c("person", "item")`) fails fast even though length == 5!
  m_mismatch <- jaba_model({
    mu_s ~ normal(0, 1, dim = "school")
    eta_mat ~ normal(mu_s, 1, dim = c("person", "item"))
    y ~ normal(eta_mat[person, item], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_mismatch, dat, coords = coords), "axis `school`")

  # Named numeric dim validated against coords length
  m_len_conflict <- jaba_model({
    b ~ normal(0, 1, dim = c(item = 6L))
    y ~ normal(b[item], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_len_conflict, dat, coords = coords), "conflicts with length\\(coords\\$item\\)")
})

# ==============================================================================
# Knife 4: 3D Arrays + Multi-enumerate() + First-Order Discrete markov()
# ==============================================================================

test_that("Knife 4: 3D multi-group GRM cut[item, , group] with ordered(axis = 2) + tie() compiles & validates", {
  J <- 3L; K <- 2L; G <- 2L; N <- 4L
  # Item 1 & 2 invariant across groups; Item 3 group-specific
  tie_3d <- array(NA_character_, dim = c(J, K, G))
  for (j in 1:2) for (k in 1:K) tie_3d[j, k, ] <- paste0("inv_", j, "_", k)
  dat <- list(
    y = c(1L, 2L, 3L, 2L, 1L, 3L),
    person = c(1L, 1L, 2L, 3L, 3L, 4L),
    item = c(1L, 2L, 3L, 1L, 2L, 3L),
    group = c(1L, 1L, 1L, 2L, 2L, 2L),
    tie_3d = tie_3d
  )
  coords <- list(person = 1:N, item = 1:J, step = 1:K, group = c("G1", "G2"))

  m_3d <- jaba_model({
    cut ~ normal(0, 5, dim = c("item", "step", "group")) |> ordered(axis = "step") |> tie(tie_3d)
    theta ~ normal(0, 1, dim = "person") |> quadrature()
    y ~ ordered_logistic(theta[person], cut[item, , group], observed = TRUE)
  })
  tr <- dsl_translate(m_3d, dat, coords = coords)
  # 2 invariant items * 2 steps + 1 non-invariant item * 2 steps * 2 groups = 8 free params (4 ordered blocks of length 2)
  expect_identical(tr$tie$cut$n_free, 8L)
  expect_length(tr$ordered$cut_free$blocks, 4L)

  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  inits <- list(cut_free = c(-1, 1, -0.5, 0.5, -1.2, 0.8, -0.8, 1.1))
  ir <- ir_compile(tr$code, ir_data, inits = inits)
  ir <- ir_layer(ir, ir_data, fixed = "cut_free", sr = "theta", ordered_par = tr$ordered, bayes = TRUE)
  expect_true(ir_validate(ir))
  expect_identical(ir$layer$transform$cut_free$kind, "ordered")

  vals <- ir_calculate(ir, ir_var_rows(ir, "cut"))
  expect_identical(dim(vals$cut), c(3L, 2L, 2L))
  # Invariant items match across groups; item 3 differs
  expect_equal(vals$cut[1, , 1], vals$cut[1, , 2])
  expect_equal(vals$cut[2, , 1], vals$cut[2, , 2])
  expect_false(isTRUE(all.equal(vals$cut[3, , 1], vals$cut[3, , 2])))
})

test_that("Knife 4: multi-variable enumerate() (Multilevel LCA) plans mz_list cleanly", {
  dat <- list(
    y = c(1L, 0L, 1L, 1L, 0L, 0L, 1L, 0L),
    person = c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L),
    school = c(1L, 1L, 2L, 2L),
    item = rep(1:2, 4),
    alpha2 = c(1, 1),
    S = 2L, N = 4L, J = 2L
  )
  m_mlca <- jaba_model({
    w_s ~ dirichlet(alpha2)
    w_p ~ dirichlet(alpha2, dim = 2)
    logit_p ~ normal(0, 2, dim = c(J, 2))
    z_school ~ categorical(p = w_s, dim = S) |> enumerate()
    z_person ~ categorical(p = w_p[z_school[school], ], dim = N) |> enumerate()
    y ~ bernoulli(logit = logit_p[item, z_person[person]], observed = TRUE)
  })
  tr <- dsl_translate(m_mlca, dat)
  expect_identical(tr$latent$sum, c("z_school", "z_person"))
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list(w_s = c(0.5, 0.5), w_p = matrix(0.5, 2, 2)))
  ir <- ir_layer(ir, ir_data, fixed = c("w_s", "w_p", "logit_p"),
    marginalize = c("z_school", "z_person"), bayes = TRUE)
  expect_true(ir_validate(ir))
  expect_identical(names(ir$layer$mz_list), c("z_school", "z_person"))
  expect_identical(ir$layer$mz_list$z_school$n_class, 2L)
  expect_identical(ir$layer$mz_list$z_person$n_class, 2L)
})

test_that("Knife 4: first-order discrete markov(init, trans, dim = c(N, T)) |> enumerate() (LTA / HMM)", {
  N <- 4L; T_len <- 3L; K <- 2L; J <- 2L
  dat <- list(
    y = rep(c(1L, 0L), N * T_len),
    person = rep(seq_len(N), each = T_len * J),
    time = rep(rep(seq_len(T_len), each = J), times = N),
    item = rep(seq_len(J), times = N * T_len),
    alpha = c(1, 1),
    N = N, T_len = T_len, K = K, J = J
  )
  m_lta <- jaba_model({
    pi0 ~ dirichlet(alpha)
    P ~ dirichlet(alpha, dim = K)
    eta ~ normal(0, 2, dim = c(J, K))
    z ~ markov(init = pi0, trans = P, dim = c(N, T_len)) |> enumerate()
    y ~ bernoulli(logit = eta[item, z[person, time]], observed = TRUE)
  })
  tr <- dsl_translate(m_lta, dat)
  expect_identical(tr$latent$sum, "z")
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list(pi0 = c(0.5, 0.5), P = matrix(c(0.8, 0.2, 0.2, 0.8), 2, 2)))
  ir <- ir_layer(ir, ir_data, fixed = c("pi0", "P", "eta"), marginalize = "z", bayes = TRUE)
  expect_true(ir_validate(ir))
  expect_true(isTRUE(ir$layer$mz$is_markov))
  expect_identical(ir$layer$mz$markov$chain_order, 1L)
  expect_identical(ir$layer$mz$markov$n_units, N)
  expect_identical(ir$layer$mz$markov$n_time, T_len)
  expect_identical(ir$layer$mz$n_class, K)

  # Higher-order (2nd-order) discrete chain is rejected fail-fast by marg_setup()
  code_ho <- quote({
    z[1] ~ dcat(prob = pi0[1:2])
    z[2] ~ dcat(prob = P[z[1], 1:2])
    z[3] ~ dcat(prob = P3[z[1], z[2], 1:2])
    y[1] ~ dbern(prob = ilogit(eta[z[3]]))
  })
  dat_ho <- list(pi0 = c(0.5, 0.5), P = matrix(0.5, 2, 2), P3 = array(0.5, c(2, 2, 2)), y = 1L)
  ir_ho <- ir_compile(code_ho, dat_ho, inits = list(eta = c(-1, 1)))
  expect_error(ir_layer(ir_ho, dat_ho, fixed = "eta", marginalize = "z", bayes = TRUE), "higher-order discrete chain")
})

# ==============================================================================
# Knife 5: Model-Inference Decoupling (|> latent() + dsl_set_inference / inference =)
# ==============================================================================

test_that("Knife 5: |> latent() decouples model specification from inference strategy via dsl_set_inference()", {
  dat <- list(y = c(1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L), item = c(1L, 2L, 1L, 2L), N = 2L, J = 2L)
  m_base <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })

  # Default |> latent() places theta in latent$auto
  tr_auto <- dsl_translate(m_base, dat)
  expect_identical(tr_auto$latent$auto, "theta")

  # Switch to quadrature via dsl_set_inference() without mutating m_base
  m_quad <- dsl_set_inference(m_base, theta = list("quadrature", points = 15L))
  expect_length(m_base$inference, 0L)
  tr_quad <- dsl_translate(m_quad, dat)
  expect_identical(tr_quad$latent$quadrature, "theta")
  expect_identical(tr_quad$sr_adaptive, 15L)

  # Switch to Laplace via call-site inference =
  tr_lap <- dsl_translate(m_base, dat, inference = list(theta = "laplace"))
  expect_identical(tr_lap$latent$laplace, "theta")

  # Switch to VI via dsl_set_inference()
  m_vi <- dsl_set_inference(m_base, theta = list("vi", method = "mf", q = 2L, S = 8L))
  tr_vi <- dsl_translate(m_vi, dat)
  expect_identical(tr_vi$vi, list(vi_method = "mf", q = 2L, S = 8L))

  # Unknown variable in inference fails fast
  expect_error(dsl_translate(m_base, dat, inference = list(not_a_var = "laplace")), "unknown or non-stochastic")

  # Switching to "fixed" clears latent layer cleanly
  tr_fix <- dsl_translate(dsl_set_inference(m_quad, theta = "fixed"), dat)
  expect_null(tr_fix$latent)
})

# ==============================================================================
# Edge-Case Hardening Tests across Knives 1-5
# ==============================================================================

test_that("Edge cases: tie()+cut() alias, group-varying multi_normal(sd, corr), 3D named broadcast, multi-LHS loglik, branching markov", {
  # 1. tie() + cut() maps cut$vars to canonical free parameter with alias
  dat_tc <- list(y = c(1L, 0L, 1L, 0L), item = c(1L, 2L, 3L, 4L), J = 4L)
  m_tc <- jaba_model({
    a ~ normal(0, 2, dim = J) |> tie(c(1, 1, 2, 2)) |> cut(se = "sandwich")
    y ~ bernoulli(logit = a[item], observed = TRUE)
  })
  tr_tc <- dsl_translate(m_tc, dat_tc)
  expect_identical(tr_tc$cut$vars, "a_free")
  expect_identical(tr_tc$cut$alias$a, "a_free")
  expect_identical(tr_tc$cut$args$se, "sandwich")

  # 2. Group-varying multi_normal(mu, sd = s[group, ], corr = R)
  dat_gv <- list(
    Y = matrix(c(0.2, -0.3, 0.5, 0.1, -0.4, 0.6), nrow = 3, ncol = 2),
    group = c(1L, 1L, 2L),
    mu0 = c(0, 0),
    G = 2L, K = 2L
  )
  m_gv <- jaba_model({
    s ~ half_normal(2, dim = c(G, K))
    R ~ lkj_corr(2, dim = K)
    Y ~ multi_normal(mu0, sd = s[group, ], corr = R, observed = TRUE)
  })
  tr_gv <- dsl_translate(m_gv, dat_gv)
  ir_gv_data <- utils::modifyList(dat_gv, c(tr_gv$constants, tr_gv$data))
  ir_gv <- ir_compile(tr_gv$code, ir_gv_data,
    inits = list(s = matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2), R_cpc = 0.75))
  vals_gv <- ir_calculate(ir_gv, which(!ir_gv$row_stoch))
  expect_identical(dim(vals_gv$Y_cov), c(3L, 2L, 2L))
  # Row 1 (group 1): s = (1, 3), rho = 0.5 => cov = [[1, 1.5], [1.5, 9]]
  expect_equal(vals_gv$Y_cov[1, , ], matrix(c(1, 1.5, 1.5, 9), 2, 2), tolerance = 1e-12)
  # Row 3 (group 2): s = (2, 4), rho = 0.5 => cov = [[4, 4], [4, 16]]
  expect_equal(vals_gv$Y_cov[3, , ], matrix(c(4, 4, 4, 16), 2, 2), tolerance = 1e-12)

  # 3. 3D named broadcasting: 2D (item, group) broadcast into 3D (item, step, group)
  coords_3d <- list(item = 1:3, step = 1:2, group = c("A", "B"))
  dat_3d <- list(y = c(1L, 2L, 3L), item = 1:3, group = c(1L, 2L, 1L))
  m_bc3 <- jaba_model({
    mu_ig ~ normal(0, 1, dim = c("item", "group"))
    cut ~ normal(mu_ig, 1, dim = c("item", "step", "group")) |> ordered(axis = "step")
    y ~ ordered_logistic(0, cut[item, , group], observed = TRUE)
  })
  tr_bc3 <- dsl_translate(m_bc3, dat_3d, coords = coords_3d)
  expect_true(grepl("mu_ig\\[i, k\\]", deparse1(tr_bc3$code)))

  # 4. Multi-outcome custom loglik: c(y, rt) ~ loglik(..., observed = TRUE)
  dat_ml <- list(y = c(0.1, 0.2, 0.3), rt = c(1.0, 1.2, 0.9))
  m_ml <- jaba_model({
    mu ~ normal(0, 1)
    c(y, rt) ~ loglik(-0.5 * (y - mu)^2 - 0.5 * (rt - 1)^2, observed = TRUE)
  })
  tr_ml <- dsl_translate(m_ml, dat_ml)
  expect_true(grepl("dloglik", deparse1(tr_ml$code)))
  expect_length(tr_ml$data[[1L]], 3L)

  # 5. Branching discrete chain rejected fail-fast by marg_setup()
  code_br <- quote({
    z[1] ~ dcat(prob = pi0[1:2])
    z[2] ~ dcat(prob = P[z[1], 1:2])
    z[3] ~ dcat(prob = P[z[1], 1:2])
    y[1] ~ dbern(prob = ilogit(eta[z[2]]))
    y[2] ~ dbern(prob = ilogit(eta[z[3]]))
  })
  dat_br <- list(pi0 = c(0.5, 0.5), P = matrix(0.5, 2, 2), y = c(1L, 0L))
  ir_br <- ir_compile(code_br, dat_br, inits = list(eta = c(-1, 1)))
  expect_error(ir_layer(ir_br, dat_br, fixed = "eta", marginalize = "z", bayes = TRUE), "branches")
})


# ==============================================================================
# Adversarial Audit Regression Tests (P0-1..P0-6, P1-1..P1-9, P2-1..P2-6)
# ==============================================================================

test_that("Audit P0-1: multi_normal(sd = expr, corr = R) recursively indexes expression sd accurately", {
  dat <- list(
    Y = matrix(c(0.2, -0.3, 0.5, 0.1), nrow = 2, ncol = 2),
    mu0 = c(0, 0),
    K = 2L
  )
  m_exp <- jaba_model({
    log_s ~ normal(0, 1, dim = K)
    R ~ lkj_corr(2, dim = K)
    Y ~ multi_normal(mu0, sd = exp(log_s), corr = R, observed = TRUE)
  })
  tr <- dsl_translate(m_exp, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list(log_s = c(0, log(2)), R_cpc = 0.75))
  vals <- ir_calculate(ir, which(!ir$row_stoch))
  # sd = (1, 2), rho = 0.5 => cov = [[1, 1], [1, 4]]
  expect_equal(vals$Y_cov, matrix(c(1, 1, 1, 4), 2, 2), tolerance = 1e-12)

  m_scale <- jaba_model({
    s ~ half_normal(2, dim = K)
    R ~ lkj_corr(2, dim = K)
    Y ~ multi_normal(mu0, sd = 2 * s, corr = R, observed = TRUE)
  })
  tr2 <- dsl_translate(m_scale, dat)
  ir2 <- ir_compile(tr2$code, utils::modifyList(dat, c(tr2$constants, tr2$data)),
    inits = list(s = c(1, 2), R_cpc = 0.75))
  vals2 <- ir_calculate(ir2, which(!ir2$row_stoch))
  expect_equal(vals2$Y_cov, matrix(c(4, 4, 4, 16), 2, 2), tolerance = 1e-12)
})

test_that("Audit P0-2, P0-3, P1-5: mixture() K=2 simplex/inline constant weights and component validation", {
  # P0-2a: K = 2 dirichlet weight with n == 2 routes to log_mix_k (NOT log_mix(w[i], ...))
  dat_n2 <- list(y = c(-1.0, 2.0), alpha2 = c(1, 1))
  m_dir2 <- jaba_model({
    w ~ dirichlet(alpha2)
    m1 ~ normal(0, 2)
    m2 ~ normal(2, 2)
    y ~ mixture(w, normal(m1, 1), normal(m2, 1), observed = TRUE)
  })
  tr_dir2 <- dsl_translate(m_dir2, dat_n2)
  expect_true(grepl("log_mix_k\\(w\\[1L:2L\\]", deparse1(tr_dir2$code)))

  # P0-2b: inline constant c(0.3, 0.7) routes to log_mix_k
  dat_n4 <- list(y = c(-1.0, 0.0, 1.0, 2.0))
  m_c2 <- jaba_model({
    m1 ~ normal(0, 2)
    m2 ~ normal(2, 2)
    y ~ mixture(c(0.3, 0.7), normal(m1, 1), normal(m2, 1), observed = TRUE)
  })
  tr_c2 <- dsl_translate(m_c2, dat_n4)
  expect_true(grepl("log_mix_k\\(", deparse1(tr_c2$code)))

  # P0-3: component truncation fails fast instead of silently dropping
  m_trunc <- jaba_model({
    w ~ beta(1, 1)
    m1 ~ normal(0, 2)
    m2 ~ normal(2, 2)
    y ~ mixture(w, normal(m1, 1, lower = 0), normal(m2, 1, lower = 0), observed = TRUE)
  })
  expect_error(dsl_translate(m_trunc, dat_n4), "does not support lower=/upper=")

  # P1-5: unsupported vector/non-ir component fails fast with clear error
  m_unsup <- jaba_model({
    w ~ beta(1, 1)
    cut ~ normal(0, 2, dim = 2) |> ordered()
    y ~ mixture(w, ordered_logistic(0, cut), ordered_logistic(1, cut), observed = TRUE)
  })
  expect_error(dsl_translate(m_unsup, dat_n4), "not supported")
})

test_that("Audit P0-4, P1-1, P1-2, P1-6, P2-4: ordered/fix/tie safety and clean tr$map", {
  dat <- list(y = c(1L, 2L, 3L, 2L), person = c(1L, 1L, 2L, 2L), item = c(1L, 2L, 1L, 2L), N = 2L, J = 2L, K = 2L)

  # P0-4: direct ordered() + fix() without tie() fails fast
  fmat <- matrix(c(-1, NA, NA, NA), nrow = 2, ncol = 2)
  m_of <- jaba_model({
    cut ~ normal(0, 5, dim = c(J, K)) |> ordered() |> fix(fmat)
    y ~ ordered_logistic(0, cut[item, ], observed = TRUE)
  })
  expect_error(dsl_translate(m_of, c(dat, list(fmat = fmat))), "cannot combine ordered\\(\\) with fix\\(\\) directly")

  # P2-4: fully-fixed anchor slice in ordered() + fix() + tie() works cleanly
  fmat_anc <- matrix(c(-1, NA, 1, NA), nrow = 2, ncol = 2)
  tmat_anc <- matrix(c(NA, "a", NA, "b"), nrow = 2, ncol = 2)
  m_anc <- jaba_model({
    cut ~ normal(0, 5, dim = c(J, K)) |> ordered() |> fix(fmat_anc) |> tie(tmat_anc)
    y ~ ordered_logistic(0, cut[item, ], observed = TRUE)
  })
  tr_anc <- dsl_translate(m_anc, c(dat, list(fmat_anc = fmat_anc, tmat_anc = tmat_anc)))
  expect_identical(tr_anc$tie$cut$n_free, 2L)
  expect_length(tr_anc$ordered$cut_free$blocks, 1L)
  # P1-1: tr$map and tr$fix do NOT contain deterministic variable "cut"
  expect_false("cut" %in% names(tr_anc$map))
  expect_false("cut" %in% names(tr_anc$fix))

  # P1-2: ordered() without explicit axis= still rejects length < 2
  m_len1 <- jaba_model({
    cut ~ normal(0, 5) |> ordered()
    y ~ normal(cut, 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_len1, list(y = c(0.1, 0.2))), "needs length >= 2")

  m_col1 <- jaba_model({
    cut ~ normal(0, 5, dim = c(3, 1)) |> ordered()
    y ~ normal(cut[1, 1], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_col1, list(y = c(0.1, 0.2))), "needs length >= 2")

  # P1-6: transposed matrix shape in fix() and tie() fails fast
  bad_shape <- matrix(c(1, NA, NA, NA, 1, NA, NA, NA), nrow = 2, ncol = 4)
  m_bad_fix <- jaba_model({
    lam ~ normal(0, 2, dim = c(4, 2)) |> fix(bad_shape)
    y ~ normal(lam[1, 1], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_fix, list(y = c(0.1, 0.2), bad_shape = bad_shape)), "dimensions 2 x 4, expected 4 x 2")
  m_bad_tie <- jaba_model({
    lam ~ normal(0, 2, dim = c(4, 2)) |> tie(bad_shape)
    y ~ normal(lam[1, 1], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_tie, list(y = c(0.1, 0.2), bad_shape = bad_shape)), "dimensions 2 x 4, expected 4 x 2")

  # P2-4: vector lower/upper bound on tied parameter fails fast naming original variable
  m_bad_lo <- jaba_model({
    a ~ normal(0, 2, dim = 4, lower = lo) |> tie(c(1, 1, 2, 2))
    y ~ normal(a[1], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_lo, list(y = c(0.1, 0.2), lo = c(0, 0, 0, 0))), "`lower` bound of tied parameter `a`")
})

test_that("Audit P0-5, P1-9, P2-3: duplicate axis names, lkj_corr dim_names, multi_normal n=1, coords validation", {
  coords <- list(item = paste0("I", 1:3), factor = c("F1", "F2"), person = "P1")
  dat <- list(y = c(0.1, 0.2, 0.3), Y = c(0.1, 0.2), mu0 = c(0, 0))

  # P0-5: duplicate axis names rejected
  m_dup_ax <- jaba_model({
    M ~ normal(0, 1, dim = c("item", "item"))
    y ~ normal(M[1, 1], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m_dup_ax, dat, coords = coords), "duplicate axis name")

  # P0-5: lkj_corr uses distinct row/col names
  m_lkj_nm <- jaba_model({
    R ~ lkj_corr(2, dim = "factor")
    Y ~ multi_normal(mu0, cov = R, observed = TRUE)
  })
  tr_lkj <- dsl_translate(m_lkj_nm, dat, coords = coords)
  expect_identical(tr_lkj$dim_names$R, c("factor_row", "factor_col"))

  # P1-9: multi_normal with n = 1 does NOT tag length-K vector with length-1 draw coord name
  m_mn1 <- jaba_model({
    R ~ lkj_corr(2, dim = 2)
    th ~ multi_normal(mu0, cov = R, dim = "person")
    y ~ normal(th[1], 1, observed = TRUE)
  })
  tr_mn1 <- dsl_translate(m_mn1, dat, coords = coords)
  expect_null(tr_mn1$dim_names$th)

  # P2-3: duplicate / NA labels in coords fail fast
  expect_error(dsl_translate(m_lkj_nm, dat, coords = list(factor = c("F1", "F1"))), "unique coordinate labels")
  expect_error(dsl_translate(m_lkj_nm, dat, coords = list(factor = c("F1", NA))), "NA values")
})

test_that("Audit P0-6, P1-3, P1-7, P2-1, P2-2: markov() time_label, self-loop, invalid pipe, 3D dirichlet trans", {
  # P1-7: non-discrete pipe on markov() fails fast
  dat_m <- list(y = c(1L, 0L, 1L, 0L), time = 1:4, pi0 = c(0.5, 0.5), P = matrix(0.5, 2, 2))
  m_bad_pipe <- jaba_model({
    eta ~ normal(0, 2, dim = 2)
    z ~ markov(init = pi0, trans = P, dim = 4) |> quadrature()
    y ~ bernoulli(logit = eta[z[time]], observed = TRUE)
  })
  expect_error(dsl_translate(m_bad_pipe, dat_m), "only supports `\\|> enumerate\\(\\)` or `\\|> latent\\(\\)`")

  # P0-6: 2-step emission depending on both z[i, t-1] and z[i, t] rejected by marg_setup()
  code_2step <- quote({
    z[1] ~ dcat(prob = pi0[1:2])
    z[2] ~ dcat(prob = P[z[1], 1:2])
    y[1] ~ dbern(prob = ilogit(eta[z[1], z[2]]))
  })
  dat_2step <- list(pi0 = c(0.5, 0.5), P = matrix(0.5, 2, 2), y = 1L)
  ir_2step <- ir_compile(code_2step, dat_2step, inits = list(eta = matrix(0, 2, 2)))
  expect_error(ir_layer(ir_2step, dat_2step, fixed = "eta", marginalize = "z", bayes = TRUE), "multiple time steps")

  # P0-6: valid single-step emission records markov$time_label cleanly
  code_1step <- quote({
    z[1] ~ dcat(prob = pi0[1:2])
    z[2] ~ dcat(prob = P[z[1], 1:2])
    y[1] ~ dbern(prob = ilogit(eta[z[1]]))
    y[2] ~ dbern(prob = ilogit(eta[z[2]]))
  })
  dat_1step <- list(pi0 = c(0.5, 0.5), P = matrix(0.5, 2, 2), y = c(1L, 0L))
  ir_1step <- ir_compile(code_1step, dat_1step, inits = list(eta = c(-1, 1)))
  ir_1step <- ir_layer(ir_1step, dat_1step, fixed = "eta", marginalize = "z", bayes = TRUE)
  y_rows <- ir_var_rows(ir_1step, "y")
  expect_identical(ir_1step$layer$mz$markov$time_label[y_rows], c(1L, 2L))

  # P1-3: self-loop in discrete chain rejected fail-fast
  code_self <- quote({
    z[1] ~ dcat(prob = pi0[1:2])
    z[2] ~ dcat(prob = P[z[2], 1:2])
    y[1] ~ dbern(prob = ilogit(eta[z[1]]))
    y[2] ~ dbern(prob = ilogit(eta[z[2]]))
  })
  ir_self <- ir_compile(code_self, dat_1step, inits = list(eta = c(-1, 1)))
  expect_error(ir_layer(ir_self, dat_1step, fixed = "eta", marginalize = "z", bayes = TRUE), "self-loop")

  # P2-2: learnable time-varying 3D dirichlet transition array P ~ dirichlet(alpha, dim = c(T - 1, K))
  N <- 3L; T_len <- 3L; K <- 2L
  dat_tv <- list(
    y = rep(c(1L, 0L), length.out = N * T_len),
    person = rep(1:N, each = T_len),
    time = rep(1:T_len, times = N),
    alpha = c(1, 1),
    N = N, T_len = T_len, K = K
  )
  m_tv <- jaba_model({
    pi0 ~ dirichlet(alpha)
    P ~ dirichlet(alpha, dim = c(T_len - 1, K))
    eta ~ normal(0, 2, dim = K)
    z ~ markov(init = pi0, trans = P, dim = c(N, T_len)) |> enumerate()
    y ~ bernoulli(logit = eta[z[person, time]], observed = TRUE)
  })
  tr_tv <- dsl_translate(m_tv, dat_tv)
  ir_tv_data <- utils::modifyList(dat_tv, c(tr_tv$constants, tr_tv$data))
  ir_tv <- ir_compile(tr_tv$code, ir_tv_data,
    inits = list(pi0 = c(0.5, 0.5), P = array(0.5, c(T_len - 1L, K, K)), eta = c(-1, 1)))
  ir_tv <- ir_layer(ir_tv, ir_tv_data, fixed = c("pi0", "P", "eta"), marginalize = "z", bayes = TRUE)
  expect_true(ir_validate(ir_tv))
  expect_identical(ir_tv$layer$transform$P$kind, "simplex")
  expect_true(isTRUE(ir_tv$layer$mz$is_markov))
})

test_that("Audit P1-4 & P2-5: inference spec method='vi'/fixed and multi-LHS loglik unused LHS check", {
  dat <- list(y = c(0.1, 0.2, 0.3), rt = c(1.0, 1.1, 1.2), person = 1:3)
  m <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> latent()
    y ~ normal(theta[person], 1, observed = TRUE)
  })
  # P1-4: list(method = "vi", method = "mf") keeps vi_method = "mf" and list(method = "fixed") works
  tr_vi <- dsl_translate(dsl_set_inference(m, theta = list(method = "vi", method = "mf", q = 2L)), dat)
  expect_identical(tr_vi$vi, list(vi_method = "mf", q = 2L))
  tr_fx <- dsl_translate(dsl_set_inference(m, theta = list(method = "fixed")), dat)
  expect_null(tr_fx$latent)

  # P2-5: unused LHS variable in multi-outcome loglik() fails fast
  m_unused_lhs <- jaba_model({
    mu ~ normal(0, 1)
    c(y, rt) ~ loglik(-0.5 * (y - mu)^2, observed = TRUE)
  })
  expect_error(dsl_translate(m_unused_lhs, dat), "LHS variable\\(s\\) rt are not used")
})

# --- Carbon Full-Stack Adversarial Audit Regressions (E35) ---

test_that("Carbon P0-1: dsl_vec_expr disambiguates category [1:K] vs observation [i] when N == K", {
  # Mode A: N == K == 3 with named cat coord and unnamed per-obs covariate x
  mA <- jaba_model({
    alpha ~ normal(0, 2, dim = "cat")
    beta  ~ normal(0, 2, dim = "cat")
    y ~ categorical(logit = alpha + beta * x, observed = TRUE)
  })
  trA <- dsl_translate(mA, list(x = c(-1, 0, 1), y = 1:3),
    coords = list(person = paste0("p", 1:3), cat = paste0("c", 1:3)))
  codeA <- paste(deparse(trA$code), collapse = " ")
  expect_match(codeA, "x\\[i\\]")
  expect_no_match(codeA, "x\\[1L:3L\\]")

  # Mode B: N == K == 2 with 2D slice + 1D category shift vector delta
  mB <- jaba_model({
    alpha ~ normal(0, 2, dim = c("item", "cat"))
    delta ~ normal(0, 1, dim = "cat")
    y ~ categorical(logit = alpha[item, ] + delta, observed = TRUE)
  })
  trB <- dsl_translate(mB, list(item = 1:2, y = c(1L, 2L)),
    coords = list(obs = 1:2, item = 1:2, cat = 1:2))
  codeB <- paste(trimws(deparse(trB$code, width.cutoff = 500L)), collapse = " ")
  expect_match(codeB, "delta\\[1L:2L\\]")
})

test_that("Carbon P0-5: factor and character index columns map to coords order instead of alphabetical factor codes", {
  coords <- list(person = c("Bob", "Alice", "Carol"))
  p_chr <- c(rep("Bob", 2), rep("Alice", 2), rep("Carol", 2))
  p_fac <- factor(p_chr) # alphabetical levels: Alice=1, Bob=2, Carol=3
  y <- c(3, 3, -3, -3, 0, 0)
  m <- jaba_model({
    alpha ~ normal(0, 5, dim = "person")
    y ~ normal(alpha[p], 0.5, observed = TRUE)
  })
  tr_fac <- dsl_translate(m, list(p = p_fac, y = y), coords = coords)
  expect_equal(tr_fac$data$p, c(1L, 1L, 2L, 2L, 3L, 3L))
  tr_chr <- dsl_translate(m, list(p = p_chr, y = y), coords = coords)
  expect_equal(tr_chr$data$p, c(1L, 1L, 2L, 2L, 3L, 3L))
  expect_error(
    dsl_translate(m, list(p = c("Bob", "Unknown"), y = c(1, 2)), coords = coords),
    "not in `coords\\$person`"
  )
})

test_that("Carbon P1-1: positive + ordered transform (log_par + ordered_par) enforces 0 < x_1 < x_2", {
  vt <- value_tr$ordered
  info_pos <- list(blocks = list(1:3), positive = TRUE)
  th <- c(-1.5, -0.5, 0.2)
  bw <- vt$backward(th, numeric(3), info_pos)
  expect_true(all(bw$x > 0) && all(diff(bw$x) > 0))
  expect_equal(bw$jac, sum(th))
  expect_equal(vt$forward(bw$x, info_pos, "s"), th)
})

test_that("Carbon P1-2: 3D markov() trans cube (T - 1 == K) respects dimnames and rejects ambiguous cubes", {
  P <- array(1 / 3, dim = c(3, 3, 3), dimnames = list(step = 1:3, from = 1:3, to = 1:3))
  P[1, , ] <- matrix(c(0.9, 0.05, 0.05, 0.05, 0.9, 0.05, 0.05, 0.05, 0.9), 3, 3, byrow = TRUE)
  m <- jaba_model({
    z ~ markov(init = c(1 / 3, 1 / 3, 1 / 3), trans = P, dim = c(2, 4)) |> enumerate()
    y ~ normal(z[pid, tid], 1, observed = TRUE)
  })
  tr <- dsl_translate(m, list(P = P, pid = rep(1:2, each = 4), tid = rep(1:4, 2), y = rnorm(8)))
  code_txt <- paste(trimws(deparse(tr$code, width.cutoff = 500L)), collapse = " ")
  expect_match(code_txt, "P\\[t - 1L, z\\[i, t - 1L\\], 1L:3L\\]")
})

test_that("Carbon P1-5 & P2-3: mixture() with NA observations compiles cleanly; strict ordered_logistic checks axis & compound cutpoints", {
  m_mix <- jaba_model({
    w  ~ dirichlet(c(1, 1))
    mu ~ normal(0, 3, dim = 2) |> ordered()
    y  ~ mixture(w, normal(mu[1], 1), normal(mu[2], 1), observed = TRUE)
  })
  dat_na <- list(y = c(-1.2, NA_real_, 1.5))
  tr_na <- dsl_translate(m_mix, dat_na)
  dat_comp <- utils::modifyList(dat_na, tr_na$data)
  ir_na <- ir_compile(tr_na$code, c(dat_comp, tr_na$constants))
  ir_na <- ir_layer(ir_na, dat_comp, fixed = c("w", "mu"), ordered_par = tr_na$ordered)
  expect_silent(ir_validate(ir_na))
  ll_rows <- ir_var_rows(ir_na, ".jaba_ll_1")
  expect_equal(ir_na$row_obs[ll_rows], c(TRUE, FALSE, TRUE))

  # P2-3: wrong ordered(axis = 1) sliced on axis 2
  m_ax <- jaba_model({
    cut ~ normal(0, 2, dim = c(3, 2)) |> ordered(axis = 1)
    y ~ ordered_logistic(0, cutpoints = cut[item, ], observed = TRUE)
  })
  expect_error(dsl_translate(m_ax, list(item = 1:3, y = 1:3), strict = TRUE), "slices axis 2, but `cut` is ordered along axis 1")

  # P2-3: unordered parameter wrapped in + 0
  m_cp <- jaba_model({
    cut_raw ~ normal(0, 2, dim = c(3, 2))
    y ~ ordered_logistic(0, cutpoints = cut_raw[item, ] + 0, observed = TRUE)
  })
  expect_error(dsl_translate(m_cp, list(item = 1:3, y = 1:3), strict = TRUE), "must be constrained with")
})

test_that("a data covariate of length N is never taken as the K class logits (no category axis)", {
  # 0.2.0 的 N == K 回退曾把 z 譯成 z[1:K]：每個人拿到整個 z 當 logit（2026-12-21 修正）
  dat <- list(y = rep(0:1, 15), person = rep(1:5, 6), n = 5, z = c(-1, -0.5, 0, 0.5, 1), k01 = c(0, 1))
  expect_error(dsl_translate(jaba_model({
    g0 ~ normal(0, 5)
    cls ~ categorical(logit = g0 + z, dim = n) |> enumerate()
    y ~ bernoulli(p = 0.5 + 0 * cls[person], observed = TRUE)
  }), dat), "needs a slice")
  # 寫成 k01 * (g0 + z)（k01 = c(0, 1) 給類別軸）才對：z 逐人，k01 是兩個類別
  code <- paste(deparse(dsl_translate(jaba_model({
    g0 ~ normal(0, 5)
    cls ~ categorical(logit = k01 * (g0 + z), dim = n) |> enumerate()
    y ~ bernoulli(p = 0.5 + 0 * cls[person], observed = TRUE)
  }), dat)$code, width.cutoff = 500L), collapse = " ")
  expect_match(code, "k01[1L:2L] * (g0 + z[i])", fixed = TRUE)
})
