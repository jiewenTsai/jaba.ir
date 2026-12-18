test_that("jaba.ir: DSL, ir_compile, ir_layer, transform_plan, ir_validate, and ir_to_rtmb work with zero RTMB/torch", {
  m <- jaba_model({
    mu ~ normal(0, 5)
    sigma ~ half_normal(2)
    theta ~ normal(mu, 1, dim = n) |> laplace()
    y ~ normal(theta[person], sigma, observed = TRUE)
  })
  expect_s3_class(m, "jaba_dsl")

  dat <- list(y = c(0.1, -0.2, 0.4, 0.3), person = c(1L, 1L, 2L, 2L), n = 2L)
  tr <- dsl_translate(m, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list())
  ir <- ir_layer(ir, ir_data, fixed = c("mu", "sigma"), random = "theta",
    sr = character(), marginalize = character(), log_par = "sigma", pd_par = character(), bayes = TRUE)

  expect_true(ir_validate(ir))
  expect_identical(ir$layer$transform$sigma$kind, "log")
  expect_identical(ir$layer$transform$mu$kind, "identity")

  rt <- ir_to_rtmb(list(ir = ir, obj = list(fn = identity), layers = list(random = "theta"), idx = list(theta = 1:2)))
  expect_identical(rt$backend, "rtmb")
})

test_that("jaba_model supports pc_sd() and pc_prec() syntax sugar", {
  m_pc <- jaba_model({
    s1 ~ pc_sd(1, 0.01)
    s2 ~ pc_sd(1)
    tau ~ pc_prec(1, 0.05)
    y1 ~ normal(0, s1, observed = TRUE)
    y2 ~ normal(0, s2, observed = TRUE)
    y3 ~ normal(0, 1 / sqrt(tau), observed = TRUE)
  })
  dat <- list(y1 = c(-0.3, 0.2, 0.5), y2 = c(-0.1, 0.4, 0.2), y3 = c(0.1, -0.2, 0.3))
  tr <- dsl_translate(m_pc, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list())
  ir <- ir_layer(ir, ir_data, fixed = c("s1", "s2", "tau"), random = character(),
    sr = character(), marginalize = character(), log_par = c("s1", "s2", "tau"),
    pd_par = character(), bayes = TRUE)
  expect_true(ir_validate(ir))
  expect_identical(ir$decls[[1]]$dist, "dpc_sd")
  expect_identical(ir$decls[[2]]$dist, "dpc_sd")
  expect_identical(ir$decls[[3]]$dist, "dpc_prec")
})

test_that("dbeta() automatically receives logit transform with exact round-trip and Jacobian", {
  m_b <- jaba_model({
    q ~ beta(2, 3, dim = 2)
    y ~ bernoulli(p = q[1], observed = TRUE)
  })
  dat <- list(y = c(1L, 0L, 1L))
  tr <- dsl_translate(m_b, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list(q = c(0.2, 0.7)))
  ir <- ir_layer(ir, ir_data, fixed = "q", random = character(), sr = character(),
    marginalize = character(), log_par = character(), pd_par = character(), bayes = TRUE)

  expect_identical(ir$layer$transform$q$kind, "logit")
  th <- value_tr$logit$forward(ir$values$q, ir$layer$transform$q$info, "q")
  expect_equal(th, stats::qlogis(c(0.2, 0.7)), tolerance = 1e-12)
  back <- value_tr$logit$backward(th, numeric(2), ir$layer$transform$q$info)
  expect_equal(back$x, c(0.2, 0.7), tolerance = 1e-12)
  expect_equal(back$jac, sum(log(c(0.2, 0.7) * (1 - c(0.2, 0.7)))), tolerance = 1e-12)
})

test_that("jaba({ ... }) emits deprecation warning and still returns a jaba_dsl blueprint", {
  expect_warning(
    m <- jaba({
      mu ~ normal(0, 5)
      y ~ normal(mu, 1, observed = TRUE)
    }),
    "jaba_model"
  )
  expect_s3_class(m, "jaba_dsl")
})
