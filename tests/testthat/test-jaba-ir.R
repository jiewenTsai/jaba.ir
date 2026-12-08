test_that("jaba.ir: DSL, ir_compile, ir_layer, transform_plan, ir_validate, and ir_to_rtmb work with zero RTMB/torch", {
  m <- jaba_model({
    mu ~ normal(0, 5)
    sigma ~ half_normal(2)
    theta ~ laplace(normal(mu, 1, dim = n))
    y ~ normal(theta[person], sigma)
  })
  expect_s3_class(m, "jaba_dsl")

  dat <- list(y = c(0.1, -0.2, 0.4, 0.3), person = c(1L, 1L, 2L, 2L), n = 2L)
  tr <- dsl_translate(m, dat)
  ir <- ir_compile(tr$code, c(tr$constants, tr$data), inits = list())
  ir <- ir_layer(ir, tr$data, fixed = c("mu", "sigma"), random = "theta",
    sr = character(), marginalize = character(), log_par = "sigma", pd_par = character(), bayes = TRUE)

  expect_true(ir_validate(ir))
  expect_identical(ir$layer$transform$sigma$kind, "log")
  expect_identical(ir$layer$transform$mu$kind, "identity")

  rt <- ir_to_rtmb(list(ir = ir, obj = list(fn = identity), layers = list(random = "theta"), idx = list(theta = 1:2)))
  expect_identical(rt$backend, "rtmb")
})
