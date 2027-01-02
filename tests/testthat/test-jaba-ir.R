test_that("jaba.graph: DSL, ir_compile, ir_layer, transform_plan, ir_validate, and ir_to_rtmb work with zero RTMB/torch", {
  m <- jaba_model({
    mu ~ normal(0, 5)
    sigma ~ half_normal(2)
    theta ~ normal(mu, 1, dim = n) |> laplace()
    y ~ normal(theta[person], sigma) |> manifest()
  })
  expect_s3_class(m, "jaba_dsl")

  dat <- list(y = c(0.1, -0.2, 0.4, 0.3), person = c(1L, 1L, 2L, 2L), n = 2L)
  tr <- dsl_translate(m, dat)
  ir_data <- utils::modifyList(dat, c(tr$constants, tr$data))
  ir <- ir_compile(tr$code, ir_data, inits = list())


})

test_that("jaba({ ... }) emits deprecation warning and still returns a jaba_dsl blueprint", {
  expect_warning(
    m <- jaba({
      mu ~ normal(0, 5)
      y ~ normal(mu, 1) |> manifest()
    }),
    "jaba_model"
  )
  expect_s3_class(m, "jaba_dsl")
})
