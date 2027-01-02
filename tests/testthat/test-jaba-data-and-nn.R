test_that("jaba_data() converts wide binary, ordinal, continuous + missing + RT + covariates cleanly", {
  set.seed(2026)
  N <- 12L; J <- 4L
  Y_bin <- matrix(rbinom(N * J, 1L, 0.5), nrow = N, ncol = J)
  colnames(Y_bin) <- paste0("q", 1:J)
  rownames(Y_bin) <- sprintf("P%02d", 1:N)
  Y_bin[1, 2] <- NA
  Y_bin[N, ] <- NA # all-missing person should be dropped

  T_mat <- matrix(exp(rnorm(N * J, 1.0, 0.3)), nrow = N, ncol = J)
  T_mat[2, 3] <- NA
  T_mat[N, ] <- NA

  X_cov <- cbind(age = rnorm(N), ses = rnorm(N))
  d_wide <- suppressMessages(jaba_data(Y_bin, time = T_mat, cov = X_cov, response_type = "binary"))
  expect_s3_class(d_wide, "jaba_data")
  expect_identical(d_wide$N, N - 1L)
  expect_identical(d_wide$J, J)
  expect_identical(length(d_wide$y), (N - 1L) * J - 1L)
  expect_identical(length(d_wide$lt), (N - 1L) * J - 1L)
  expect_identical(d_wide$P, 2L)
  expect_true(all(c("age", "ses", "X") %in% names(d_wide)))
  expect_identical(attr(d_wide, "coords")$item, paste0("q", 1:J))
  expect_output(print(d_wide), "jaba_data:")

  # Wide ordinal (0..3) and continuous
  Y_ord <- matrix(sample(0:3, 20L, replace = TRUE), nrow = 5L, ncol = 4L)
  d_ord <- jaba_data(Y_ord, response_type = "ordinal", quiet = TRUE)
  expect_true(is.integer(d_ord$y))
  expect_identical(length(d_ord$y), 20L)

  Y_cont <- matrix(rnorm(20L), nrow = 5L, ncol = 4L)
  d_cont <- jaba_data(Y_cont, response_type = "continuous", quiet = TRUE)
  expect_true(is.double(d_cont$y))

  # Long-format equivalence
  df_long <- data.frame(
    pid = d_wide$person,
    iid = d_wide$item,
    ans = d_wide$y
  )
  d_long <- jaba_data("ans", person = "pid", item = "iid", data = df_long, response_type = "binary", quiet = TRUE)
  expect_identical(d_long$y, d_wide$y)
  expect_identical(as.vector(d_long$person), as.vector(d_wide$person))
  expect_identical(as.vector(d_long$item), as.vector(d_wide$item))
})

test_that("nn_monotone(), nn_mlp(), and softplus() compile cleanly in jaba_model() and export to GLLVAM spec", {
  N <- 20L; J <- 4L; H <- 3L
  Y <- matrix(rbinom(N * J, 1L, 0.5), nrow = N, ncol = J)
  d <- jaba_data(Y, quiet = TRUE)
  d$H <- H

  m_mono <- jaba_model({
    w1    ~ normal(0, 1, dim = c(J, H))
    b1    ~ normal(0, 1.5, dim = c(J, H))
    w2    ~ normal(0, 1, dim = c(J, H))
    b2    ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- nn_monotone(theta[person], w1[item, ], b1[item, ], w2[item, ], b2[item])
    y     ~ bernoulli(logit = eta) |> manifest()
  })
  g <- jaba_graph(m_mono, d)
  spec <- graph_gllvam_spec(g)
  expect_true(is.list(spec$spec))
  expect_identical(spec$spec$outcomes[[1L]]$eta_ast$fn, "nn_monotone")

  # Also test 4-arg nn_mlp + softplus
  m_mlp <- jaba_model({
    w1    ~ normal(0, 1, dim = c(J, H))
    b1    ~ normal(0, 1.5, dim = c(J, H))
    w2    ~ normal(0, 1, dim = c(J, H))
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- nn_mlp(theta[person], w1[item, ], b1[item, ], w2[item, ]) + softplus(0.2)
    y     ~ bernoulli(logit = eta) |> manifest()
  })
  g_mlp <- jaba_graph(m_mlp, d)
  expect_s3_class(g_mlp, "jaba_graph")

  # Bad arity rejected cleanly by DSL translator
  m_bad <- jaba_model({
    w1    ~ normal(0, 1, dim = c(J, H))
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- nn_monotone(theta[person], w1[item, ])
    y     ~ bernoulli(logit = eta) |> manifest()
  })
  expect_error(dsl_translate(m_bad, d), "4 or 5 arguments")
})
