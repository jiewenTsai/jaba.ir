test_that("manifest() marks data in DSL and graph", {
  m_man <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- theta[person] - b[item]
    y     ~ bernoulli(logit = eta) |> manifest()
  })

  d <- list(
    y = c(1L, 0L, 1L, 0L, 1L, 1L),
    person = c(1L, 1L, 2L, 2L, 3L, 3L),
    item = c(1L, 2L, 1L, 2L, 1L, 2L),
    N = 3L, J = 2L
  )

  g_man <- jaba_graph(m_man, d)

  expect_true(g_man$nodes$y$observed)
  expect_false(g_man$nodes$theta$observed)
  expect_identical(g_man$nodes$y$dist, "bernoulli")
  expect_identical(deparse1(g_man$nodes$y$rhs), "bernoulli(logit = eta)")
  expect_true(graph_gllvam_view(g_man)$certified)
})

test_that("`observed =` inside a call stops and shows the statement rewritten", {
  d <- list(y = c(1L, 0L), x = c(0.5, 1.5), N = 2L)
  stops <- function(model, text) expect_error(jaba_graph(model, d), text, fixed = TRUE)

  stops(jaba_model({
    p ~ beta(1, 1)
    y ~ bernoulli(p = p, observed = TRUE)
  }), "jaba_model: write `y ~ bernoulli(p = p) |> manifest()`; `observed = TRUE` is no longer part of the language")
  # The argument in another place, with the pipe as well, and with a pipe after it
  stops(jaba_model({
    p ~ beta(1, 1)
    y ~ bernoulli(observed = TRUE, p = p) |> manifest()
  }), "write `y ~ bernoulli(p = p) |> manifest()`; `observed = TRUE`")
  stops(jaba_model({
    mu ~ normal(0, 2)
    x ~ normal(mu, 1, observed = TRUE) |> censor(upper = 2)
  }), "write `x ~ normal(mu, 1) |> manifest() |> censor(upper = 2)`; `observed = TRUE`")
  stops(jaba_model({
    w ~ beta(1, 1)
    x ~ mixture(w, normal(0, 1), normal(2, 1), observed = TRUE)
  }), "write `x ~ mixture(w, normal(0, 1), normal(2, 1)) |> manifest()`; `observed = TRUE`")
  stops(jaba_model({
    a ~ normal(0, 1)
    c(y, x) ~ loglik(-0.5 * (y - a)^2 - 0.5 * (x - a)^2, observed = TRUE)
  }), "write `c(y, x) ~ loglik(-0.5 * (y - a)^2 - 0.5 * (x - a)^2) |> manifest()`; `observed = TRUE`")
  stops(jaba_model({
    w ~ beta(1, 1)
    x ~ mixture(w, normal(0, 1, observed = TRUE), normal(2, 1)) |> manifest()
  }), "`observed =` is no longer part of the language, and a mixture() component takes no mark")

  # observed = FALSE said "not data": now that is a statement without a mark
  stops(jaba_model({
    p ~ beta(1, 1, observed = FALSE)
    y ~ bernoulli(p = p) |> manifest()
  }), paste0("jaba_model: write `p ~ beta(1, 1)`; `observed = FALSE` is no longer part of the language. A statement without ",
    "`|> manifest()` is not data; add `|> latent()` when it is a latent variable to integrate out"))
  stops(jaba_model({
    theta ~ normal(0, 1, dim = N, observed = FALSE) |> quadrature()
    y ~ bernoulli(logit = theta) |> manifest()
  }), "write `theta ~ normal(0, 1, dim = N) |> quadrature()`; `observed = FALSE` is no longer part of the language. A statement without `|> manifest()` is not data")
  stops(jaba_model({
    p ~ beta(1, 1)
    y ~ bernoulli(p = p, observed = flag)
  }), "`observed = flag` is no longer part of the language. Write `y ~ bernoulli(p = p)`, and add `|> manifest()` when it is data")
  # Without strict mode too: the argument is gone, and a variable found in the data is still data without a mark
  expect_error(dsl_translate(jaba_model({
    p ~ beta(1, 1)
    y ~ bernoulli(p = p, observed = TRUE)
  }), d, strict = FALSE), "write `y ~ bernoulli(p = p) |> manifest()`", fixed = TRUE)
  expect_silent(dsl_translate(jaba_model({
    p ~ beta(1, 1)
    y ~ bernoulli(p = p)
  }), d, strict = FALSE))
})

test_that("manifest() composes with censor(), mixture(), and loglik()", {
  d_cens <- list(y = c(0.2, 1.5, 2.0, 2.0), U = rep(2.0, 4))
  m_c1 <- jaba_model({
    mu    ~ normal(0, 2)
    sigma ~ half_normal(1)
    y     ~ normal(mu, sigma) |> manifest() |> censor(upper = U)
  })
  m_c2 <- jaba_model({
    mu    ~ normal(0, 2)
    sigma ~ half_normal(1)
    y     ~ normal(mu, sigma) |> censor(upper = U) |> manifest()
  })
  g1 <- jaba_graph(m_c1, d_cens)
  g2 <- jaba_graph(m_c2, d_cens)
  expect_true(g1$nodes$y$observed)
  expect_true(g2$nodes$y$observed)
  expect_false(is.null(g1$nodes$y$censor))
  expect_false(is.null(g2$nodes$y$censor))

  d_mix <- list(y = c(0.1, -0.2, 2.1, 1.9))
  m_mix <- jaba_model({
    w   ~ beta(1, 1)
    mu1 ~ normal(0, 2)
    mu2 ~ normal(2, 2)
    y   ~ mixture(w, normal(mu1, 1), normal(mu2, 1)) |> manifest()
  })
  g_mix <- jaba_graph(m_mix, d_mix)
  expect_true(g_mix$nodes$y$observed)

  d_ll <- list(y = c(1, 0, 1), rt = c(0.5, 0.8, 0.4))
  m_ll <- jaba_model({
    a ~ normal(0, 1)
    c(y, rt) ~ loglik(-0.5 * (y - a)^2 - 0.5 * (rt - a)^2) |> manifest()
  })
  g_ll <- jaba_graph(m_ll, d_ll)
  expect_true(g_ll$nodes[["y, rt"]]$observed)
})

test_that("manifest() rejects invalid arguments and conflicting modifiers", {
  d <- list(y = c(1L, 0L), N = 2L)

  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p) |> manifest(TRUE)
    }), d),
    "no arguments"
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p) |> manifest() |> manifest()
    }), d),
    "`y` repeats `|> manifest()`", fixed = TRUE
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p) |> manifest() |> latent()
    }), d),
    "cannot combine manifest"
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      eta <- p |> manifest()
      y ~ bernoulli(p = eta) |> manifest()
    }), d),
    "written with `~`"
  )
})

test_that("latent() auto-resolves to quadrature (continuous) or enumerate (discrete) in graph_marked_model()", {
  d_cont <- list(
    y = c(1L, 0L, 1L, 0L),
    person = c(1L, 1L, 2L, 2L),
    item = c(1L, 2L, 1L, 2L),
    N = 2L, J = 2L
  )
  m_cont <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y     ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g_cont <- jaba_graph(m_cont, d_cont)
  expect_identical(graph_with(g_cont, "integrate_out"), "theta")
  tr_cont <- dsl_translate(graph_marked_model(g_cont), d_cont)
  expect_identical(tr_cont$latent$quadrature, "theta")
  expect_null(tr_cont$latent$auto)

  d_disc <- list(
    y = c(1L, 0L, 1L, 1L),
    person = c(1L, 1L, 2L, 2L),
    item = c(1L, 2L, 1L, 2L),
    N = 2L, J = 2L, K = 2L
  )
  m_disc <- jaba_model({
    pi ~ dirichlet(c(1, 1))
    z  ~ categorical(p = pi, dim = N) |> latent()
    p  ~ beta(1, 1, dim = c(K, J))
    y  ~ bernoulli(p = p[z[person], item]) |> manifest()
  })
  g_disc <- jaba_graph(m_disc, d_disc)
  expect_identical(graph_with(g_disc, "integrate_out"), "z")
  tr_disc <- dsl_translate(graph_marked_model(g_disc), d_disc)
  expect_identical(tr_disc$latent$sum, "z")
  expect_null(tr_disc$latent$auto)
})
