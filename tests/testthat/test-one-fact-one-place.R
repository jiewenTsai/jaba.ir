# Defects found in the reading of 2027-01-01
test_that("a variable may have the name of a function that the formula uses", {
  m <- jaba_model({
    lphi ~ normal(0, 1)
    phi <- exp(lphi)
    th ~ normal(0, 1, dim = N) |> latent()
    y ~ normal(th[person] + pnorm(phi * x), 1) |> manifest()
  })
  s <- graph_gllvam_spec(jaba_graph(m, list(y = rnorm(6), x = rnorm(6), person = rep(1:3, 2), N = 3)))$spec
  expect_false(any(grepl("exp(", names(unlist(s$outcomes)), fixed = TRUE)))
  expect_false(grepl("\"fn\":\"exp(lphi)\"", as.character(jsonlite::toJSON(s, auto_unbox = TRUE)), fixed = TRUE))
})

test_that("loglik() stops on rows with some outcomes missing, as mixture() does", {
  m <- jaba_model({
    b ~ normal(0, 1)
    c(u, r) ~ loglik(dnorm(u, b, 1, log = TRUE) + dnorm(r, b, 1, log = TRUE)) |> manifest()
  })
  expect_error(dsl_translate(m, list(u = c(1, NA), r = c(1, 2))), "partly missing")
  expect_no_error(dsl_translate(m, list(u = c(1, NA), r = c(1, NA))))
})

test_that("lower and upper are the arguments of uniform()", {
  one <- dsl_translate(jaba_model({ b ~ uniform(lower = 0, upper = 3) ; y ~ normal(b, 1) |> manifest() }), list(y = 1))
  two <- dsl_translate(jaba_model({ b ~ uniform(0, 3) ; y ~ normal(b, 1) |> manifest() }), list(y = 1))
  expect_equal(one$code, two$code)
})

test_that("negative_binomial(mu = exp(eta)) is negative_binomial(log = eta) in the export", {
  spec <- function(line) {
    m <- eval(bquote(jaba_model({
      b ~ normal(0, 1)
      phi ~ gamma(2, 1)
      th ~ normal(0, 1, dim = N) |> latent()
      .(line)
    })))
    graph_gllvam_spec(jaba_graph(m, list(y = c(0, 2, 1, 3), person = c(1, 2, 1, 2), N = 2)))$spec$outcomes
  }
  expect_equal(spec(quote(y ~ negative_binomial(mu = exp(b + th[person]), phi = phi) |> manifest())),
    spec(quote(y ~ negative_binomial(log = b + th[person], phi = phi) |> manifest())))
})

test_that("the number of latent classes is read from the expression, and never guessed", {
  d <- list(y = rbinom(40, 1, 0.5), person = rep(1:10, 4), item = rep(1:4, each = 10), N = 10, J = 4, C = 3,
    al = c(1, 1, 1), g = rep(1:2, 5))
  classes <- function(prior, z) {
    m <- eval(bquote(jaba_model({
      .(prior)
      .(z)
      b ~ normal(0, 2, dim = c(J, C))
      y ~ bernoulli(logit = b[item, z[person]]) |> manifest()
    })))
    graph_gllvam_view(jaba_graph(m, d))
  }
  n <- function(...) classes(...)$counts$C_classes
  expect_identical(n(quote(p ~ dirichlet(al)), quote(z ~ categorical(p, dim = N) |> latent())), 3L)
  expect_identical(n(quote(p ~ dirichlet(al, dim = 2)), quote(z ~ categorical(p[g, ], dim = N) |> latent())), 3L)
  expect_identical(n(quote(q ~ normal(0, 1, dim = 2)), quote(z ~ categorical(logit = c(0, q), dim = N) |> latent())), 3L)
  expect_identical(n(quote(w <- 0), quote(z ~ categorical(rep(1 / C, C), dim = N) |> latent())), 3L)
  expect_error(classes(quote(w ~ normal(0, 1, dim = 3)), quote(z ~ categorical(logit = cumsum(w), dim = N) |> latent())), "`cumsum()` in `z` works on a whole vector",
    fixed = TRUE)
})
