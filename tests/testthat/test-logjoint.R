# ir_logjoint(): the row-by-row reference density. The reference values use the d*/p* functions of R or formulas written
# by hand
build <- function(m, d, ...) {
  tr <- dsl_translate(m, d, ...)
  ir_compile(tr$code, c(utils::modifyList(d, tr$data), tr$constants))
}

test_that("every scalar distribution of the language has the density of its definition", {
  # list(the distribution, one x, its log density)
  sq <- function(z) z^2
  cases <- list(
    list(quote(normal(0.3, 2)), 1.1, dnorm(1.1, 0.3, 2, log = TRUE)),
    list(quote(lognormal(0.3, 2)), 1.1, dnorm(log(1.1), 0.3, 2, log = TRUE) - log(1.1)),
    list(quote(half_normal(2)), 1.1, log(2) + dnorm(1.1, 0, 2, log = TRUE)),
    list(quote(student_t(4, 0.3, 2)), 1.1, lgamma(2.5) - lgamma(2) - 0.5 * log(4 * pi) - log(2) - 2.5 * log(1 + sq(0.4) / 4)),
    list(quote(exponential(3)), 1.1, log(3) - 3.3),
    list(quote(pc_sd(1, 0.05)), 1.1, log(-log(0.05)) + log(0.05) * 1.1),
    list(quote(pc_prec(1, 0.05)), 1.1, log(-log(0.05)) + log(0.05) * 1.1^-0.5 + log(0.5 * 1.1^-1.5)),
    list(quote(flat()), 1.1, 0),
    list(quote(half_flat()), 1.1, 0),
    list(quote(gamma(2, 3)), 1.1, 2 * log(3) - lgamma(2) + log(1.1) - 3.3),
    list(quote(inv_gamma(2, 3)), 1.1, 2 * log(3) - lgamma(2) - 3 * log(1.1) - 3 / 1.1),
    list(quote(beta(2, 3)), 0.4, log(0.4) + 2 * log(0.6) - lbeta(2, 3)),
    list(quote(uniform(-1, 3)), 0.4, -log(4)),
    list(quote(bernoulli(0.3)), 1, log(0.3)),
    list(quote(bernoulli(logit = 0.3)), 0, -log(1 + exp(0.3))),
    list(quote(bernoulli(probit = 0.3)), 1, log(pnorm(0.3))),
    list(quote(binomial(5, 0.3)), 2, log(10 * 0.3^2 * 0.7^3)),
    list(quote(shash(0.3, 2, 0.2, 0.7)), 1.1, {
      F <- \(x) pnorm(sinh(0.7 * asinh((x - 0.3) / 2) - 0.2))
      log((F(1.1 + 1e-5) - F(1.1 - 1e-5)) / 2e-5)
    }),
    list(quote(double_exponential(0.3, 2)), 1.1, -0.4 - log(4)),
    list(quote(asymmetric_laplace(0.3, 2, 0.9)), 1.1, log(0.9 * 0.1 / 2) - 0.9 * 0.4),
    list(quote(asymmetric_laplace(0.3, 2, 0.9)), -1.1, log(0.9 * 0.1 / 2) - 0.1 * 0.7),
    list(quote(poisson(3)), 2, 2 * log(3) - 3 - log(2)),
    list(quote(poisson(log = 0.3)), 2, 0.6 - exp(0.3) - log(2)),
    list(quote(negative_binomial(3, 2)), 2, log(3) + 2 * log(2 / 5) + 2 * log(3 / 5)),
    list(quote(zero_inflated_poisson(3, 0.2)), 0, log(0.2 + 0.8 * exp(-3))),
    list(quote(zero_inflated_poisson(3, 0.2)), 2, log(0.8 * 4.5 * exp(-3))),
    list(quote(weibull(2, 3)), 1.1, log(2 / 3) + log(1.1 / 3) - (1.1 / 3)^2),
    list(quote(logistic(0.3, 2)), 1.1, -0.4 - log(2) - 2 * log(1 + exp(-0.4))),
    list(quote(beta_proportion(0.3, 5)), 0.4, 0.5 * log(0.4) + 2.5 * log(0.6) - lbeta(1.5, 3.5)),
    list(quote(normal(0.3, 2, lower = 0, upper = 1.5)), 1.1, dnorm(1.1, 0.3, 2, log = TRUE) - log(pnorm(0.6) - pnorm(-0.15))),
    list(quote(gamma(2, 3, upper = 1.5)), 1.1, 2 * log(3) + log(1.1) - 3.3 - log(1 - exp(-4.5) * 5.5)),
    list(quote(normal(0, 1, lower = 9)), 9.5, dnorm(9.5, log = TRUE) - pnorm(9, lower.tail = FALSE, log.p = TRUE)),
    list(quote(normal(0, 1, lower = 1)), 0.5, -Inf)
  )
  for (cs in cases) {
    m <- eval(substitute(jaba_model({
      y ~ D |> manifest()
    }), list(D = cs[[1]])))
    expect_equal(ir_logjoint(build(m, list(y = cs[[2]])), list()), cs[[3]], tolerance = 1e-7, info = deparse1(cs[[1]]))
  }
  # Every distribution of the language is in the table
  seen <- unique(vapply(cases, \(cs) as.character(cs[[1]][[1]]), ""))
  expect_setequal(setdiff(names(dsl_dists), seen), c("ordered_logistic", "ordered_probit", "partial_credit", "categorical",
    "lkj_corr", "dirichlet", "multi_normal", "wishart", "inv_wishart", "loglik", "ar1", "random_walk", "markov"))
})

test_that("category, vector and matrix distributions match hand-written densities", {
  cut <- c(-1, 0.2, 1.5)
  expect_equal(ir_logjoint(build(jaba_model({
    y ~ ordered_logistic(e, cp, 2) |> manifest()
    w ~ ordered_probit(e, cp) |> manifest()
    z ~ partial_credit(e, cp, disc = 1.3) |> manifest()
    q ~ categorical(p = pr) |> manifest()
  }), list(y = c(1L, 4L), w = c(2L, 3L), z = c(1L, 3L), q = 2L, e = 0.4, cp = cut, pr = c(1, 3, 4))), list()),
  {
    Fl <- c(0, plogis((cut - 0.4) / 2), 1)
    Fp <- c(0, pnorm(cut - 0.4), 1)
    s <- cumsum(c(0, 1.3 * (0.4 - cut)))
    sum(log(diff(Fl)[c(1, 4)])) + sum(log(diff(Fp)[c(2, 3)])) + sum(s[c(1, 3)]) - 2 * log(sum(exp(s))) + log(3 / 8)
  })
  S <- matrix(c(2, 0.5, 0.5, 1), 2)
  V <- matrix(c(1.5, 0.3, 0.3, 0.8), 2)
  x <- c(0.4, -0.7)
  P <- c(0.2, 0.5, 0.3)
  got <- ir_logjoint(build(jaba_model({
    P ~ dirichlet(al)
    V ~ inv_wishart(5, S)
    W ~ wishart(5, S)
    x ~ multi_normal(m0, cov = V) |> manifest()
    u ~ multi_normal(m0, prec = W) |> manifest()
    k ~ categorical(p = P) |> manifest()
  }), list(x = x, u = x, k = 2L, al = c(1, 2, 3), S = S, m0 = c(0, 0.1))), list(P = P, V = V, W = V), by = "row")
  r <- x - c(0, 0.1)
  mvn <- function(S) -log(2 * pi) - 0.5 * log(det(S)) - 0.5 * drop(t(r) %*% solve(S) %*% r)
  lg2 <- 0.5 * log(pi) + lgamma(2.5) + lgamma(2)
  want <- c(P = lgamma(6) - lgamma(2) - lgamma(3) + log(0.5) + 2 * log(0.3),
    V = 2.5 * log(det(S)) - 4 * log(det(V)) - 0.5 * sum(diag(S %*% solve(V))) - 5 * log(2) - lg2,
    W = log(det(V)) - 0.5 * sum(diag(solve(S) %*% V)) - 5 * log(2) - 2.5 * log(det(S)) - lg2,
    x = mvn(V), u = mvn(solve(V)), k = log(0.5))
  expect_equal(got$logdens[match(names(want), sub("\\[.*", "", got$node))], unname(want))
})

test_that("series, chains, mixtures, loglik and censoring follow the model", {
  ts <- build(jaba_model({
    a ~ ar1(0.6, 0.5, dim = 4)
    r ~ random_walk(0.7, 2, dim = 4)
    y ~ normal(a + r, 1) |> manifest()
  }), list(y = c(0.1, 0.4, -0.2, 0.3)))
  a <- c(0.2, -0.1, 0.4, 0.3)
  r <- c(1, 1.2, 0.4, 0.9)
  expect_equal(ir_logjoint(ts, list(a = a, r = r)),
    dnorm(a[1], 0, 0.5 / 0.8, log = TRUE) + sum(dnorm(a[-1], 0.6 * a[-4], 0.5, log = TRUE)) +
      dnorm(r[1], 0, 2, log = TRUE) + sum(dnorm(r[-1], r[-4], 0.7, log = TRUE)) +
      sum(dnorm(c(0.1, 0.4, -0.2, 0.3), a + r, 1, log = TRUE)))
  P <- matrix(c(0.9, 0.3, 0.1, 0.7), 2)
  mk <- build(jaba_model({
    z ~ markov(init = p0, trans = P, dim = 3) |> enumerate()
    mu ~ normal(0, 1, dim = 2)
    y ~ normal(mu[z], 1) |> manifest()
  }), list(y = c(0.1, 0.4, -0.2), p0 = c(0.4, 0.6), P = P))
  mu <- c(-1, 1)
  expect_equal(ir_logjoint(mk, list(z = c(2, 2, 1), mu = mu)),
    log(0.6 * 0.7 * 0.3) + sum(dnorm(mu, log = TRUE)) + sum(dnorm(c(0.1, 0.4, -0.2), mu[c(2, 2, 1)], 1, log = TRUE)))
  y <- c(0.1, 2.4, -0.2, 5)
  mix <- build(jaba_model({
    w ~ dirichlet(rep(1, 3))
    m ~ normal(0, 1)
    y ~ mixture(w, normal(m, 1), normal(3, 1), student_t(4, 0, 2)) |> manifest()
    v ~ loglik(-0.5 * (v - m)^2) |> manifest()
    q ~ mixture(0.3, poisson(2), poisson(log = m)) |> manifest()
  }), list(y = y, v = c(1, 2), q = c(0L, 3L)))
  w <- c(0.2, 0.5, 0.3)
  expect_equal(ir_logjoint(mix, list(w = w, m = 0.4)), log(2) + dnorm(0.4, log = TRUE) +
    sum(log(w[1] * dnorm(y, 0.4) + w[2] * dnorm(y, 3) + w[3] * dt(y / 2, 4) / 2)) - 0.5 * sum((c(1, 2) - 0.4)^2) +
    sum(log(0.3 * dpois(c(0, 3), 2) + 0.7 * dpois(c(0, 3), exp(0.4)))))
  cens <- build(jaba_model({
    m ~ normal(0, 1)
    y ~ normal(m, 2) |> manifest() |> censor(lower = 0, upper = 3)
  }), list(y = y))
  expect_equal(ir_logjoint(cens, list(m = 0.4)), dnorm(0.4, log = TRUE) + sum(dnorm(y[1:2], 0.4, 2, log = TRUE)) +
    pnorm(0, 0.4, 2, log.p = TRUE) + pnorm(3, 0.4, 2, lower.tail = FALSE, log.p = TRUE))
})

test_that("ir_logjoint() stops for what it cannot evaluate", {
  m <- jaba_model({
    b ~ normal(0, 1)
    s ~ half_normal(1)
    mu <- b * x
    y ~ normal(mu, s) |> manifest()
  })
  ir <- build(m, list(x = 1:3, y = c(1, 2, 3)))
  v <- list(b = 1, s = 0.5)
  expect_error(ir_logjoint(ir, list(b = 1)), "give `s` in `values`")
  expect_error(ir_logjoint(ir, c(v, list(zz = 1))), "no variable `zz`")
  expect_error(ir_logjoint(ir, list(b = 1:2, s = 1)), "`b` needs 1 numbers")
  expect_error(ir_logjoint(ir, c(v, list(y = c(1, 2, 4)))), "`y` is data")
  expect_error(ir_logjoint(ir, list(b = 1, s = -1)), "`y\\[1\\]` is not a number; check its arguments .*sd = -1")
  tab <- ir_logjoint(ir, v, by = "row")
  expect_identical(tab$node, c("b", "s", "y[1]", "y[2]", "y[3]"))
  expect_equal(sum(tab$logdens), ir_logjoint(ir, v))
  register_distribution("t_mine", "a", log_prob = \(x, a) dnorm(x, a, 2, log = TRUE))
  ir2 <- build(jaba_model({
    y ~ t_mine(1) |> manifest()
  }), list(y = 1))
  expect_equal(ir_logjoint(ir2, list()), dnorm(1, 1, 2, log = TRUE))
  # Missing responses do not count, but they need values when another statement reads them
  ir3 <- build(m, list(x = 1:3, y = c(1, NA, 3)))
  expect_equal(ir_logjoint(ir3, v), dnorm(1, log = TRUE) + log(2) + dnorm(0.5, log = TRUE) + sum(dnorm(c(1, 3), c(1, 3), 0.5, log = TRUE)))
})
