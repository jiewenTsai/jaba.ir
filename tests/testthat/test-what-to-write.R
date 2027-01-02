# A form that the language or an engine does not take stops at once, with what to write in its place

stops <- \(e) tryCatch({force(e); ""}, error = conditionMessage)
graph <- \(body, data) eval(bquote(jaba_graph(jaba_model(.(body)), data)))
send <- \(body, data) graph_gllvam_spec(graph(body, data))$spec
pairs <- function(N = 20L) list(y = rep(c(0.5, -1, 0.2, 1.4), length.out = 2 * N), person = rep(1:N, 2), k = rep(1:2, each = N), grp = rep(1:2, length.out = N),
  N = N, G = 2L, I2 = diag(2), zero = c(0, 0), one = c(1, 1))

# The lines of a message that are statements of a model
written <- \(text) unlist(lapply(grep(" ~ | <- ", strsplit(text, "\n")[[1L]], value = TRUE), \(l) as.list(parse(text = l))))

test_that("a matrix per group stops in jaba_graph(), and the printed form is a model", {
  d <- pairs()
  for (fixed in c(FALSE, TRUE)) for (prior in list(quote(inv_wishart(4, I2, dim = G)), quote(wishart(4, I2, dim = G)), quote(lkj_corr(2, dim = c(G, 2))))) {
    if (fixed) prior <- call("fix", prior, quote(I2))
    msg <- stops(graph(bquote({
      Phi ~ .(prior)
      eta ~ multi_normal(zero, cov = Phi, dim = N) |> latent()
      y ~ normal(eta[person, k], 1) |> manifest()
    }), d))
    expect_match(msg, "gives one matrix, so `Phi` ", fixed = TRUE)
    lines <- written(msg)
    expect_length(lines, 6L)
    g <- graph(as.call(c(quote(`{`), lines, quote(y ~ normal((k == 1) * f1[person] + (k == 2) * f2[person], 1) |> manifest()))), d)
    expect_true(graph_gllvam_view(g)$certified)
  }
  expect_match(stops(graph(quote({I2 ~ inv_wishart(4, diag(2)) |> manifest(); y ~ normal(0, 1) |> manifest()}), d)), "is a prior; `I2` is in `data`", fixed = TRUE)
})

test_that("variational() stops at a covariance matrix that changes from unit to unit", {
  d <- c(pairs(), list(x = seq(-1, 1, length.out = 20), Phi = array(diag(2), c(2, 2, 2))))
  one <- \(eta, tau = quote(half_normal(1, dim = 2))) bquote({
    tau ~ .(tau)
    R ~ lkj_corr(2, dim = 2)
    eta ~ .(eta) |> latent()
    y ~ normal(eta[person, k] + tau[1] + R[1, 2], 1) |> manifest()
  })
  for (b in list(one(quote(multi_normal(zero, sd = tau[grp, ], corr = R, dim = N)), quote(half_normal(1, dim = c(G, 2)))),
    one(quote(multi_normal(zero, sd = tau * exp(0.1 * x), corr = R, dim = N))), one(quote(multi_normal(zero, cov = Phi[, , grp], dim = N))))) {
    if (length(b[[2L]][[3L]]$dim) > 1L) b[[5L]] <- quote(y ~ normal(eta[person, k], 1) |> manifest())
    msg <- stops(send(b, d))
    expect_match(msg, "one covariance matrix for all units, and that of `eta` changes from unit to unit; use nuts()", fixed = TRUE)
    expect_length(written(msg), 6L)
    expect_no_match(msg, "another method")
  }
  # One matrix: a covariate in a mean, and values for the columns when there are as many units as columns
  expect_length(send(one(quote(multi_normal(zero, sd = tau * mean(x^2), corr = R, dim = N))), d)$layer1_cont, 1L)
  expect_length(send(one(quote(multi_normal(zero, sd = tau[1:2] * one[1:2], corr = R, dim = N))), pairs(2L))$layer1_cont, 1L)
  expect_length(send(quote({
    tau ~ half_normal(1, dim = 2)
    eta ~ multi_normal(zero, sd = tau[1:2], corr = I2, dim = N) |> latent()
    y ~ normal(eta[person, k], 1) |> manifest()
  }), pairs())$layer1_cont, 1L)
})

test_that("a matrix argument that cannot be read is named as it was written", {
  expect_match(stops(graph(quote({
    s ~ half_normal(1)
    Phi ~ inv_wishart(4, I2)
    eta ~ multi_normal(zero, cov = s * Phi, dim = N) |> latent()
    y ~ normal(eta[person, k], 1) |> manifest()
  }), pairs())), "write the matrix `s * Phi` as one variable", fixed = TRUE)
})

test_that("a model that cannot be translated stops in jaba_graph(); a warning waits for the fit and comes once", {
  expect_match(stops(graph(quote({
    b ~ normal(0, 1, dim = 3)
    y ~ normal(b, 1) |> manifest()
  }), pairs())), "`y`|`b`")
  expect_no_warning(g <- graph(quote({
    b ~ normal(0, 1)
    y ~ normal(b * x[person], 1) |> manifest()
  }), c(pairs(), list(x = rnorm(40)))))
  expect_warning(graph_translated(g), "`x` has 40 values, one per row")
})

test_that("a distribution that jaba.torch does not have as data is named, also without mixture()", {
  d <- pairs()
  for (w in list(quote(half_normal(s)), quote(uniform(0, s)))) {
    msg <- stops(send(bquote({s ~ half_normal(1); y ~ .(w) |> manifest()}), replace(d, "y", list(abs(d$y)))))
    expect_match(msg, sprintf("`y` ~ %s(): jaba.torch does not have this distribution for data", as.character(w[[1L]])), fixed = TRUE)
    expect_no_match(msg, "mixture")
  }
})

test_that("a scale that is an expression of the arguments gives no start, and no error", {
  for (w in list(quote(exponential(r)), quote(inv_gamma(3, r)))) {
    s <- send(bquote({r ~ gamma(2, 1); y ~ .(w) |> manifest()}), list(y = c(0.2, 1, 2.5)))
    expect_length(s$layer3_h[[1L]]$start, 0L)
  }
})

test_that("a response that belongs to no person stops before Python", {
  d <- c(pairs(), list(y2 = rnorm(7)))
  expect_match(stops(send(quote({
    m ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ normal(theta[person], 1) |> manifest()
    y2 ~ normal(m, 1) |> manifest()
  }), d)), "belong to a unit of `theta`, and `y2` does not.\n  Groups of persons", fixed = TRUE)
})

test_that("the export takes two forms of bounds and says so for the others", {
  prior <- \(p, ...) send(bquote({v ~ .(p); y ~ normal(v[grp], 1) |> manifest()}), list(y = c(1, 2, 1, 2), grp = c(1, 1, 2, 2), top = 3L, ...))$layer2_u[[1L]]
  expect_identical(prior(quote(normal(1, 2, dim = 2, lower = 0L)))[c("dist", "bijector")], list(dist = "normal_above_0", bijector = "log"))
  b <- prior(quote(normal(1, 2, dim = 2, lower = -1, upper = top)))
  expect_identical(b[c("dist", "bijector")], list(dist = "normal_between", bijector = "interval"))
  expect_identical(vapply(b$arg_asts, \(a) a$name %||% if (a$kind == "const") as.character(a$val) else a$fn, ""), c("neg", "top", "1", "2"))
  for (p in list(quote(normal(1, 2, dim = 2, lower = 1)), quote(normal(1, 2, dim = 2, upper = 3)), quote(normal(1, 2, dim = 2, lower = 0, upper = Inf)),
    quote(lognormal(0, 1, dim = 2, upper = 3)))) {
    msg <- stops(prior(p))
    expect_match(msg, "two finite numbers. `v` has ", fixed = TRUE)
    expect_match(msg, deparse1(p[[1L]]), fixed = TRUE)
  }
  for (p in list(quote(normal(1, 2, dim = 2, lower = top, upper = 0)), quote(normal(1, 2, dim = 2, lower = 2, upper = 2)))) {
    expect_identical(stops(prior(p)), "`v`: the lower bound must be below the upper bound.")
  }
  expect_match(stops(prior(quote(normal(1, 2, dim = 2, lower = 0, upper = 3) |> ordered()))), "ordered() with two bounds", fixed = TRUE)
})

test_that("the gate names a modifier and what to write; after profile_out() a parameter keeps its own", {
  d <- pairs()
  rasch <- \(b, theta = quote(normal(0, 1, dim = N) |> latent())) bquote({
    b ~ .(b)
    theta ~ .(theta)
    y ~ normal(theta[person] - b[k], 1) |> manifest()
  })
  expect_match(stops(send(rasch(quote(normal(0, 2, dim = 2) |> tie(c(1, 1)))), d)), "read b[same[item]].\n  Or fit the model with nuts().", fixed = TRUE)
  expect_match(stops(send(rasch(quote(normal(0, 2, dim = 2) |> fix(c(0, NA), as_data = TRUE))), d)), "fix(as_data = TRUE) of `b`.\n  With fix(values)", fixed = TRUE)
  expect_match(stops(graph_gllvam_spec(graph(rasch(quote(normal(0, 2, dim = 2)), quote(normal(0, 1, dim = N) |> fix(c(0, rep(NA, N - 1))))), d) |> integrate_out(theta))),
    "the fix() of `theta`", fixed = TRUE)
  expect_match(stops(send(quote({
    Om ~ wishart(4, I2)
    eta ~ multi_normal(zero, prec = Om, dim = N) |> latent()
    y ~ normal(eta[person, k], 1) |> manifest()
  }), d)), "the `prec =` of `eta`.\n  Write cov =, or sd = with corr =.", fixed = TRUE)
  for (b in list(quote(normal(0, 2, dim = 2) |> ordered()), quote(normal(0, 2, dim = 2, lower = 0)), quote(normal(0, 2, dim = 2) |> fix(c(0, NA))))) {
    expect_length(graph_gllvam_spec(graph(rasch(b), d) |> profile_out(b))$spec$layer2_u, 1L)
  }
})

test_that("a series as data is a model; missing values stop it, and variational() names nuts() once", {
  y <- c(0.3, -0.2, 0.5, 0.1)
  body <- quote({r ~ uniform(-1, 1); y ~ ar1(r, 0.8, dim = 4) |> manifest()})
  g <- graph(body, list(y = y))
  lp <- sum(dnorm(y, c(0, 0.4 * y[-4]), c(0.8 / sqrt(1 - 0.4^2), rep(0.8, 3)), log = TRUE)) + log(1 / 2)
  expect_equal(ir_logjoint(graph_ir(g), list(r = 0.4)), lp)
  expect_match(stops(graph(body, list(y = replace(y, 2, NA)))), "needs every time point.*\n  e ~ ar1\\(r, 0.8, dim = 4\\)\n  y ~ normal\\(e\\[t\\], sigma\\)")
  msg <- stops(graph_gllvam_spec(g))
  expect_match(msg, "`y` ~ ar1(): a series that is a latent variable or data needs nuts()", fixed = TRUE)
  expect_length(gregexpr("ar1", msg)[[1L]], 1L)
  z <- stops(send(quote({
    m ~ normal(0, 1, dim = 2)
    z ~ markov(c(0.5, 0.5), I2, dim = N) |> enumerate()
    y ~ normal(m[z[person]], 1) |> manifest()
  }), pairs()))
  expect_match(z, "a chain for each person, dim = c(N, T); or write each occasion on its own line", fixed = TRUE)
  expect_identical(lengths(regmatches(z, gregexpr("markov()", z, fixed = TRUE))), 1L)
  expect_no_match(z, "another method")
})

test_that("a random effect without a mark: the message has the line with latent()", {
  d <- list(y = rnorm(12), grp = rep(1:4, 3), G = 4)
  ask <- \(u, ...) stops(graph_check_fit(graph(bquote({
    a ~ normal(0, 5)
    ..(list(...))
    u ~ .(u)
    y ~ normal(a + u[grp], 1) |> manifest()
  }, splice = TRUE), d), graph_method("ecm", "map")))
  s <- quote(s ~ half_normal(2))
  msg <- ask(quote(normal(0, s, dim = G)), s)
  expect_match(msg, "`u` has one value for each `grp`, and its sd `s` is estimated too.", fixed = TRUE)
  expect_identical(written(msg), list(quote(u ~ normal(0, s, dim = G) |> latent())))
  expect_match(msg, "Or for this fit only: fit(g |> integrate_out(u), ecm(", fixed = TRUE)
  expect_match(msg, "With this mark no engine needs integrate_out(u).", fixed = TRUE)
  # The argument as it was written: here `v` is a variance
  expect_match(ask(quote(normal(0, sqrt(v), dim = G)), quote(v ~ inv_gamma(2, 1))), "its sd `sqrt(v)` is estimated too.", fixed = TRUE)
  # A known sd, and a prior that ecm() does not integrate, keep the general text
  expect_match(ask(quote(normal(0, 1, dim = G))), "The graph does not say how to treat `u`", fixed = TRUE)
  expect_match(ask(quote(student_t(4, 0, s, dim = G)), s), "The graph does not say how to treat `u`", fixed = TRUE)
})
