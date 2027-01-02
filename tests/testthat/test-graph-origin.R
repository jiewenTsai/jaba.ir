# Whether the origin and the scale are fixed: read only from the graph
odata <- function(N = 40, J = 6) {
  d <- c(list(N = N, J = J), as.list(expand.grid(person = seq_len(N), item = seq_len(J))))
  d$y <- rep(0:1, length.out = N * J)
  d$score <- rep(1:3, length.out = N * J)
  d$x <- sin(seq_len(N))
  d$group <- rep(1:2, length.out = N)
  d$q1 <- rep(0:1, length.out = J)
  d$q2 <- cos(seq_len(J))
  d$one <- replace(rep(NA_real_, J), 1, 0)
  d
}
# When b has its own mean, b is integrated out too
ograph <- function(model, data = odata()) {
  g <- jaba_graph(model, data)
  if ("mb" %in% names(g$nodes)) g |> integrate_out(theta, b) else g |> integrate_out(theta)
}
origin <- function(model, data = odata()) graph_origin(ograph(model, data))
ml <- function(model, data = odata()) fit(ograph(model, data), graph_method("ecm", "ml"))
says <- function(e) tryCatch({ e; "" }, error = conditionMessage)
registerS3method("fit_graph", "jaba_method_ecm", function(method, g) graph_marked_model(g, method$integral), envir = asNamespace("jaba.graph"))
# Change the model as the printed lines say
repaired <- function(model, fix) {
  for (line in lapply(fix, str2lang)) {
    at <- which(vapply(as.list(model$expr)[-1L], \(s) identical(s[[2L]], line[[2L]]), NA)) + 1L
    model$expr[[at]] <- line
  }
  model
}

fixed <- list(
  rasch = jaba_model({
    s ~ half_normal(1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, s, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }),
  two_pl = jaba_model({
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }),
  covariate = jaba_model({
    be ~ normal(0, 1)
    s ~ half_normal(1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(be * x, s, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }),
  one_item = jaba_model({
    m ~ normal(0, 1)
    b ~ normal(0, 3, dim = J) |> fix(one)
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }),
  moderated = jaba_model({
    s1 ~ normal(0, 1)
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, exp(s1 * x), dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }),
  lltm = jaba_model({
    m ~ normal(0, 1)
    h ~ normal(0, 1, dim = 2)
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - h[1] * q1[item] - h[2] * q2[item]) |> manifest()
  }),
  graded = jaba_model({
    kap ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    score ~ ordered_logistic(theta[person], kap[item, ]) |> manifest()
  })
)

free <- list(
  intercept = jaba_model({
    mu ~ normal(0, 1)
    mb ~ normal(0, 1)
    b ~ normal(mb, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = mu + theta[person] - b[item]) |> manifest()
  }),
  named_line = jaba_model({
    mu ~ normal(0, 1)
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    eta <- mu + theta[person] - b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  }),
  two_pl = jaba_model({
    m ~ normal(0, 1)
    s ~ half_normal(1)
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(m, s, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }),
  two_pl_line = jaba_model({
    m ~ normal(0, 1)
    s ~ half_normal(1)
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(m, s, dim = N)
    eta <- a[item] * (theta[person] - b[item])
    y ~ bernoulli(logit = eta) |> manifest()
  }),
  groups = jaba_model({
    m ~ normal(0, 1, dim = 2)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(m[group], 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }),
  moderated = jaba_model({
    s0 ~ normal(0, 1)
    s1 ~ normal(0, 1)
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, exp(s0 + s1 * x), dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item])) |> manifest()
  }),
  # m cancels in every line and is still not fixed
  cancels = jaba_model({
    m ~ normal(0, 1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - mean(theta) - b[item]) |> manifest()
  })
)

test_that("a model whose origin and scale are fixed is fitted", {
  for (n in names(fixed)) {
    expect_identical(origin(fixed[[n]])$status, "fixed", info = n)
    expect_no_error(expect_no_warning(suppressMessages(ml(fixed[[n]]))))
  }
})

test_that("a model with a free origin or scale stops, and the printed line fixes it", {
  for (n in names(free)) {
    r <- origin(free[[n]])
    expect_identical(r$status, "not fixed", info = n)
    expect_match(says(suppressMessages(ml(free[[n]]))), "not fixed", fixed = TRUE, info = n)
    expect_identical(origin(repaired(free[[n]], r$fix))$status, "fixed", info = n)
  }
})

test_that("the message names what moves and one way to fix it", {
  msg <- says(suppressMessages(ml(free$two_pl)))
  expect_match(msg, "the level of `theta`", fixed = TRUE)
  expect_match(msg, "m <- 0", fixed = TRUE)
  expect_match(msg, "s <- 1", fixed = TRUE)
  expect_match(msg, "ecm(objective = \"map\")", fixed = TRUE)
  expect_identical(origin(free$moderated)$kind, "scale")
  # "map" has priors and is not checked
  expect_no_error(suppressMessages(fit(jaba_graph(free$two_pl, odata()) |> integrate_out(theta), graph_method("ecm", "map"))))
})

test_that("centring on its own line runs, centring inside a line stops", {
  named <- jaba_model({
    m ~ normal(0, 1)
    b0 ~ normal(0, 3, dim = J)
    b <- b0 - mean(b0)
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  expect_message(suppressMessages(ml(named), classes = "none"), "`b0` is not fixed, only `b` is", fixed = TRUE)
  inside <- jaba_model({
    m ~ normal(0, 1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - (b[item] - mean(b))) |> manifest()
  })
  expect_match(says(suppressMessages(ml(inside))), "write the centring on its own line", fixed = TRUE)
})

test_that("a line that cannot be read gives a warning and the fit goes on", {
  mixed <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ mixture(c(0.1, 0.9), bernoulli(p = 0.5), bernoulli(logit = theta[person] - b[item])) |> manifest()
  })
  expect_identical(origin(mixed)$status, "not read")
  expect_warning(suppressMessages(ml(mixed)), "Origin not checked: the line for `y` cannot be read", fixed = TRUE)
})

test_that("BUGS code with loops is read the same way", {
  code <- \(m) bquote({
    for (r in 1:n) { y[r] ~ dbern(ilogit(theta[person[r]] - b[item[r]])) }
    for (p in 1:N) { theta[p] ~ dnorm(.(m), 1) }
    for (j in 1:J) { b[j] ~ dnorm(0, 0.1) }
    m ~ dnorm(0, 1)
  })
  d <- odata()
  d <- c(d[c("N", "J", "person", "item", "y")], n = length(d$y))
  loose <- \(m) length(origin_free(origin_solve(ir_compile(code(m), d), "theta")))
  expect_identical(loose(quote(m)), 1L)
  expect_identical(loose(0), 0L)
})

test_that("many rows with a covariate are checked together", {
  d <- odata(5000, 20)
  g <- jaba_graph(fixed$covariate, d) |> integrate_out(theta)
  graph_ir(g)
  expect_lt(system.time(r <- graph_origin(g))[["elapsed"]], 5)
  expect_identical(r$status, "fixed")
})

test_that("condition_out() stops when the difficulties can move together", {
  condition <- function(model, data = odata()) says(condition_out(jaba_graph(model, data), theta))
  one <- jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(one)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  none <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  lltm <- jaba_model({
    h ~ normal(0, 1, dim = 2)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - h[1] * q1[item] - h[2] * q2[item]) |> manifest()
  })
  groups <- jaba_model({
    b ~ normal(0, 3, dim = c(J, 2)) |> fix(which_b)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item, group[person]]) |> manifest()
  })
  expect_identical(condition(one), "")
  expect_identical(condition(lltm), "")
  expect_match(condition(none), "condition_out(theta) leaves the origin of `b` free", fixed = TRUE)
  first <- odata()$one
  expect_match(condition(groups, c(odata(), list(which_b = cbind(first, NA)))), "leaves the origin of `b` free", fixed = TRUE)
  expect_identical(condition(groups, c(odata(), list(which_b = cbind(first, first)))), "")
  # Two sets of persons have no common items; one item is not enough
  apart <- odata()
  use <- (apart$item <= 3) == (apart$person <= 20)
  for (v in c("person", "item", "y", "score")) apart[[v]] <- apart[[v]][use]
  expect_match(condition(one, apart), "leaves the origin of `b` free", fixed = TRUE)
})

test_that("a check that cannot finish warns and does not stop the model", {
  d <- list(N = 6, J = 4, person = rep(1:6, 4), item = rep(1:4, each = 6), y = rep(0:1, 12))
  for (k in 1:3) {
    d[[paste0("a", k)]] <- as.numeric(d$item == k)
    d[[paste0("c", k)]] <- as.numeric(d$item == k + 1)
  }
  m <- jaba_model({
    l1 ~ lognormal(-0.3, 0.4, dim = J)
    l2 ~ lognormal(-0.3, 0.4, dim = J)
    u12 ~ beta(2, 2)
    u13 ~ beta(2, 2)
    u23 ~ beta(2, 2)
    z1 ~ normal(0, 1, dim = N)
    z2 ~ normal(0, 1, dim = N)
    z3 ~ normal(0, 1, dim = N)
    r12 <- 2 * u12 - 1
    r13 <- 2 * u13 - 1
    p23 <- 2 * u23 - 1
    y ~ bernoulli(probit = (l1[item] * a1 + l2[item] * c1) * z1[person] +
      (l1[item] * a2 + l2[item] * c2) * (r12 * z1[person] + sqrt(1 - r12^2) * z2[person]) +
      (l1[item] * a3 + l2[item] * c3) * (r13 * z1[person] + p23 * sqrt(1 - r13^2) * z2[person] + sqrt((1 - r13^2) * (1 - p23^2)) * z3[person])) |> manifest()
  })
  g <- jaba_graph(m, d) |> integrate_out(z1, z2, z3)
  expect_no_error(x <- graph_origin(g))
  expect_true(x$status %in% c("not read", "not fixed", "fixed"))
  local_mocked_bindings(origin_describe = \(...) origin_unread("the expression has too many terms"))
  loose <- jaba_model({
    mu ~ normal(0, 5)
    b ~ normal(0, 5, dim = J)
    z1 ~ normal(mu, 1, dim = N)
    y ~ bernoulli(logit = z1[person] - b[item]) |> manifest()
  })
  g <- jaba_graph(loose, d) |> integrate_out(z1)
  expect_identical(graph_origin(g)$status, "not read")
  expect_warning(graph_check_origin(g, list(name = "ecm"), "g"), "Origin not checked: the line for `y`", fixed = TRUE)
})

test_that("group means, regressions, clusters, response times and loglik() give the answer worked out by hand", {
  set.seed(9)
  d <- c(as.list(expand.grid(person = 1:30, item = 1:5)), list(N = 30, J = 5, n = 150, x = rnorm(30), w = rnorm(5), grp = rep(1:2, 15), cl = rep(1:6, 5)))
  d$y <- rbinom(150, 1, .5)
  d$t <- rnorm(150)
  says <- \(m, v) graph_origin(eval(bquote(integrate_out(jaba_graph(m, d), .(as.name(v))))))$status
  irt <- \(mean) eval(bquote(jaba_model({
    b0 ~ normal(0, 1)
    be ~ normal(0, 1)
    s ~ half_normal(1)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(.(mean), s, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })))
  expect_identical(says(irt(quote(b0 + be * x)), "theta"), "not fixed")
  expect_identical(says(jaba_model({
    m ~ normal(0, 1)
    g1 ~ normal(0, 1)
    b <- g1 * w
    theta ~ normal(m, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), "theta"), "fixed")
  expect_identical(says(jaba_model({
    m ~ normal(0, 1)
    sc ~ half_normal(1)
    u ~ normal(m, sc, dim = 6)
    b ~ normal(0, 2, dim = J)
    y ~ bernoulli(logit = u[cl[person]] - b[item]) |> manifest()
  }), "u"), "not fixed")
  speed <- \(sd) eval(bquote(jaba_model({
    la ~ lognormal(0, .5)
    be ~ normal(0, 2, dim = J)
    s ~ half_normal(1)
    st ~ half_normal(1)
    st2 <- st + 0
    tau ~ normal(0, .(sd), dim = N)
    t ~ normal(be[item] - la * tau[person], s) |> manifest()
  })))
  expect_identical(says(speed(quote(st2)), "tau"), "not fixed")
  expect_identical(says(jaba_model({
    m ~ normal(0, 1)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(m, 1, dim = N)
    y ~ loglik(y * (theta[person] - b[item]) - log1p(exp(theta[person] - b[item]))) |> manifest()
  }), "theta"), "not read")
  loops <- \(mean, prec, more) length(origin_free(origin_solve(ir_compile(bquote({
    for (r in 1:n) { y[r] ~ dbern(ilogit(a[item[r]] * theta[person[r]] - b[item[r]])) }
    for (p in 1:N) { theta[p] ~ dnorm(.(mean), .(prec)) }
    for (j in 1:J) { a[j] ~ dlnorm(0, 4); b[j] ~ dnorm(0, 0.1) }
    .(more)
  }), d[c("n", "N", "J", "y", "item", "person", if ("grp" %in% all.vars(mean)) "grp")]), "theta")))
  expect_identical(loops(quote(mu[grp[p]]), 1, quote({ mu[1] <- 0; mu[2] ~ dnorm(0, 1) })), 0L)
  expect_identical(loops(quote(mu[grp[p]]), 1, quote(for (k in 1:2) { mu[k] ~ dnorm(0, 1) })), 1L)
  expect_identical(loops(0, quote(tau), quote(tau ~ dgamma(2, 2))), 1L)
})

test_that("the check keeps one row of each kind, and all rows where persons are compared or differ", {
  N <- 30L; J <- 4L
  d <- list(y = rbinom(N * J, 1, 0.5), person = rep(1:N, J), item = rep(1:J, each = N), other = rep(c(2:N, 1L), J), group = rep(1:2, N / 2), z = rnorm(N), N = N, J = J)
  left <- function(theta, eta) length(origin_rows(jaba_graph(eval(bquote(jaba_model({
    .(if ("m" %in% all.vars(theta)) quote(m ~ normal(0, 1, dim = 2)) else quote(m <- 0))
    .(if ("a" %in% all.vars(eta)) quote(a ~ lognormal(0, 0.5, dim = J)) else quote(a <- 1))
    b ~ normal(0, 2, dim = J)
    theta ~ .(theta)
    y ~ bernoulli(logit = .(eta)) |> manifest()
  }))), d) |> integrate_out(theta))$data$y)
  line <- quote(a[item] * theta[person] - b[item])
  expect_equal(left(quote(normal(0, 1, dim = N)), line), J)
  expect_equal(left(quote(normal(m[group], 1, dim = N)), line), 2 * J)
  expect_equal(left(quote(normal(m[1] * z, 1, dim = N)), line), N * J)
  expect_equal(left(quote(normal(0, 1, dim = N)), quote(theta[person] - theta[other] - b[item])), N * J)
  d$M <- N * J
  expect_equal(left(quote(normal(0, 1, dim = N)), quote(theta[person] - b[item] + rep(0, M))), N * J)
  expect_equal(left(quote(normal(0, 1, dim = N)), quote(theta[person] - mean(theta) - b[item])), J)  # all persons are alike
})
