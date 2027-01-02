# After a fit: the column of labels, the quantities of `<-` lines, and curves. A made-up engine gives the draws, so the answers
# can be computed by hand

# A sampler: a matrix of draws with the names of the elements
toy_draws <- function(g, draws, chain = rep(1L, nrow(draws))) {
  registerS3method("fit_worlds", "toy_draws", \(f, n = NULL) {
    keep <- seq_len(min(n %||% 10, nrow(f$draws)))
    var <- sub("\\[.*$", "", colnames(f$draws))
    list(n = length(keep), weight = NULL, values = \(s) lapply(split(f$draws[s, ], factor(var, unique(var))), unname))
  }, envir = asNamespace("jaba.graph"))
  registerS3method("summary", "toy_draws", \(object, pars = NULL, level = 0.95, ...) {
    x <- object$draws[, if (is.null(pars)) TRUE else sub("\\[.*$", "", colnames(object$draws)) %in% pars | colnames(object$draws) %in% pars, drop = FALSE]
    q <- apply(x, 2, quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
    fit_table(data.frame(par = colnames(x), estimate = colMeans(x), sd = apply(x, 2, sd), lower = q[1, ], upper = q[2, ], rhat = 1), header = "A toy")
  }, envir = baseenv())
  registerS3method("confint", "toy_draws", \(object, parm, level = 0.95, ...) {
    s <- summary(object, pars = if (!missing(parm)) parm, level = level)
    matrix(c(s$lower, s$upper), ncol = 2, dimnames = list(s$par, c("2.5 %", "97.5 %")))
  }, envir = asNamespace("stats"))
  structure(list(draws = draws, chain = chain), jaba_graph = g, jaba_method = graph_method("gibbs"), class = c("jaba_graph_fit", "toy_draws"))
}
named <- function(x, v) `colnames<-`(x, sprintf("%s[%d]", v, seq_len(ncol(x))))

Y <- matrix(c(1, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1), 4, dimnames = list(NULL, c("sleep", "mood", "work")))

test_that("jaba_data() puts the ids on the index columns, and they stay after c()", {
  d <- jaba_data(Y, id = c("ann", "bob", "cho", "dee"))
  expect_identical(attr(d$item, "labels"), colnames(Y))
  expect_identical(attr(c(d, list(k = 1))$person, "labels"), c("ann", "bob", "cho", "dee"))
  # A person without answers is left out, and the others keep their ids
  Y[2, ] <- NA
  e <- jaba_data(Y, id = c("ann", "bob", "cho", "dee"), quiet = TRUE)
  expect_identical(attr(e$person, "labels"), c("ann", "cho", "dee"))
  # Items without names of their own have no labels
  expect_null(attr(jaba_data(unname(Y), quiet = TRUE)$item, "labels"))
  # Long data: the numbering is printed
  l <- jaba_data(c(1, 0, 0, 1), person = c("b", "a", "b", "a"), item = c("q2", "q2", "q1", "q1"))
  expect_output(print(l), "items: 1 = q2, 2 = q1", fixed = TRUE)
  expect_no_match(capture.output(print(d)), "items: 1")
})

test_that("summary() and predict() have the labels in a column, and the names keep their numbers", {
  d <- jaba_data(Y, id = c("ann", "bob", "cho", "dee"))
  m <- jaba_model({
    s ~ half_normal(1)
    a ~ normal(0, 1, dim = c(J, 2))
    b ~ normal(0, s, dim = J)
    w ~ normal(0, 1, dim = 3)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item, 1] * theta[person] + a[item, 2] - b[item] + w[fac[item]]) |> manifest()
  })
  g <- jaba_graph(m, c(d, list(fac = c(1, 2, 3))))
  expect_identical(graph_labels(g, c("s", "b[2]", "a[1,2]", "theta[4]", "w[1]")), c("", "mood", "sleep, 2", "dee", ""))
  expect_null(graph_labels(g, c("s", "w[1]")))
  n <- c("s", sprintf("a[%d,%d]", rep(1:3, 2), rep(1:2, each = 3)), sprintf("b[%d]", 1:3), sprintf("w[%d]", 1:3), sprintf("theta[%d]", 1:4))
  f <- toy_draws(g, matrix(abs(rnorm(20 * length(n))), 20, dimnames = list(NULL, n)))
  s <- summary(f)
  expect_identical(names(s)[1:5], c("par", "estimate", "sd", "lower", "upper"))
  expect_identical(s$par, n)
  expect_identical(s$label[s$par == "b[3]"], "work")
  expect_match(capture.output(print(s))[2], "^ *par +label +estimate +sd +lower +upper +rhat")
  p <- predict(f, type = "theta")
  expect_identical(p$label, c("ann", "bob", "cho", "dee"))
  expect_identical(rownames(p), sprintf("theta[%d]", 1:4))
  expect_identical(rownames(predict(f, type = "a"))[4], "a[1,2]")
  # Without labels there is no such column
  plain <- lapply(d, c)
  attributes(plain$item) <- attributes(plain$person) <- NULL
  g0 <- jaba_graph(m, c(plain, list(fac = c(1, 2, 3))))
  f0 <- toy_draws(g0, f$draws)
  expect_null(summary(f0)$label)
  expect_identical(graph_translated(g0)$code, graph_translated(g)$code)
  # coords with the name of the index column give the labels too, and coords that nothing uses stop
  expect_identical(graph_labels(jaba_graph(m, g0$data, coords = list(item = c("x", "y", "z"))), "b[2]"), "y")
  expect_error(graph_translated(jaba_graph(m, g0$data, coords = list(items = c("x", "y", "z")))), "no variable names such a dimension")
  expect_error(graph_translated(jaba_graph(m, g0$data, coords = list(item = c("x", "y")))), "`coords$item` has 2 labels, and `a` has 3 elements in dimension 1", fixed = TRUE)
  # A column that was numbered again is not the one of jaba_data()
  turned <- c(d, list(fac = c(1, 2, 3)))
  turned$item <- turned$J + 1 - turned$item
  expect_null(graph_labels(jaba_graph(m, turned), "b[1]"))
  expect_identical(graph_labels(jaba_graph(m, turned), "theta[1]"), "ann")
  # Two sets of labels on one axis: none
  two <- c(d, list(fac = c(1, 2, 3), other = structure(d$item, labels = c("u", "v", "x"))))
  m2 <- jaba_model({
    b ~ normal(0, 1, dim = J)
    y ~ bernoulli(logit = b[item] + b[other]) |> manifest()
  })
  expect_null(graph_labels(jaba_graph(m2, two), "b[1]"))
  # Levels that look like numbers are names, not places
  d$item <- factor(d$item, labels = c("2", "3", "1"))
  expect_null(graph_labels(jaba_graph(m, c(d, list(fac = 1:3))), c("b[2]", "b[3]")))
})

test_that("a level with a comma does not change the labels of the other axis", {
  d <- jaba_data(Y, id = c("ann", "bob", "cho", "dee"))
  d$part <- factor(ifelse(d$item > 2, "written", "oral, short"))
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    u ~ normal(0, 1, dim = c(N, 2))
    y ~ bernoulli(logit = u[person, part] - b[item]) |> manifest()
  })
  n <- c(sprintf("b[%d]", 1:3), sprintf("u[%d,%d]", rep(1:4, 2), rep(1:2, each = 4)))
  g <- jaba_graph(m, d)
  f <- toy_draws(g, matrix(rnorm(20 * 11), 20, dimnames = list(NULL, n)))
  expect_no_warning(p <- predict(f, type = "u"))
  expect_identical(rownames(p)[c(1, 5)], c("u[1,oral, short]", "u[1,written]"))
  expect_identical(p$label, paste0(c("ann", "bob", "cho", "dee"), rep(c(", oral, short", ", written"), each = 4)))
  expect_identical(graph_labels(g, c("b[2]", "u[3,oral, short]")), c("mood", "cho, oral, short"))
  # Such an element of a `<-` line can be asked for by its name
  d$item <- factor(d$item, labels = c("s, l", "m", "w"))
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    z <- 2 * b
    y ~ bernoulli(logit = z[item]) |> manifest()
  })
  f <- toy_draws(jaba_graph(m, d), f$draws[, 1:3])
  expect_equal(summary(f, pars = "z[s, l]")$estimate, 2 * mean(f$draws[, 1]))
})

test_that("a <- line is computed from the same draws as the parameters, in summary(), confint() and as_draws()", {
  g <- jaba_graph(jaba_model({
    a ~ normal(0, 1, dim = 2)
    b ~ normal(0, 1)
    ab <- a * b
    gap <- a[1] - a[2]
    y ~ normal(a[1] + b * x, 1) |> manifest()
  }), list(y = c(1, 2, 0), x = 1:3))
  set.seed(1)
  f <- toy_draws(g, cbind(named(matrix(rnorm(80), 40), "a"), b = rnorm(40)), chain = rep(1:2, each = 20))
  a <- f$draws[, 1:2]
  ab <- a * f$draws[, "b"]
  s <- summary(f, pars = c("a", "ab", "gap"), level = 0.8)
  expect_identical(s$par, c("a[1]", "a[2]", "ab[1]", "ab[2]", "gap"))
  expect_equal(s$estimate[3:4], unname(colMeans(ab)))
  expect_equal(s$estimate[5], s$estimate[1] - s$estimate[2])
  expect_equal(s$sd[3:4], unname(apply(ab, 2, sd)))
  expect_equal(s$upper[4], quantile(ab[, 2], 0.9, names = FALSE))
  expect_identical(s$rhat[3:5], rep(NA_real_, 3))
  expect_s3_class(s, "jaba_fit_table")
  expect_identical(summary(f, pars = "ab[2]")$par, "ab[2]")
  expect_error(summary(f, pars = "ab[3]"), "`ab` has no element `ab[3]`", fixed = TRUE)
  expect_output(print(summary(f)), "also computed: ab, gap. summary(f, pars = \"ab\")", fixed = TRUE)
  ci <- confint(f, c("gap", "b"))
  expect_identical(rownames(ci), c("b", "gap"))
  expect_equal(unname(ci["gap", ]), quantile(a[, 1] - a[, 2], c(0.025, 0.975), names = FALSE))
  skip_if_not_installed("posterior")
  d <- posterior::as_draws(f, pars = c("b", "ab"))
  expect_identical(posterior::variables(d), c("b", "ab[1]", "ab[2]"))
  expect_identical(as.numeric(d[, 2, "ab[2]"]), unname(ab[21:40, 2]))
  expect_error(posterior::as_draws(f, pars = "zz"), "the draws have no `zz`; they have a, b", fixed = TRUE)
})

test_that("predict(at = ) is the formula of the model at every draw: 2PL, 3PL and graded responses", {
  set.seed(2)
  n <- 30
  d <- jaba_data(Y)
  th <- c(-6, 0.5, 2)
  limits <- \(x) data.frame(theta = th, mean = rowMeans(x), lower = apply(x, 1, quantile, 0.05, names = FALSE), upper = apply(x, 1, quantile, 0.95, names = FALSE))
  at3 <- list(person = 1, item = 3)
  m <- jaba_model({
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 1, dim = J)
    c ~ beta(2, 8, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(p = c[item] + (1 - c[item]) * plogis(a[item] * theta[person] - b[item])) |> manifest()
  })
  D <- cbind(named(matrix(exp(rnorm(3 * n)), n), "a"), named(matrix(rnorm(3 * n), n), "b"), named(matrix(rbeta(3 * n, 2, 8), n), "c"))
  p <- predict(toy_draws(jaba_graph(m, d), D), newdata = at3, at = list(theta = th), level = 0.9)
  low <- D[, "c[3]"]
  by_hand <- sapply(seq_len(n), \(s) low[s] + (1 - low[s]) * plogis(D[s, "a[3]"] * th - D[s, "b[3]"]))
  expect_equal(p, limits(by_hand))
  # Far to the left the band is that of the guessing parameter
  p <- predict(toy_draws(jaba_graph(m, d), D), newdata = at3, at = list(theta = -1e4), level = 0.9)
  expect_equal(c(p$lower, p$upper), quantile(low, c(0.05, 0.95), names = FALSE))
  # 2PL: two items in one call are two curves
  m2 <- jaba_model({
    a ~ lognormal(0, 1, dim = J)
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item]) |> manifest()
  })
  p <- predict(toy_draws(jaba_graph(m2, d), D[, 1:6]), newdata = list(person = c(1, 1), item = c(1, 3)), at = list(theta = th), level = 0.9)
  expect_identical(p$item, rep(c(1, 3), each = 3))
  by_hand <- sapply(seq_len(n), \(s) plogis(D[s, "a[3]"] * th - D[s, "b[3]"]))
  expect_equal(p[4:6, c("theta", "mean", "lower", "upper")], limits(by_hand), ignore_attr = "row.names")
  # Graded responses: the mean of the category number
  m3 <- jaba_model({
    a ~ lognormal(0, 1, dim = J)
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ ordered_logistic(a[item] * theta[person], k[item, ]) |> manifest()
  })
  d3 <- d
  d3$y <- rep(1:3, 4)
  K <- cbind(matrix(rnorm(3 * n, -1), n), matrix(rnorm(3 * n, 3), n))
  colnames(K) <- sprintf("k[%d,%d]", rep(1:3, 2), rep(1:2, each = 3))
  p <- predict(toy_draws(jaba_graph(m3, d3), cbind(D[, 1:3], K)), newdata = at3, at = list(theta = th), level = 0.9)
  by_hand <- sapply(seq_len(n), \(s) 1 + plogis(D[s, "a[3]"] * th - K[s, "k[3,1]"]) + plogis(D[s, "a[3]"] * th - K[s, "k[3,2]"]))
  expect_equal(p, limits(by_hand))
})

test_that("predict(at = ) finds a variable of the person behind a combined index, and checks the classes", {
  d <- jaba_data(Y)
  d$pt <- c(d$person) + d$N * (c(d$item) > 2)
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    u ~ normal(0, 1, dim = 2 * N)
    y ~ bernoulli(logit = theta[person] + u[pt] - b[item]) |> manifest()
  })
  f <- toy_draws(jaba_graph(m, d), cbind(named(matrix(rnorm(30), 10), "b"), named(matrix(rnorm(40), 10), "theta"), named(matrix(rnorm(80), 10), "u")))
  row <- list(person = 1, item = 1, pt = 1)
  expect_error(predict(f, newdata = row, at = list(theta = 0)), "also read `u`, which has its own value for each person", fixed = TRUE)
  expect_equal(predict(f, newdata = row, at = list(theta = 0, u = 0))$mean, mean(plogis(-f$draws[, 1])))
  # The same with two indexes, also when the other variable is held
  m2 <- jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    u ~ normal(0, 1, dim = c(N, 2))
    y ~ bernoulli(logit = theta[person] + u[person, part] - b[item]) |> manifest()
  })
  D <- f$draws
  colnames(D) <- c(colnames(D)[1:7], sprintf("u[%d,%d]", rep(1:4, 2), rep(1:2, each = 4)))
  d$part <- 1 + (c(d$item) > 2)
  f2 <- toy_draws(jaba_graph(m2, d), D)
  row2 <- list(person = 1, item = 1, part = 1)
  expect_error(predict(f2, newdata = row2, at = list(theta = 0)), "also read `u`, which has its own value for each person", fixed = TRUE)
  expect_error(predict(f2, newdata = row2, at = list(u = 0)), "also read `theta`, which has its own value for each person", fixed = TRUE)
  expect_error(predict(f2, at = list(theta = 0)), "newdata = list(person = 1, item = 1, part = 1), at = list(theta = seq(-4, 4, 0.1), u = 0)", fixed = TRUE)
  m <- jaba_model({
    w ~ dirichlet(rep(1, 3))
    p ~ beta(1, 1, dim = c(3, J))
    cls ~ categorical(w, dim = N) |> latent()
    y ~ bernoulli(p = p[cls[person], item]) |> manifest()
  })
  D <- matrix(runif(90), 10, dimnames = list(NULL, sprintf("p[%d,%d]", rep(1:3, 3), rep(1:3, each = 3))))
  f <- toy_draws(jaba_graph(m, jaba_data(Y)), D)
  row <- list(person = 1, item = 2)
  expect_equal(predict(f, newdata = row, at = list(cls = 1:3))$mean, unname(colMeans(D[, 4:6])))
  for (k in c(0, 1.5, 4)) {
    expect_error(predict(f, newdata = row, at = list(cls = c(1, k))), sprintf("`cls` has the classes 1 to 3, and `at` has the value %s", k), fixed = TRUE)
  }
  expect_error(predict(f, at = list(cls = 1)), "predict(f, newdata = list(person = 1, item = 1), at = list(cls = 1:3))", fixed = TRUE)
})

test_that("predict(at = ) stops when something is missing or ignored", {
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    z ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] + z[person] - b[item]) |> manifest()
  })
  f <- toy_draws(jaba_graph(m, jaba_data(Y)), named(matrix(rnorm(30), 10), "b"))
  row <- list(person = 1, item = 1)
  expect_error(predict(f, newdata = row, at = list(theta = 0)), "the answers also read `z`, which has its own value for each person. Give its value in `at` too", fixed = TRUE)
  expect_equal(predict(f, newdata = row, at = list(theta = 1:2, z = 0))$mean, c(mean(plogis(1 - f$draws[, 1])), mean(plogis(2 - f$draws[, 1]))))
  expect_error(predict(f, at = list(theta = 0, z = 0)), "`at` needs `newdata`")
  expect_error(predict(f, newdata = row, at = list(teta = 0)), "`at` has `teta`, which is not an unknown of the model")
  expect_error(predict(f, newdata = row, at = list(theta = 1:3, z = 1:2)), "expand.grid")
  expect_error(predict(f, newdata = row, at = 1), "must be a named list of numbers")
  expect_error(predict(f, newdata = row, type = "b", at = list(theta = 1, z = 0)), "leave `type` out")
  expect_error(predict(f, newdata = row, level = 0.9), "`level` is for a curve")
})
