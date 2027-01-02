# The ability theta is measured by the responses y, and the response time t has a quantile regression
qd <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120), t = seq(-1, 1, length.out = 120), x = rep(1:3, 40)), as.list(expand.grid(person = 1:30, item = 1:4)))
q_says <- function(model, ...) {
  g <- integrate_out(jaba_graph(model, qd), ...)
  out <- "runs"
  tryCatch(withCallingHandlers(suppressMessages(graph_check_quantile(g)), warning = \(w) {
    out <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  }), error = \(e) out <<- conditionMessage(e))
  out
}
irt <- quote({
  b ~ normal(0, 3, dim = J)
  l ~ normal(0, 3, dim = J)
  r ~ normal(0, 1)
  s ~ half_normal(1)
  sz ~ half_normal(1)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
with_lines <- function(...) {
  e <- as.call(c(as.list(irt), as.list(substitute(list(...)))[-1L]))
  used <- all.vars(as.call(as.list(e)[-(2:7)]))
  keep <- vapply(as.list(e)[-1L], \(x) as.character(x[[2L]])[1L] %in% c("theta", "y", "b") || as.character(x[[2L]])[1L] %in% c(used, "t"), NA)
  eval(call("jaba_model", as.call(c(as.name("{"), as.list(e)[-1L][keep]))))
}

test_that("an ability measured by other outcomes is stopped at quantiles other than .5", {
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * theta[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta), "The slope of `theta` in `t` is biased at quantile 0.9, because `theta` is measured by other outcomes", fixed = TRUE)
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * theta[person], s, .5, observed = TRUE))
  expect_identical(q_says(m, theta), "runs")
  # Reading it through <- also counts
  m <- with_lines(eta <- r * theta[person], t ~ asymmetric_laplace(l[item] + eta, s, .9, observed = TRUE))
  expect_match(q_says(m, theta), "measured by other outcomes", fixed = TRUE)
  # The ability is not read
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * x, s, .9, observed = TRUE))
  expect_identical(q_says(m, theta), "runs")
})

test_that("a person effect with an estimated SD takes up the misfit, and gives a warning", {
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "`t` is modelled at quantile 0.9 with the person effect `z`", fixed = TRUE)
  m <- with_lines(z ~ normal(0, .3, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "the person effect `z` does not take up the misfit", fixed = TRUE)
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] + x * z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "does not take up the misfit", fixed = TRUE)
  # With the ability written in the distribution of the speed, it is the same model
  m <- with_lines(z ~ normal(r * theta, sz, dim = N), t ~ asymmetric_laplace(l[item] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "is modelled at quantile 0.9 with the person effect `z`", fixed = TRUE)
})

test_that("coefficients that differ by item are stopped", {
  m <- with_lines(rho ~ normal(0, 1, dim = J), z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + rho[item] * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "The slopes of `theta` in `t` differ too much between items", fixed = TRUE)
  m <- with_lines(la ~ normal(0, 1, dim = J), z ~ normal(0, 1, dim = N), t ~ asymmetric_laplace(l[item] + la[item] * z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "The coefficients of `z` in `t` are biased", fixed = TRUE)
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "is modelled at quantile 0.9", fixed = TRUE)
})

test_that("a density written by hand is said not to be checked", {
  d <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120)), as.list(expand.grid(person = 1:30, item = 1:4)))
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ loglik(y * (theta[person] - b[item]) - log(1 + exp(theta[person] - b[item])), observed = TRUE)
  })
  g <- jaba_graph(m, d)
  expect_warning(graph_check_quantile(g |> integrate_out(theta)), "written by hand with loglik(). It was not checked.\n  If it is an asymmetric", fixed = TRUE)
})

test_that("the way out names the person effect, also when nothing was integrated out", {
  d <- list(N = 20, I = 4, person = rep(1:20, 4), item = rep(1:4, each = 20), y = rep(0:1, 40), lt = sin(1:80))
  try_ <- function(line, more = quote(sb <- 1), out = character()) {
    # Variables that are not used would be taken as predictions, so only the used ones are kept
    body <- bquote({
      theta ~ normal(0, 1, dim = N)
      sz ~ half_normal(1)
      zeta ~ normal(0, sz, dim = N)
      b ~ normal(0, 2, dim = I)
      rho ~ normal(0, 1, dim = I)
      la ~ normal(1, .5, dim = I)
      r ~ normal(0, 1)
      .(more)
      be ~ normal(0, sb, dim = I)
      s ~ half_normal(1)
      y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
      lt ~ asymmetric_laplace(.(line), s, p = .9, observed = TRUE)
    })
    unused <- setdiff(c("rho", "la", "r", "zeta", "sz"), c(all.vars(line), if ("zeta" %in% all.vars(line)) "sz"))
    body <- Filter(\(e) !is.call(e) || !deparse1(e[[2]]) %in% unused, as.list(body))
    g <- jaba_graph(eval(call("jaba_model", as.call(body))), d)
    out <- setdiff(out, unused)
    if (length(out) > 0L) g <- eval(as.call(c(quote(integrate_out), quote(g), lapply(out, as.name))))
    graph_check_quantile(g)
  }
  for (out in list(character(), c("theta", "zeta"))) {
    expect_error(try_(quote(be[item] + la[item] * zeta[person]), out = out), "The coefficients of `zeta` in `lt` are biased.*fixed number in front of `zeta` and estimate its SD")
    expect_error(try_(quote(be[item] + rho[item] * theta[person] - zeta[person]), out = out),
      "The slopes of `theta` in `lt` differ too much between items at quantile 0.9.*use one slope for all items")
    expect_warning(try_(quote(be[item] + r * theta[person] - zeta[person]), out = out), "with the person effect `zeta`", fixed = TRUE)
    # An item effect whose standard deviation is estimated cannot replace the person variable either
    expect_error(try_(quote(be[item] + r * theta[person]), quote(sb ~ half_normal(1)), out), "because `theta` is measured by other outcomes", fixed = TRUE)
  }
})

test_that("the warning names the person effect, not an item parameter, when nothing is integrated out", {
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    st ~ half_normal(1)
    tau ~ normal(0, st, dim = N)
    s ~ half_normal(1)
    t ~ asymmetric_laplace(b[item] + tau[person], s, p = .9, observed = TRUE)
  })
  expect_warning(graph_check_quantile(jaba_graph(m, qd)), "with the person effect `tau`", fixed = TRUE)
})
