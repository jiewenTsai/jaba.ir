# Front end: statements are computed row by row; forms that would change the meaning must stop or be computed correctly.
# The reference values are all written by hand
lj <- function(m, d, values, ...) {
  tr <- dsl_translate(m, d, ...)
  dat <- utils::modifyList(d, tr$data)
  ir_logjoint(ir_compile(tr$code, c(dat, tr$constants)), values)
}
set.seed(11)
d8 <- list(x = round(rnorm(8), 2), y = round(rnorm(8), 2), g = rep(1:2, 4), n = 8L)

test_that("functions that need the whole vector stop when they get model unknowns", {
  bad <- c("cumsum(e)", "cumprod(e)", "rev(e)", "sort(e)", "rank(e)", "order(e)", "length(e)", "crossprod(e)",
    "which.max(e)", "scale(e)", "diff(e)", "range(e)", "var(e)", "softmax(e)", "outer(e, e)", "b * cumsum(e)")
  for (f in bad) {
    m <- eval(substitute(jaba_model({
      b ~ normal(0, 1)
      e <- b * x
      y ~ normal(F, 1, observed = TRUE)
    }), list(F = str2lang(f))))
    expect_error(dsl_translate(m, d8), "whole vector|not available", info = f)
  }
  # The same when the function is hidden in an index, a mixture component or a truncation bound
  expect_error(dsl_translate(jaba_model({
    b ~ normal(0, 1, dim = 2)
    y ~ mixture(0.5, normal(rev(b[g]), 1), normal(0, 1), observed = TRUE)
  }), d8), "rev\\(\\)")
  expect_error(dsl_translate(jaba_model({
    b ~ normal(0, 1)
    y ~ normal(foo(b * x), 1, observed = TRUE)
  }), d8), "not a known function")
})

test_that("the same functions of data only are evaluated once on the full data", {
  m <- jaba_model({
    b ~ normal(0, 1)
    th ~ normal(0, 1, dim = 2)
    y ~ normal(b * cumsum(x) + th[rev(g)] + mean(x) + length(y) / 10 + 0.1 * (1:n), 1, observed = TRUE)
  })
  th <- c(0.3, -0.4)
  mu <- 0.7 * cumsum(d8$x) + th[rev(d8$g)] + mean(d8$x) + 0.8 + 0.1 * (1:8)
  expect_equal(lj(m, d8, list(b = 0.7, th = th)),
    dnorm(0.7, log = TRUE) + sum(dnorm(th, log = TRUE)) + sum(dnorm(d8$y, mu, 1, log = TRUE)))
  # Labels cannot be computed with
  m2 <- jaba_model({
    th ~ normal(0, 1, dim = 2)
    y ~ normal(th[rev(f)], 1, observed = TRUE)
  })
  expect_error(dsl_translate(m2, c(d8, list(f = factor(rep(c("a", "b"), 4))))), "compute it before the model")
})

test_that("functions of the user keep working; the ones that mix rows stop", {
  myf <- function(z) z / (1 + abs(z))
  shift <- function(z) z - mean(z)
  m <- jaba_model({
    b ~ normal(0, 1)
    y ~ normal(myf(b * x), 1, observed = TRUE)
  })
  expect_match(paste(deparse(dsl_translate(m, d8)$code), collapse = ""), "myf(b * x[i])", fixed = TRUE)
  expect_error(dsl_translate(jaba_model({
    b ~ normal(0, 1)
    y ~ normal(shift(b * x), 1, observed = TRUE)
  }), d8), "element by element")
  old <- options(jaba.graph.custom_funs = list(regf = function(a, k) a^2 + k, scalar_only = function(a) if (a > 0) a else 0))
  on.exit(options(old))
  m3 <- jaba_model({
    b ~ normal(0, 1)
    y ~ normal(regf(b * x, 2) + scalar_only(b), 1, observed = TRUE)
  })
  expect_equal(lj(m3, d8, list(b = 0.7)),
    dnorm(0.7, log = TRUE) + sum(dnorm(d8$y, (0.7 * d8$x)^2 + 2 + 0.7, 1, log = TRUE)))
})

test_that("link functions with extra arguments are computed as R defines them", {
  p01 <- list(x = c(0.2, 0.5, 0.9), y = c(0.1, -0.3, 0.8))
  b <- 0.6
  forms <- c("pnorm(x, b, 2)", "pnorm(x, sd = 2)", "pnorm(x, mean = b, lower.tail = FALSE)", "plogis(x, b, 2)",
    "plogis(b * x, lower.tail = FALSE)", "qnorm(x, b, 2)", "qnorm(x, sd = b + 1, lower.tail = FALSE)", "qlogis(x, b, 2)",
    "qlogis(x, lower.tail = FALSE)", "log(x, 2)", "log(x, base = b + 1)", "pnorm(q = x, b - 1, 2 + b)", "log10(x)")
  for (f in forms) {
    m <- eval(substitute(jaba_model({
      b ~ normal(0, 1)
      y ~ normal(F + 0 * b, 1, observed = TRUE)
    }), list(F = str2lang(f))))
    want <- dnorm(b, log = TRUE) + sum(dnorm(p01$y, eval(str2lang(f), list(x = p01$x, b = b)), 1, log = TRUE))
    expect_equal(lj(m, p01, list(b = b)), want, info = f)
  }
  # Those in truncation bounds must be rewritten too
  mt <- jaba_model({
    b ~ normal(0, 1)
    y ~ normal(b, 1, lower = -pnorm(x, 1, 2) - 1, observed = TRUE)
  })
  lo <- -pnorm(p01$x, 1, 2) - 1
  expect_equal(lj(mt, p01, list(b = b)), dnorm(b, log = TRUE) +
    sum(dnorm(p01$y, b, 1, log = TRUE) - pnorm(lo, b, 1, lower.tail = FALSE, log.p = TRUE)))
  bad <- c("pnorm(x, log.p = TRUE)" = "write log\\(pnorm", "pnorm(x, b, lower.tail = b)" = "TRUE or FALSE",
    "exp(x, 2)" = "one argument", "pnorm(x, 1, 2, TRUE, FALSE, 3)" = "takes the arguments", "log(x, bas = 2)" = "takes the arguments")
  for (f in names(bad)) {
    m <- eval(substitute(jaba_model({
      b ~ normal(0, 1)
      y ~ normal(b * F, 1, observed = TRUE)
    }), list(F = str2lang(f))))
    expect_error(dsl_translate(m, p01), bad[[f]], info = f)
  }
})

test_that("a range where a row needs one value stops; ranges in reducers and vector arguments work", {
  for (f in c("b * x[1:n]", "b[1:2]", "th[g[1:n]]", "exp(x[2:n])")) {
    m <- eval(substitute(jaba_model({
      b ~ normal(0, 1, dim = 2)
      th ~ normal(0, 1, dim = 2)
      y ~ normal(F + th[g] * b[g], 1, observed = TRUE)
    }), list(F = str2lang(f))))
    expect_error(dsl_translate(m, d8), "gives several values where every row needs one", info = f)
  }
  X <- matrix(round(rnorm(24), 2), 8)
  d <- c(d8, list(X = X, row = 1:8))
  m <- jaba_model({
    b ~ normal(0, 1, dim = 3)
    y ~ normal(inprod(X[row, 1:2], b[1:2]) + sum(b[2:3]), 1, observed = TRUE)
  })
  b <- c(0.4, -0.2, 0.9)
  mu <- drop(X[, 1:2] %*% b[1:2]) + sum(b[2:3])
  expect_equal(lj(m, d, list(b = b)), sum(dnorm(b, log = TRUE)) + sum(dnorm(d$y, mu, 1, log = TRUE)))
})

test_that("a vector whose length is both the rows and the categories must be indexed", {
  # Three rows, three categories: kk are the scores of the categories, u is one value per row; the two readings differ, and
  # it must not guess
  d <- list(y = c(1L, 3L, 2L), kk = c(0, 1, 2), row = 1:3)
  mk <- function(e) eval(substitute(jaba_model({
    a0 ~ normal(0, 1)
    u ~ normal(0, 1, dim = 3)
    y ~ categorical(logit = E, observed = TRUE)
  }), list(E = str2lang(e))))
  expect_error(dsl_translate(mk("a0 + kk * u"), d), "one value per row or one value per category")
  a0 <- 0.3
  u <- c(-0.5, 0.8, 1.1)
  lc <- function(z, y) z[y] - log(sum(exp(z)))
  prior <- dnorm(a0, log = TRUE) + sum(dnorm(u, log = TRUE))
  # kk by category, u by row
  want1 <- prior + sum(vapply(1:3, \(i) lc(a0 + d$kk * u[i], d$y[i]), 1))
  expect_equal(lj(mk("a0 + kk[1:3] * u[row]"), d, list(a0 = a0, u = u)), want1)
  # kk by row, u by category
  want2 <- prior + sum(vapply(1:3, \(i) lc(a0 + d$kk[i] * u, d$y[i]), 1))
  expect_equal(lj(mk("a0 + kk[row] * u[1:3]"), d, list(a0 = a0, u = u)), want2)
  # No ambiguity when the number of rows is different
  d4 <- list(y = c(1L, 3L, 2L, 2L), kk = c(0, 1, 2), row = 1:4, w = c(1, 2, 0, -1))
  want3 <- prior + sum(vapply(1:4, \(i) lc(a0 + d4$kk * d4$w[i] + u, d4$y[i]), 1))
  expect_equal(lj(mk("a0 + kk * w + u"), d4, list(a0 = a0, u = u)), want3)
  # Mixture weights with two rows and two components
  m2 <- jaba_model({
    m1 ~ normal(0, 1)
    y ~ mixture(w, normal(m1, 1), normal(3, 1), observed = TRUE)
  })
  d2 <- list(y = c(0.2, 2.5), w = c(0.3, 0.7), row = 1:2)
  expect_error(dsl_translate(m2, d2), "one weight per component")
  m2b <- jaba_model({
    m1 ~ normal(0, 1)
    y ~ mixture(w[1:2], normal(m1, 1), normal(3, 1), observed = TRUE)
  })
  expect_equal(lj(m2b, d2, list(m1 = 0.1)), dnorm(0.1, log = TRUE) +
    sum(log(0.3 * dnorm(d2$y, 0.1) + 0.7 * dnorm(d2$y, 3))))
})

test_that("a sum over categories inside a vector argument is a sum, also when rows equal categories", {
  d <- list(y = c(1L, 3L, 2L))
  m <- jaba_model({
    v ~ normal(0, 1, dim = 3)
    y ~ categorical(p = exp(v) / sum(exp(v)), observed = TRUE)
  })
  v <- c(0.2, -0.3, 0.5)
  p <- exp(v) / sum(exp(v))
  expect_equal(lj(m, d, list(v = v)), sum(dnorm(v, log = TRUE)) + sum(log(p[d$y])))
})

test_that("axis names are checked in one-dimensional statements", {
  coords <- list(person = 1:3, item = c("a", "b", "c"))
  m <- jaba_model({
    d ~ normal(0, 1, dim = "item")
    th ~ normal(d, 1, dim = "person")
    y ~ normal(th[p], 1, observed = TRUE)
  })
  dat <- list(y = c(0.1, 0.2, 0.3), p = 1:3, k = c(2L, 1L, 3L))
  expect_error(dsl_translate(m, dat, coords = coords), "axis `item`|over `item`|the axis `item`")
  m2 <- jaba_model({
    d ~ normal(0, 1, dim = "item")
    e ~ normal(0, 1, dim = "person")
    mu <- d + e
    y ~ normal(mu, 1, observed = TRUE)
  })
  expect_error(dsl_translate(m2, dat, coords = coords), "runs over")
  m3 <- jaba_model({
    d ~ normal(0, 1, dim = "item")
    th ~ normal(d[k], 1, dim = "person")
    y ~ normal(th, 1, observed = TRUE)
  })
  v <- list(d = c(0.1, 0.4, -0.2), th = c(1, 0, 0.5))
  expect_equal(lj(m3, dat, v, coords = coords), sum(dnorm(v$d, log = TRUE)) + sum(dnorm(v$th, v$d[dat$k], 1, log = TRUE)) +
    sum(dnorm(dat$y, v$th, 1, log = TRUE)))
})

test_that("a sum over the rows is not taken for one value per row", {
  set.seed(5)
  d <- list(y = rnorm(6), x = rnorm(6), p = c(1L, 2L, 2L, 1L, 2L, 1L), r = 1:6, X = matrix(rnorm(12), 6), S = matrix(rnorm(36), 6),
    w = c(0.5, 2, 1))
  mk <- function(e, prior = "a ~ normal(0, 1, dim = 2)", more = "") {
    eval(parse(text = sprintf("jaba_model({%s; %s; y ~ normal(%s, 1, observed = TRUE)})", prior, more, e)))
  }
  a <- c(0.4, -0.9)
  pr <- sum(dnorm(a, log = TRUE))
  # Before, sum(a[p]) became a[p[i]] in every row, and sum(X %*% a) became X %*% a
  for (e in c("sum(a[p])", "a[p] - mean(a[p])", "max(a[p])", "prod(a[p], 2)", "sum(a[p] * x)", "sum(X %*% a)", "mean(X %*% a + x)",
    "sum(inprod(X[r, ], a))")) {
    expect_error(dsl_translate(mk(e), d), "give it a name first", info = e)
  }
  expect_error(dsl_translate(mk("s", more = "s <- sum(a[p])"), d), "give it a name first")
  # It is computed correctly when it gets a name first
  expect_equal(lj(mk("v - mean(v)", more = "v <- a[p]"), d, list(a = a)), pr + sum(dnorm(d$y, a[d$p] - mean(a[d$p]), 1, log = TRUE)))
  expect_equal(lj(mk("sum(v)", more = "v <- X %*% a"), d, list(a = a)), pr + sum(dnorm(d$y, sum(d$X %*% a), 1, log = TRUE)))
  # The slice that belongs to each row, times the number of that row
  expect_equal(lj(mk("sum(X[r, ] * a[p])"), d, list(a = a)), pr + sum(dnorm(d$y, rowSums(d$X) * a[d$p], 1, log = TRUE)))
  expect_equal(lj(mk("sum(a[p] * w)"), d, list(a = a)), pr + sum(dnorm(d$y, a[d$p] * 3.5, 1, log = TRUE)))

  # With different lengths it must not recycle
  for (e in c("inprod(X[r, ], w)", "sum(X[r, ] * x)", "X %*% w", "inprod(x, w)", "sum(x * w)", "inprod(X[r, ], 2)")) {
    expect_error(dsl_translate(mk(e, "a ~ normal(0, 1)", "k <- a * 2"), d), "length", info = e)
  }
  expect_error(dsl_translate(mk("S %*% (S %*% u)", "u ~ normal(0, 1, dim = 6)"), d), "give it a name first|length")
  expect_error(dsl_translate(mk("mean(a, x)"), d), "one argument")
  # The message uses the user's own form
  expect_error(dsl_translate(mk("sum(X %*% a)"), d), "v <- X %*% a", fixed = TRUE)
})

test_that("a sum in a statement with two axes is the sum of the whole vector", {
  M <- matrix(c(0.1, 0.5, -0.3, 1, 0.2, 0), 3)
  d <- list(z = c(1, 2, 4), y = c(0.1, -0.2), r = c(1L, 3L), k = c(2L, 1L))
  # sum(a) used to become a[j], and sum(z) became z[i]
  m <- jaba_model({
    a ~ normal(0, 1, dim = 2)
    m ~ normal(sum(a) + 0.1 * sum(z) + a, 1, dim = c(3, 2))
    y ~ normal(m[r, k], 1, observed = TRUE)
  })
  a <- c(0.4, -0.9)
  mu <- -0.5 + 0.7 + matrix(a, 3, 2, byrow = TRUE)
  expect_equal(lj(m, d, list(a = a, m = M)), sum(dnorm(a, log = TRUE)) + sum(dnorm(M, mu, 1, log = TRUE)) +
    sum(dnorm(d$y, M[cbind(d$r, d$k)], 1, log = TRUE)))
})

test_that("functions of the stats package work on data", {
  m <- jaba_model({
    b ~ normal(0, 1)
    y ~ normal(b * (x - median(x)) / sd(x), 1, observed = TRUE)
  })
  expect_equal(lj(m, d8, list(b = 0.4)), dnorm(0.4, log = TRUE) +
    sum(dnorm(d8$y, 0.4 * (d8$x - median(d8$x)) / sd(d8$x), 1, log = TRUE)))
  expect_error(dsl_translate(jaba_model({
    b ~ normal(0, 1)
    y ~ normal(b * rnorm(8), 1, observed = TRUE)
  }), d8), "draws random numbers")
})

test_that("dim of an observed variable is checked and names its axis", {
  d <- list(y = c(0.1, 0.2, 0.3))
  mk <- function(dim) eval(substitute(jaba_model({
    a ~ normal(0, 1, dim = c(item = 3))
    y ~ normal(a, 1, dim = D, observed = TRUE)
  }), list(D = dim)))
  a <- c(0.5, 0, 1)
  val <- sum(dnorm(a, log = TRUE)) + sum(dnorm(d$y, a, 1, log = TRUE))
  expect_equal(lj(mk(3), d, list(a = a)), val)
  expect_equal(lj(mk(quote(c(item = 3))), d, list(a = a)), val)
  expect_error(dsl_translate(mk(4), d), "`y` has length 3 in `data`, but `dim` says 4")
  expect_error(dsl_translate(mk(quote(c(person = 3))), d), "`a` runs over the axis `item` but `y` runs over `person`")
})

test_that("indices are checked against the variable, with names", {
  mk <- function(p) {
    m <- jaba_model({
      theta ~ normal(0, 1, dim = 3)
      y ~ normal(theta[p], 1, observed = TRUE)
    })
    dsl_translate(m, list(p = p, y = c(0, 0, 0)))
  }
  expect_error(mk(c(1, NA, 2)), "`p` of `theta` in `y` has missing values")
  expect_error(mk(c(1L, 0L, 3L)), "`p` of `theta` in `y` is 0, but elements are numbered from 1")
  expect_error(mk(c(1, 2.5, 3)), "not a whole number")
  expect_error(mk(c(1L, 2L, 4L)), "is 4, but `theta` has only 3 elements")
  expect_error(mk(c(-1L, 2L, 3L)), "is -1")
  expect_no_error(mk(c(3L, 1L, 3L)))
})

test_that("ifelse() between two vectors in a vector argument works element by element", {
  d <- list(y = c(1L, 3L, 2L, 3L, 2L, 1L), g = rep(1:2, 3), z = c(0.2, -0.4, 1, 0.3, -1.2, 0.5), n = 6L, D = 2L,
    v1 = c(0.5, 1.5), v2 = c(-1, 0.7))
  d$Y <- cbind(d$z, rev(d$z))
  pcm <- function(eta, st) {
    z <- cbind(0, eta - st[, 1], 2 * eta - st[, 1] - st[, 2])
    sum(z[cbind(1:6, d$y)] - log(rowSums(exp(z))))
  }
  v <- list(t1 = c(-0.3, 0.8), t2 = c(0.4, -1.1))
  st <- rbind(v$t1, v$t2)[d$g, ]
  prior <- sum(dnorm(unlist(v), 0, 2, log = TRUE))
  for (e in c("ifelse(g == 1, t1, t2)", "ifelse(g == 2, t2, t1)", "ifelse(no = t2, yes = t1, test = g == 1)",
    "ifelse(g - 2, t1, t2)", "ifelse(3 * (g - 1), t2, t1)", "ifelse(!(g == 2), t1, t2)")) {
    m <- eval(substitute(jaba_model({
      t1 ~ normal(0, 2, dim = D)
      t2 ~ normal(0, 2, dim = D)
      y ~ partial_credit(z, S, observed = TRUE)
    }), list(S = str2lang(e))))
    expect_equal(lj(m, d, v), prior + pcm(d$z, st), info = e)
  }
  # One side is a number; nested
  m <- jaba_model({
    t1 ~ normal(0, 2, dim = D)
    t2 ~ normal(0, 2, dim = D)
    y ~ partial_credit(z, ifelse(g == 1, t1, ifelse(z > 0, t2, 0)), observed = TRUE)
  })
  st0 <- st
  st0[d$g == 2 & d$z <= 0, ] <- 0
  expect_equal(lj(m, d, v), prior + pcm(d$z, st0))
  # Mean vector
  m <- jaba_model({
    t1 ~ normal(0, 2, dim = D)
    t2 ~ normal(0, 2, dim = D)
    Y ~ multi_normal(ifelse(g == 1, t1, t2), cov = diag(2), observed = TRUE)
  })
  expect_equal(lj(m, d, v), prior + sum(dnorm(d$Y, st, 1, log = TRUE)))
  # Both vectors are data: they must not be computed once on the full data (the length would then be the number of rows)
  m <- jaba_model({
    b ~ normal(0, 1)
    y ~ partial_credit(b, ifelse(g == 1, v1, v2), observed = TRUE)
  })
  expect_equal(lj(m, d, list(b = 0.3)), dnorm(0.3, log = TRUE) + pcm(rep(0.3, 6), rbind(d$v1, d$v2)[d$g, ]))
  m <- jaba_model({
    b ~ normal(0, 1)
    y ~ partial_credit(b, z * v1, observed = TRUE)
  })
  expect_equal(lj(m, d, list(b = 0.3)), dnorm(0.3, log = TRUE) + pcm(rep(0.3, 6), outer(d$z, d$v1)))
})

test_that("max() of two vectors in a vector argument stops and names pmax()", {
  d <- list(Y = matrix(c(0.2, 1, -1, 0.4, 0.9, -0.6), 3), D = 2L)
  m <- function(e) eval(substitute(jaba_model({
    t1 ~ normal(0, 2, dim = D)
    t2 ~ normal(0, 2, dim = D)
    Y ~ multi_normal(E, cov = diag(2), observed = TRUE)
  }), list(E = str2lang(e))))
  expect_error(dsl_translate(m("max(t1, t2)"), d), "one number per element. Write pmax")
  expect_error(dsl_translate(m("min(t1, 0) + 1"), d), "Write pmin")
  v <- list(t1 = c(-0.3, 0.8), t2 = c(0.4, -1.1))
  hand <- sum(dnorm(unlist(v), 0, 2, log = TRUE)) + sum(dnorm(d$Y, rep(pmax(v$t1, v$t2), each = 3), 1, log = TRUE))
  expect_equal(lj(m("pmax(t1, t2)"), d, v), hand)
  # Only one vector: the maximum of the whole vector
  hand <- sum(dnorm(unlist(v), 0, 2, log = TRUE)) + sum(dnorm(d$Y, rep(v$t2 - max(v$t1), each = 3), 1, log = TRUE))
  expect_equal(lj(m("t2 - max(t1)"), d, v), hand)
})

test_that("stukel() is increasing and logistic at 0 for every sign of its parameters", {
  f <- jaba.graph:::ir_builtin_funs$stukel
  x <- seq(-3, 3, 0.05)
  expect_equal(f(x, 0, 0), plogis(x))
  for (a in c(-0.5, 0.3)) for (b in c(-0.5, 0.3)) {
    expect_true(all(diff(f(x, a, b)) > 0))
    expect_equal(f(x, a, b), 1 - f(-x, b, a))
  }
  expect_equal(f(1, -0.5, 0), plogis(2 * log(1.5)))
})

test_that("an unknown distribution names the one that was meant", {
  says <- function(e) tryCatch(eval(bquote(jaba_graph(jaba_model({y ~ .(e) |> manifest()}), list(y = 1:3)))), error = conditionMessage)
  expect_match(says(quote(dnorm(0, 1))), "Did you mean `normal`?", fixed = TRUE)
  expect_match(says(quote(norml(0, 1))), "Did you mean `normal`?", fixed = TRUE)
  expect_match(says(quote(half_cauchy(0, 1))), "`half_t(1, scale)`", fixed = TRUE)
  expect_match(says(quote(foo(1))), "They are: normal", fixed = TRUE)
})
