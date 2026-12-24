# 切點式子是不是遞增；ifelse() 沒走到的分支

cut_data <- list(y = c(1L, 2L, 3L, 2L), person = c(1L, 1L, 2L, 2L), item = c(1L, 2L, 1L, 2L), N = 2L, J = 2L,
  w = c(1, 2), ww = c(-1, 2), dc = rbind(c(0, 1), c(1, 2)), db = rbind(c(0, 1), c(2, 1)), g = c(0, 1, 1, 0), zz = 1)

cut_try <- function(cp, ...) {
  m <- eval(call("jaba_model", bquote({
    k ~ normal(0, 5, dim = c(J, 2)) |> ordered()
    kk ~ normal(0, 1, dim = 2)
    u ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, 1, dim = N)
    al ~ lognormal(0, 1, dim = N)
    dd ~ normal(0, 1, dim = J)
    lo ~ normal(0, 1, lower = 0, dim = J)
    un ~ uniform(0, 3, dim = J)
    sc <- exp(dd)
    zz ~ normal(sum(theta) + sum(al) + sum(lo) + sum(un) + sum(kk) + sum(u[1, ]) + sum(k[1, ]) + sum(sc), 1, observed = TRUE)
    y ~ ordered_logistic(0, .(cp), observed = TRUE)
  })))
  dsl_translate(m, cut_data, ...)
}

test_that("cutpoints that increase are accepted", {
  for (cp in expression(k[item, ], k[item, ] - theta[person], k[item, ] - dd[item] * al[person], k[item, ] * al[person],
    k[item, ] * w[person], k[item, ] / lo[item], k[item, ] * un[item], k[item, ] * sc[item], k[item, ] * (1 + al[person]),
    k[item, ] * exp(theta[person]), theta[person] + al[person] * k[item, ] - 1, exp(k[item, ]),
    ifelse(g == 1, k[item, ], k[item, ] + theta[person]), k[item, 1:2], k[item, ] + dc[item, ], dc[item, ] + theta[person],
    k[item, ] * ifelse(g == 1, al[person], 2), k[item, ] + g)) {
    expect_no_error(cut_try(cp))
  }
})

test_that("cutpoints that may not increase stop, and the message names the cause and the way out", {
  hint <- "strict = FALSE in dsl_translate\\(\\) or cond_model\\(\\)"
  cases <- list(
    list(quote(k[item, ] * dd[item]), "only if `dd\\[item\\]` is positive.*`dd` a prior on positive values"),
    list(quote(k[item, ] * ww[person]), "only if `ww\\[person\\]` is positive.*`ww` positive values"),
    list(quote(theta[person] - k[item, ]), "decrease"),
    list(quote(k[item, 2:1]), "decrease"),
    list(quote(k[item, ] - dc[item, ]), "cannot see that cutpoints"),
    list(quote(u[item, ] + 0), "must be constrained with `\\|> ordered\\(\\)`: write `u ~ normal\\(...\\) \\|> ordered\\(\\)`"),
    list(quote(k[item, ] + u[item, ]), "write `u ~"),
    list(quote(kk + theta[person]), "write `kk ~"),
    list(quote(db[item, ] + theta[person]), "values of `db` in `data` do not increase"),
    list(quote(k[, item]), "slices axis 1, but `k` is ordered along axis 2"),
    list(quote(pmin(k[item, ], 3)), "cannot see that cutpoints"),
    list(quote(log(k[item, ])), "cannot see that cutpoints")
  )
  for (x in cases) {
    expect_error(cut_try(x[[1]]), x[[2]], label = deparse1(x[[1]]))
    expect_error(cut_try(x[[1]]), hint, label = deparse1(x[[1]]))
  }
  expect_no_error(cut_try(quote(k[item, ] * dd[item]), strict = FALSE))
})

test_that("the joint density of shifted cutpoints is the hand density", {
  m <- jaba_model({
    k ~ normal(0, 5, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(0, k[item, ] - theta[person], observed = TRUE)
  })
  d <- cut_data[c("y", "person", "item", "N", "J")]
  tr <- dsl_translate(m, d)
  ir <- ir_compile(tr$code, utils::modifyList(d, tr$constants %||% list()))
  v <- list(k = rbind(c(-1, 0.5), c(0, 2)), theta = c(0.3, -0.7))
  p <- cbind(0, stats::plogis(v$k[d$item, ] - v$theta[d$person]), 1)
  hand <- sum(log(p[cbind(1:4, d$y + 1)] - p[cbind(1:4, d$y)])) + sum(stats::dnorm(v$k, 0, 5, log = TRUE)) +
    sum(stats::dnorm(v$theta, log = TRUE))
  expect_equal(ir_logjoint(ir, v), hand, tolerance = 1e-10)
})

test_that("the branch of ifelse() that is not taken does not enter the density", {
  d <- list(y = c(1L, 2L, 3L, 2L), n0 = c(0, 1, 2, 0))
  m <- jaba_model({
    t1 ~ normal(0, 2, dim = 2)
    y ~ partial_credit(0.3, ifelse(n0 > 0, t1 / n0, 0), observed = TRUE)
  })
  m2 <- jaba_model({
    t1 ~ normal(0, 2, dim = 2)
    y ~ partial_credit(0.3, ifelse(n0 > 0, t1 * log(n0), 0), observed = TRUE)
  })
  t1 <- c(0.4, -0.6)
  hand <- function(k) {
    S <- cbind(0, 0.3 - k[, 1], 0.6 - k[, 1] - k[, 2])
    sum(S[cbind(1:4, d$y)] - log(rowSums(exp(S)))) + sum(stats::dnorm(t1, 0, 2, log = TRUE))
  }
  k1 <- outer(1 / d$n0, t1)
  k2 <- outer(log(d$n0), t1)
  k1[d$n0 == 0, ] <- k2[d$n0 == 0, ] <- 0
  for (x in list(list(m, k1), list(m2, k2))) {
    tr <- dsl_translate(x[[1]], d)
    ir <- ir_compile(tr$code, utils::modifyList(d, tr$constants %||% list()))
    expect_equal(ir_logjoint(ir, list(t1 = t1)), hand(x[[2]]), tolerance = 1e-10)
  }
})

test_that("default starting values lie inside the bounds of their own row", {
  d <- list(y = c(0.1, 0.2, 0.3), lo = c(-3, 1, 4), hi = c(-2, 2, 9), J = 3L)
  m <- jaba_model({
    b ~ normal(0, 1, lower = lo, upper = hi, dim = J)
    y ~ normal(b, 1, observed = TRUE)
  })
  tr <- dsl_translate(m, d)
  ir <- ir_fill_inits(ir_compile(tr$code, utils::modifyList(d, tr$constants %||% list())))
  b <- as.vector(ir$values$b)
  expect_true(all(b > d$lo & b < d$hi))
})
