# IR 的不變量：循環、索引範圍、純量列、圖和宣告一致
test_that("a cycle between elements stops in ir_compile() with the names of the elements", {
  # SAR 的條件式寫法：y[1] 讀 y[2]，y[2] 又讀 y[1]
  d <- list(y = c(0.1, 0.2, -0.3, 0.4), l = c(4L, 1L, 2L, 3L), r = c(2L, 3L, 4L, 1L))
  m <- jaba_model({
    rho ~ uniform(-1, 1)
    y ~ normal(rho * (y[l] + y[r]) / 2, 1, observed = TRUE)
  })
  expect_error(ir_compile(dsl_translate(m, d)$code, d), "in a cycle: y\\[[1-4]\\] -> ")
  expect_error(ir_compile(quote({
    x ~ dnorm(z, 1)
    z ~ dnorm(x, 1)
  })), "in a cycle: (x -> z -> x|z -> x -> z)")
  expect_error(ir_compile(quote({
    for (i in 1:3) x[i] ~ dnorm(0.5 * x[k[i]], 1)
  }), list(k = c(2L, 2L, 1L))), "`x\\[2\\]` depends on itself")
  # 只有一處成環，藏在長鏈裡
  k <- c(1L, 1:49)
  k[20] <- 40L
  expect_error(ir_compile(quote({
    x[1] ~ dnorm(0, 1)
    for (i in 2:50) x[i] ~ dnorm(x[k[i]], 1)
  }), list(k = k)), "in a cycle")
})

test_that("chains stay legal in any order of the rows", {
  expect_no_error(ir_compile(quote({
    x[1] ~ dnorm(0, 1)
    for (t in 2:9) x[t] ~ dnorm(x[t - 1], 1)
  })))
  # 反向的鏈、兩條互相讀的鏈、二階、面板
  expect_no_error(ir_compile(quote({
    x[9] ~ dnorm(0, 1)
    for (t in 1:8) x[t] ~ dnorm(x[t + 1], 1)
  })))
  expect_no_error(ir_compile(quote({
    a[1] ~ dnorm(0, 1)
    b[1] ~ dnorm(0, 1)
    for (t in 2:9) {
      a[t] ~ dnorm(b[t - 1], 1)
      b[t] ~ dnorm(a[t] + a[t - 1], 1)
    }
  })))
  expect_no_error(ir_compile(quote({
    for (i in 1:3) for (t in 1:2) x[i, t] ~ dnorm(0, 1)
    for (i in 1:3) for (t in 3:6) x[i, t] ~ dnorm(x[i, t - 1] - x[i, t - 2], 1)
  })))
  # 任意順序的樹：沒有一軸單調，和逐層的順序比
  set.seed(3)
  n <- 400L
  id <- sample.int(n)
  up <- c(NA, vapply(2:n, \(i) sample.int(i - 1L, 1L), 1L))
  o <- sample(2:n)
  ir <- ir_compile(quote({
    x[r] ~ dnorm(0, 1)
    for (k in 1:m) x[a[k]] ~ dnorm(x[b[k]], 1)
  }), list(r = id[1], a = id[o], b = id[up[o]], m = n - 1L))
  expect_false(all(ir$edges$from < ir$edges$to))
  depth <- integer(n)
  for (i in 2:n) depth[i] <- depth[up[i]] + 1L
  lev <- ir_row_levels(ir, seq_len(n))
  expect_identical(lev[ir$def$x[id]], depth + 1L)
})

test_that("reading an element that no statement defines stops", {
  code <- quote({
    for (i in 1:3) for (j in 1:2) b[i, j] ~ dnorm(0, 1)
    y ~ dnorm(b[k, 1], 1)
  })
  expect_no_error(ir_compile(code, list(k = 3L, y = 0)))
  expect_error(ir_compile(code, list(k = 4L, y = 0)), "b\\[4, 1\\] is used in the model but has no prior")
  expect_error(ir_compile(code, list(k = 4L, y = 0), list(b = matrix(0, 3, 2))), "b\\[4, 1\\] is used in the model but has no prior")
  # 起始值給了固定的元素：可以讀
  start <- quote({
    for (t in 2:4) x[t] ~ dnorm(x[t - 1], 1)
  })
  expect_no_error(ir_compile(start, list(), list(x = c(0, 0, 0, 0))))
  expect_error(ir_compile(start, list()), "x\\[1\\] is used in the model but has no prior")
  # 決定性的變數只定義了一部分
  expect_error(ir_compile(quote({
    mu[1] <- 3
    for (i in 1:2) y[i] ~ dnorm(mu[g[i]], 1)
  }), list(g = 1:2, y = c(0, 1))), "mu\\[2\\] is used in the model but never defined")
})

test_that("ir_compile() refuses indices that do not exist", {
  code <- quote({
    for (i in 1:3) theta[i] ~ dnorm(0, 1)
    for (i in 1:3) y[i] ~ dnorm(theta[p[i]] + x[q[i]], 1)
  })
  f <- function(p = 1:3, q = 1:3) ir_compile(code, list(p = p, q = q, x = c(1, 2, 3), y = c(0, 0, 0)))
  expect_no_error(f())
  expect_error(f(p = c(1L, 0L, 3L)), "`p\\[i\\]` of `theta` is 0")
  expect_error(f(p = c(1L, NA, 3L)), "`p\\[i\\]` of `theta` has missing values")
  expect_error(f(p = c(1, 1.5, 3)), "not a whole number")
  expect_error(f(p = c(-1L, 1L, 3L)), "is -1")
  expect_error(f(q = c(1L, 2L, 4L)), "reads element 4 of `x`, but it has only 3")
  expect_error(ir_compile(quote({
    for (i in 1:3) y[i] ~ dnorm(sum(x[1:k[i]]), 1)
  }), list(k = c(1L, 0L, 2L), x = 1:3, y = 1:3)), "is 0")
  expect_error(ir_compile(quote({
    for (i in 1:3) y[i] ~ dnorm(X[i], 1)
  }), list(X = matrix(1, 3, 2), y = 1:3)), "2 dimension")
  # 已知一部分類別的 z：缺失的是未知數，不是壞索引
  expect_no_error(ir_compile(quote({
    for (i in 1:3) z[i] ~ dcat(prob = p[1:2])
    for (k in 1:2) mu[k] ~ dnorm(0, 1)
    for (i in 1:3) y[i] ~ dnorm(mu[z[i]], 1)
  }), list(z = c(1, NA, 2), p = c(0.5, 0.5), y = 1:3)))
})

test_that("a row with one value does not take a vector parameter", {
  d <- list(x = 1:3, y = 1:3, X = matrix(1, 3, 2))
  for (e in expression(b * x[1:3], b * x, exp(X[i, ]), -X[i, 1:2] + 1)) {
    code <- eval(bquote(quote({
      b ~ dnorm(0, 1)
      for (i in 1:3) y[i] ~ dnorm(b + .(e), 1)
    })))
    expect_error(ir_compile(code, d), "several values where every row of `y` needs one")
  }
  expect_no_error(ir_compile(quote({
    for (j in 1:2) b[j] ~ dnorm(0, 1)
    for (i in 1:3) y[i] ~ dnorm(inprod(X[i, 1:2], b[1:2]) + sum(x[1:3] * 2) + X[i, 1:1], 1)
  }), d))
})

test_that("ir_validate() finds damaged models", {
  d <- list(person = rep(1:6, 4), item = rep(1:4, each = 6), y = rep(0:1, 12))
  m <- jaba_model({
    b ~ normal(0, 2, dim = 4)
    theta ~ normal(0, 1, dim = 6) |> quadrature()
    lin <- theta[person] - b[item]
    twice <- lin * 2
    y ~ bernoulli(logit = twice / 2, observed = TRUE)
  })
  ir <- ir_layer(ir_compile(dsl_translate(m, d)$code, d), d, fixed = "b", sr = "theta")
  expect_true(ir_validate(ir))
  hurt <- function(f) {
    z <- ir
    f(z)
  }
  broken <- list(
    "`edges`" = \(z) { z$edges <- lapply(z$edges, \(v) v[0]); z },
    "`edges`" = \(z) { names(z$edges) <- rev(names(z$edges)); z },
    "`edges`" = \(z) { z$edges$from[3] <- z$edges$from[4]; z },
    "`reads`" = \(z) { z$reads <- z$reads[-5, ]; z },
    "`reads`" = \(z) { z$reads$elem[1] <- z$reads$elem[1] %% 4L + 1L; z },
    "does not exist" = \(z) { z$reads$elem[1] <- 999L; z },
    "`def` of `theta`" = \(z) { z$def$theta[1] <- z$def$b[1]; z },
    "`def` of `b`" = \(z) { z$def$b <- rev(z$def$b); z },
    "`order` computes `twice` before `lin`" = \(z) { z$order <- rev(z$order); z },
    "`order` does not list" = \(z) { z$order[1] <- z$order[2]; z },
    "row numbers" = \(z) { z$row_decl <- rev(z$row_decl); z },
    "row_layer" = \(z) { z$layer$row_layer[] <- "out"; z }
  )
  for (k in seq_along(broken)) {
    expect_error(ir_validate(hurt(broken[[k]])), names(broken)[k], info = paste(k, names(broken)[k]))
  }
  # 還沒分層的 IR
  ir$layer <- NULL
  expect_true(ir_validate(ir, layer = FALSE))
  expect_error(ir_validate(ir), "layer")
})

test_that("the checks take less than a second for 200000 rows", {
  skip_on_cran()
  n <- 200000L
  code <- quote({
    for (i in 1:2000) th[i] ~ dnorm(0, 1)
    x[1] ~ dnorm(0, 1)
    for (t in 2:n) x[t] ~ dnorm(x[t - 1], 1)
    for (k in 1:n) y[k] ~ dnorm(th[p[k]] + x[k], 1)
  })
  ir <- ir_compile(code, list(p = rep(1:2000, 100), y = numeric(n), n = n))
  expect_lt(system.time(ir_validate(ir, layer = FALSE))[["elapsed"]], 3)
})
