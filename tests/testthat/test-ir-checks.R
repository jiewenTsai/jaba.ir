# Invariants of the IR: cycles, index ranges, scalar rows, and agreement of the graph with the declarations
test_that("a cycle between elements stops in ir_compile() with the names of the elements", {
  # The conditional form of SAR: y[1] reads y[2], and y[2] in turn reads y[1]
  d <- list(y = c(0.1, 0.2, -0.3, 0.4), l = c(4L, 1L, 2L, 3L), r = c(2L, 3L, 4L, 1L))
  m <- jaba_model({
    rho ~ uniform(-1, 1)
    y ~ normal(rho * (y[l] + y[r]) / 2, 1) |> manifest()
  })
  expect_error(ir_compile(dsl_translate(m, d)$code, d), "in a cycle: y\\[[1-4]\\] -> ")
  expect_error(ir_compile(quote({
    x ~ dnorm(z, 1)
    z ~ dnorm(x, 1)
  })), "in a cycle: (x -> z -> x|z -> x -> z)")
  expect_error(ir_compile(quote({
    for (i in 1:3) x[i] ~ dnorm(0.5 * x[k[i]], 1)
  }), list(k = c(2L, 2L, 1L))), "`x\\[2\\]` depends on itself")
  # Only one place has a cycle, hidden in a long chain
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
  # A reversed chain, two chains that read each other, second order, a panel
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
  # A tree in any order: no axis is monotone; compare with the order by level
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
  expect_error(ir_compile(code, list(k = 4L, y = 0)), "b\\[4,1\\] is used in the model but has no prior")
  expect_error(ir_compile(code, list(k = 4L, y = 0), list(b = matrix(0, 3, 2))), "b\\[4,1\\] is used in the model but has no prior")
  # The starting values give the fixed element: it can be read
  start <- quote({
    for (t in 2:4) x[t] ~ dnorm(x[t - 1], 1)
  })
  expect_no_error(ir_compile(start, list(), list(x = c(0, 0, 0, 0))))
  expect_error(ir_compile(start, list()), "x\\[1\\] is used in the model but has no prior")
  # Only a part of a deterministic variable is defined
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
  # z with a part of the classes known: the missing ones are unknowns, not bad indices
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

