# fix(): by default the fixed elements are not in the joint density, only with as_data = TRUE. Every case is compared with
# a density computed by hand
fx <- function(model, data) {
  tr <- dsl_translate(model, data)
  ir <- ir_compile(tr$code, c(data, tr$constants))
  list(tr = tr, ir = ir, lp = \(...) ir_logjoint(ir, list(...)))
}
ln <- \(x, m = 0, s = 1) sum(dnorm(x, m, s, log = TRUE))
lhn <- \(x, s) log(2) + dnorm(x, 0, s, log = TRUE)
lmvn <- \(x, m, S) -0.5 * (length(x) * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum((x - m) * solve(S, x - m)))

set.seed(1)
J <- 12L
g <- rep(seq_len(J), 2)
y <- rnorm(2 * J)
u <- c(rep(0, 8), 0.5, -1, 0.3, 2)
fv <- c(rep(0, 8), rep(NA, 4))
m12 <- (1:12) / 10
d <- list(y = y, g = g, J = J, fv = fv, m12 = m12)

test_that("the fixed elements of a scalar prior are not data for its parameters; as_data = TRUE counts them", {
  a <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(m12, tau, dim = J) |> fix(fv)
    y ~ normal(u[g], 1) |> manifest()
  }), d)
  lik <- ln(y, u[g])
  for (tau in c(0.4, 2)) {
    expect_equal(a$lp(tau = tau, u = u), lhn(tau, 3) + ln(u[9:12], m12[9:12], tau) + lik)
  }
  # The rows of free elements have their own means; the fixed elements are constants, need no values, and given values are
  # not used
  expect_equal(a$lp(tau = 2, u = replace(u, 1:8, NA)), a$lp(tau = 2, u = u))
  expect_identical(ir_est_elems(a$ir, "u"), 9:12)
  expect_identical(a$ir$held, list(u = 1:8))
  expect_identical(a$ir$values$u[1:8], rep(0, 8))
  h <- a$tr$held$u
  expect_identical(h[c("values", "as_data", "n", "n_fixed", "unknown", "free_var")],
    list(values = as.numeric(fv), as_data = FALSE, n = 12L, n_fixed = 8L, unknown = "tau", free_var = "u"))
  expect_null(h$data_var)
  expect_identical(h$note, paste0("fix() holds 8 of the 12 elements of `u`, and the fixed values do not count as data for `tau`. ",
    "fix(as_data = TRUE) counts them"))

  b <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(m12, tau, dim = J) |> fix(fv, as_data = TRUE)
    y ~ normal(u[g], 1) |> manifest()
  }), d)
  for (tau in c(0.4, 2)) {
    expect_equal(b$lp(tau = tau, u = u), lhn(tau, 3) + ln(u, m12, tau) + lik)
  }
  expect_identical(ir_est_elems(b$ir, "u"), 9:12)
  expect_identical(b$tr$held$u$data_var, "u_fixed")
  expect_match(b$tr$held$u$note, "count as data for `tau`", fixed = TRUE)
  # In a model without fix() this field is empty
  expect_length(fx(jaba_model({
    u ~ normal(0, 1, dim = J)
    y ~ normal(u[g], 1) |> manifest()
  }), d)$tr$held, 0L)
})

test_that("fix() on a matrix and a 3-way array: rows and columns keep their own parameters", {
  fm <- matrix(c(1, NA, NA, NA, 0, 0, NA, NA, NA, NA, NA, 3), 4, 3)
  val <- ifelse(is.na(fm), seq(-1, 1, length.out = 12), fm)
  dm <- list(y = y, a = rep(1:4, 6), b = rep(1:3, 8), fm = fm)
  mu <- c(-1, 0.5, 2)
  at <- cbind(dm$a, dm$b)
  lik <- ln(y, val[at])
  mean_of <- matrix(mu, 4, 3, byrow = TRUE)
  a <- fx(jaba_model({
    mu ~ normal(0, 1, dim = c(k = 3))
    u ~ normal(mu, 0.7, dim = c(n = 4, k = 3)) |> fix(fm)
    y ~ normal(u[a, b], 1) |> manifest()
  }), dm)
  expect_equal(a$lp(mu = mu, u = val), ln(mu) + ln(val[is.na(fm)], mean_of[is.na(fm)], 0.7) + lik)
  expect_identical(a$tr$held$u$unknown, "mu")
  b <- fx(jaba_model({
    mu ~ normal(0, 1, dim = c(k = 3))
    u ~ normal(mu, 0.7, dim = c(n = 4, k = 3)) |> fix(fm, as_data = TRUE)
    y ~ normal(u[a, b], 1) |> manifest()
  }), dm)
  expect_equal(b$lp(mu = mu, u = val), ln(mu) + ln(val, mean_of, 0.7) + lik)
  f3 <- array(NA_real_, c(2, 3, 2))
  f3[c(1, 5, 12)] <- c(1, 2, 3)
  v3 <- ifelse(is.na(f3), 0.25, f3)
  c3 <- fx(jaba_model({
    s ~ half_normal(1)
    u ~ normal(0, s, dim = c(2, 3, 2)) |> fix(f3)
    y ~ normal(u[i, j, k], 1) |> manifest()
  }), list(y = y, i = rep(1:2, 12), j = rep(1:3, 8), k = rep(1:2, each = 12), f3 = f3))
  expect_equal(c3$lp(s = 0.5, u = v3),
    lhn(0.5, 1) + 9 * ln(0.25, 0, 0.5) + ln(y, v3[cbind(rep(1:2, 12), rep(1:3, 8), rep(1:2, each = 12))]))
})

test_that("multi_normal(): a partly fixed row has the marginal of its free elements; whole rows go or stay", {
  S <- matrix(c(2, 0.8, 0.3, 0.8, 1, -0.2, 0.3, -0.2, 0.5), 3)
  mu <- c(1, 2, 3)
  fu <- rbind(c(NA, NA, NA), c(0, 0, 0), c(1, NA, NA), c(NA, 2, 3))
  val <- ifelse(is.na(fu), 0.3, fu)
  dm <- list(y = y, a = rep(1:4, 6), b = rep(1:3, 8), fu = fu, S = S, mu = mu, fw = replace(fu, 3:4 + rep(c(0, 4, 8), each = 2), NA))
  lik <- ln(y, val[cbind(dm$a, dm$b)])
  a <- fx(jaba_model({
    u ~ multi_normal(mu, S, dim = 4) |> fix(fu)
    y ~ normal(u[a, b], 1) |> manifest()
  }), dm)
  prior <- lmvn(val[1, ], mu, S) + lmvn(val[3, 2:3], mu[2:3], S[2:3, 2:3]) + ln(val[4, 1], mu[1], sqrt(S[1, 1]))
  expect_equal(a$lp(u = val), prior + lik)
  # Marginal, not conditional
  expect_false(isTRUE(all.equal(lmvn(val[3, 2:3], mu[2:3], S[2:3, 2:3]), lmvn(val[3, ], mu, S) - ln(val[3, 1], mu[1], sqrt(S[1, 1])))))
  # Whole rows fixed: not counted by default, counted with as_data; the covariance matrix is built from the unknown sd
  w <- ifelse(is.na(dm$fw), 0.3, dm$fw)
  likw <- ln(y, w[cbind(dm$a, dm$b)])
  sg <- c(0.5, 1, 2)
  R <- stats::cov2cor(S)
  Su <- diag(sg) %*% R %*% diag(sg)
  dm$R <- R
  for (count in c(FALSE, TRUE)) {
    m <- eval(substitute(jaba_model({
      sg ~ half_normal(1, dim = 3)
      u ~ multi_normal(mu, sd = sg, corr = R, dim = 4) |> fix(fw, as_data = count)
      y ~ normal(u[a, b], 1) |> manifest()
    }), list(count = count)))
    b <- fx(m, dm)
    rows <- if (count) 1:4 else c(1, 3, 4)
    expect_equal(b$lp(sg = sg, u = w), sum(lhn(sg, 1)) + sum(apply(w[rows, ], 1, lmvn, mu, Su)) + likw)
    expect_identical(b$tr$held$u$unknown, "sg")
  }
  one <- fx(jaba_model({
    u ~ multi_normal(mu, S) |> fix(c(NA, NA, 0))
    y ~ normal(u[b], 1) |> manifest()
  }), dm)
  expect_equal(one$lp(u = c(1, 1, 0)), lmvn(c(1, 1), mu[1:2], S[1:2, 1:2]) + ln(y, c(1, 1, 0)[dm$b]))
  stops <- function(e, msg) expect_error(dsl_translate(eval(call("jaba_model", e)), c(dm, list(gap = cbind(NA, rep(1, 4), NA)))), msg, fixed = TRUE)
  stops(quote({
    u ~ multi_normal(mu, S, dim = 4) |> fix(gap)
    y ~ normal(u[a, b], 1) |> manifest()
  }), "elements 1 and 3 free, which are not next to each other")
  stops(quote({
    u ~ multi_normal(mu, prec = S, dim = 4) |> fix(fu)
    y ~ normal(u[a, b], 1) |> manifest()
  }), "not prec =")
  stops(quote({
    u ~ multi_normal(mu, S, dim = 4) |> fix(fu, as_data = TRUE)
    y ~ normal(u[a, b], 1) |> manifest()
  }), "Write the columns one by one")
})

test_that("dirichlet, wishart and lkj_corr: whole rows and matrices only", {
  al <- c(1, 2, 3)
  fp <- rbind(NA, c(0.2, 0.3, 0.5), NA)
  P <- rbind(c(0.1, 0.4, 0.5), c(0.2, 0.3, 0.5), c(0.6, 0.2, 0.2))
  ld <- \(p) lgamma(sum(al)) - sum(lgamma(al)) + sum((al - 1) * log(p))
  dm <- list(y = y, a = rep(1:3, 8), b = rep(1:3, each = 8), al = al, fp = fp, S = diag(2) + 0.3, z = matrix(y[1:20], 10), J = 10L)
  for (count in c(FALSE, TRUE)) {
    m <- eval(substitute(jaba_model({
      P ~ dirichlet(al, dim = 3) |> fix(fp, as_data = count)
      y ~ normal(P[a, b], 1) |> manifest()
    }), list(count = count)))
    expect_equal(fx(m, dm)$lp(P = P), sum(apply(P[if (count) 1:3 else c(1, 3), ], 1, ld)) + ln(y, P[cbind(dm$a, dm$b)]))
  }
  # The whole matrix fixed
  iw <- \(as) fx(eval(substitute(jaba_model({
    W ~ inv_wishart(4, S) |> fix(S, as_data = as)
    z ~ multi_normal(c(0, 0), W) |> manifest()
  }), list(as = as))), dm)
  lik <- sum(apply(dm$z, 1, lmvn, c(0, 0), dm$S))
  ldS <- log(det(dm$S))
  liw <- 2 * ldS - 4 * log(2) - (0.5 * log(pi) + lgamma(2) + lgamma(1.5)) - 3.5 * ldS - 1
  expect_equal(iw(FALSE)$lp(), lik)
  expect_equal(iw(TRUE)$lp(), lik + liw)
  r <- fx(jaba_model({
    s ~ half_normal(1, dim = 2)
    R ~ lkj_corr(2, dim = 2) |> fix(diag(2))
    z ~ multi_normal(c(0, 0), sd = s, corr = R) |> manifest()
  }), dm)
  expect_equal(r$lp(s = c(1, 2)), sum(lhn(c(1, 2), 1)) + sum(apply(dm$z, 1, lmvn, c(0, 0), diag(c(1, 4)))))
  stops <- function(e, msg) {
    model <- eval(call("jaba_model", call("{", e, quote(y ~ normal(0, 1) |> manifest()))))
    expect_error(dsl_translate(model, c(dm, list(part = rbind(c(0.2, NA, NA), NA, NA), bad = rbind(NA, NA, c(1, 1, 1)), one = c(1, NA, NA, 1)))),
      msg, fixed = TRUE)
  }
  stops(quote(P ~ dirichlet(al, dim = 3) |> fix(part)), "the row adds up to 1")
  stops(quote(P ~ dirichlet(al, dim = 3) |> fix(bad)), "must be probabilities that add up to 1")
  stops(quote(W ~ inv_wishart(4, S) |> fix(one)), "Fix the whole matrix")
  stops(quote(W ~ wishart(4, S) |> fix(-S)), "symmetric positive definite")
  stops(quote(R ~ lkj_corr(1, dim = 2) |> fix(diag(2), as_data = TRUE)), "not available for lkj_corr()")
  stops(quote(x ~ ar1(0.5, 1, dim = 3) |> fix(c(0, NA, NA))), "every element is the parent of the next one")
  stops(quote(x ~ random_walk(1, 1, dim = 3) |> fix(c(0, NA, NA))), "every element is the parent of the next one")
})

test_that("tie() with fix(): the free values once, the fixed ones once per label under as_data = TRUE", {
  tl <- c("a", "a", "b", "b", NA, NA, "c", "c", NA, NA, NA, NA)
  fv2 <- c(1, 1, 2, 2, 3, rep(NA, 7))
  dt <- c(d, list(tl = tl, fv2 = fv2))
  u_free <- c(0.1, 0.2, 0.3, -0.4, 0.5, -0.6) # 6, 7:8, 9, 10, 11, 12
  full <- c(1, 1, 2, 2, 3, 0.1, 0.2, 0.2, 0.3, -0.4, 0.5, -0.6)
  for (count in c(FALSE, TRUE)) {
    m <- eval(substitute(jaba_model({
      tau ~ half_normal(3)
      u ~ normal(0, tau, dim = J) |> fix(fv2, as_data = count) |> tie(tl)
      y ~ normal(u[g], 1) |> manifest()
    }), list(count = count)))
    a <- fx(m, dt)
    expect_equal(a$lp(tau = 2, u_free = u_free),
      lhn(2, 3) + ln(u_free, 0, 2) + (if (count) ln(c(1, 2, 3), 0, 2) else 0) + ln(y, full[g]))
    expect_identical(a$tr$held$u$free_var, "u_free")
    expect_identical(a$tr$held$u$data_var, if (count) "u_fixed")
    expect_identical(a$ir$held$u, 1:5)
  }
  expect_error(dsl_translate(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(fv2, as_data = TRUE) |> tie(rep(c("a", NA), c(5, 7)))
    y ~ normal(u[g], 1) |> manifest()
  }), dt), "holds different fixed values", fixed = TRUE)
  # All fixed: no free parameters and no equality constraints
  a <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(m12) |> tie(tl)
    y ~ normal(u[g], tau) |> manifest()
  }), dt)
  expect_equal(a$lp(tau = 2), lhn(2, 3) + ln(y, m12[g], 2))
  expect_length(a$tr$tie, 0L)
})

test_that("ordered() with tie() and fix(): the fixed slice has no prior", {
  fc <- rbind(c(-1, 0, 1), NA, NA)
  tc <- rbind(NA, c("a", "b", "c"), c("a", "b", "c"))
  dc <- list(y = y, a = rep(1:3, 8), b = rep(1:3, each = 8), fc = fc, tc = tc)
  for (count in c(FALSE, TRUE)) {
    m <- eval(substitute(jaba_model({
      s ~ half_normal(1)
      cut ~ normal(0, s, dim = c(3, 3)) |> ordered(axis = 2) |> fix(fc, as_data = count) |> tie(tc)
      y ~ normal(cut[a, b], 1) |> manifest()
    }), list(count = count)))
    a <- fx(m, dc)
    v <- rbind(fc[1, ], c(-0.5, 0.5, 2), c(-0.5, 0.5, 2))
    expect_equal(a$lp(s = 2, cut_free = c(-0.5, 0.5, 2)),
      lhn(2, 1) + ln(c(-0.5, 0.5, 2), 0, 2) + (if (count) ln(c(-1, 0, 1), 0, 2) else 0) + ln(y, v[cbind(dc$a, dc$b)]))
  }
})

test_that("bounds: the probability of the interval counts for the free elements only; values outside stop", {
  lo <- (1:12) / 10 - 2
  up <- replace(u, 1:8, 1)
  a <- function(count) fx(eval(substitute(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J, lower = lo) |> fix(fw, as_data = count)
    y ~ normal(u[g], 1) |> manifest()
  }), list(count = count))), c(d, list(lo = lo, fw = replace(fv, 1:8, 1))))
  tn <- \(i) sum(dnorm(up[i], 0, 1.5, log = TRUE) - pnorm(lo[i], 0, 1.5, lower.tail = FALSE, log.p = TRUE))
  expect_equal(a(FALSE)$lp(tau = 1.5, u = up), lhn(1.5, 3) + tn(9:12) + ln(y, up[g]))
  expect_equal(a(TRUE)$lp(tau = 1.5, u = up), lhn(1.5, 3) + tn(1:12) + ln(y, up[g]))
  expect_error(dsl_translate(jaba_model({
    s ~ half_normal(1, dim = 2) |> fix(c(-1, NA))
    y ~ normal(0, s[1]) |> manifest()
  }), d), "s")
})

test_that("a prior without unknown parameters: the same rule, and the log density moves by a constant", {
  mk <- \(count) fx(eval(substitute(jaba_model({
    u ~ normal(0, 2, dim = J) |> fix(fv, as_data = count)
    y ~ normal(u[g], 1) |> manifest()
  }), list(count = count))), d)
  for (shift in c(0, 1)) {
    v <- u + shift * is.na(fv)
    expect_equal(mk(TRUE)$lp(u = v) - mk(FALSE)$lp(u = v), 8 * ln(0, 0, 2))
  }
  expect_length(mk(FALSE)$tr$held$u$unknown, 0L)
  expect_match(mk(FALSE)$tr$held$u$note, "changes the log posterior by a constant only", fixed = TRUE)
})

test_that("a variable fixed completely is a constant; it is not an unknown of other priors, and u stays latent", {
  a <- fx(jaba_model({
    tau ~ half_normal(3) |> fix(1.5)
    k <- 2 * tau
    u ~ normal(0, k, dim = J) |> fix(fv)
    y ~ normal(u[g], 1) |> manifest()
  }), d)
  expect_equal(a$lp(u = u), ln(u[9:12], 0, 3) + ln(y, u[g]))
  expect_length(a$tr$held$u$unknown, 0L)
  expect_match(a$tr$held$tau$note, "holds the value of `tau`", fixed = TRUE)
  expect_false("tau" %in% ir_unknown_vars(a$ir))
  # The whole vector fixed
  b <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(m12)
    y ~ normal(u[g], tau) |> manifest()
  }), d)
  expect_equal(b$lp(tau = 2), lhn(2, 3) + ln(y, m12[g], 2))
  expect_identical(b$tr$held$u[c("n_fixed", "unknown")], list(n_fixed = 12L, unknown = "tau"))
})

test_that("rows of other variables keep reading the fixed values", {
  # The prior of w reads the fixed u
  a <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(f1)
    w ~ normal(u, 0.5, dim = J)
    y ~ normal(w[g], 1) |> manifest()
  }), c(d, list(f1 = replace(fv, 1:8, 1:8))))
  v <- replace(u, 1:8, 1:8)
  expect_equal(a$lp(tau = 2, u = v, w = m12), lhn(2, 3) + ln(v[9:12], 0, 2) + ln(m12, v, 0.5) + ln(y, m12[g]))
})

test_that("fix() takes TRUE or FALSE for as_data and one set of values", {
  tr <- \(rhs) dsl_translate(eval(substitute(jaba_model({
    u ~ R
    y ~ normal(u[g], 1) |> manifest()
  }), list(R = rhs))), d)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(fv, as_data = 1))), "must be TRUE .* or FALSE")
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(as_data = TRUE))), "write `u ~ dist(...) |> fix(values)`", fixed = TRUE)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(fv, TRUE))), "write `u ~ dist(...) |> fix(values)`", fixed = TRUE)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(1:3))), "needs 12 values")
})

test_that("print() and ir_validate() show or check the fixed elements", {
  m <- jaba_model({
    tau ~ half_normal(3) |> fix(1)
    u ~ normal(0, tau, dim = J) |> fix(fv, as_data = TRUE)
    y ~ normal(u[g], 1) |> manifest()
  })
  out <- paste(utils::capture.output(print(m)), collapse = "\n")
  expect_match(out, "held by fix(): `tau` (not data for the parameters of its prior); `u` (data for", fixed = TRUE)
})

test_that("held$unknown looks at the elements that the prior of the fixed elements reads", {
  unk <- function(e, more = list()) dsl_translate(eval(call("jaba_model", e)), c(d, more))$held$u$unknown
  e <- quote({
    s ~ half_normal(1, dim = 2) |> fix(c(1, NA))
    u ~ normal(0, s[1], dim = J) |> fix(m12)
    y ~ normal(u[g], s[2]) |> manifest()
  })
  expect_identical(unk(e), character())
  e[[3]][[3]][[2]][[3]] <- quote(s[2])
  expect_identical(unk(e), "s")
  # Index vector: only look at which element the fixed elements read
  h <- rep(1:2, c(8, 4))
  e[[3]] <- quote(u ~ normal(0, s[h], dim = J) |> fix(fv))
  expect_identical(unk(e, list(h = h)), character())
  expect_identical(unk(e, list(h = 3L - h)), "s")
  # Through a deterministic quantity
  e <- quote({
    s ~ half_normal(1, dim = 2) |> fix(c(1, NA))
    k <- 2 * s[1]
    u ~ normal(0, k, dim = J) |> fix(m12)
    y ~ normal(u[g], s[2]) |> manifest()
  })
  expect_identical(unk(e), character())
  e[[3]] <- quote(k <- sum(s))
  expect_identical(unk(e), "s")
})

test_that("multi_normal(sd =, corr =): mean() and sum() in sd are over the whole vector (also without fix())", {
  S <- diag(3) + 0.3 * (1 - diag(3))
  m <- c(0.2, -0.4, 0.9)
  Y <- matrix(c(0.5, -1, 0.3, 1.2, 0.1, -0.7), 2)
  a <- fx(jaba_model({
    m ~ normal(0, 1, dim = 3)
    Y ~ multi_normal(c(0, 0, 0), sd = exp(m - mean(m)), corr = S) |> manifest()
  }), list(Y = Y, S = S))
  sg <- exp(m - mean(m))
  expect_equal(a$lp(m = m), ln(m) + sum(apply(Y, 1, lmvn, 0, diag(sg) %*% S %*% diag(sg))))
})

test_that("one SD per row or column of a square matrix needs an axis name", {
  m <- jaba_model({
    s ~ half_normal(1, dim = K)
    L ~ normal(0, s, dim = c(K, K)) |> fix(matrix(NA, 2, 2))
    y ~ normal(L[k, k], 1) |> manifest()
  })
  expect_error(dsl_translate(m, list(K = 2L, k = 1:2, y = c(0, 1))), "axis|axes")
})
