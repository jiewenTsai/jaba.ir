# fix()：固定的元素預設不在聯合密度裡，as_data = TRUE 才在。每一種情形都和手算的密度比
fx <- function(model, data) {
  tr <- dsl_translate(model, data)
  ir <- ir_compile(tr$code, c(data, tr$constants))
  expect_true(ir_validate(ir, layer = FALSE))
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
    y ~ normal(u[g], 1, observed = TRUE)
  }), d)
  lik <- ln(y, u[g])
  for (tau in c(0.4, 2)) {
    expect_equal(a$lp(tau = tau, u = u), lhn(tau, 3) + ln(u[9:12], m12[9:12], tau) + lik)
  }
  # 自由元素列有自己的平均；固定元素是常數，不必給值，給了也不用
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
    y ~ normal(u[g], 1, observed = TRUE)
  }), d)
  for (tau in c(0.4, 2)) {
    expect_equal(b$lp(tau = tau, u = u), lhn(tau, 3) + ln(u, m12, tau) + lik)
  }
  expect_identical(ir_est_elems(b$ir, "u"), 9:12)
  expect_identical(b$tr$held$u$data_var, "u_fixed")
  expect_match(b$tr$held$u$note, "count as data for `tau`", fixed = TRUE)
  # 沒有 fix() 的模式沒有這一欄的內容
  expect_length(fx(jaba_model({
    u ~ normal(0, 1, dim = J)
    y ~ normal(u[g], 1, observed = TRUE)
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
    y ~ normal(u[a, b], 1, observed = TRUE)
  }), dm)
  expect_equal(a$lp(mu = mu, u = val), ln(mu) + ln(val[is.na(fm)], mean_of[is.na(fm)], 0.7) + lik)
  expect_identical(a$tr$held$u$unknown, "mu")
  b <- fx(jaba_model({
    mu ~ normal(0, 1, dim = c(k = 3))
    u ~ normal(mu, 0.7, dim = c(n = 4, k = 3)) |> fix(fm, as_data = TRUE)
    y ~ normal(u[a, b], 1, observed = TRUE)
  }), dm)
  expect_equal(b$lp(mu = mu, u = val), ln(mu) + ln(val, mean_of, 0.7) + lik)
  f3 <- array(NA_real_, c(2, 3, 2))
  f3[c(1, 5, 12)] <- c(1, 2, 3)
  v3 <- ifelse(is.na(f3), 0.25, f3)
  c3 <- fx(jaba_model({
    s ~ half_normal(1)
    u ~ normal(0, s, dim = c(2, 3, 2)) |> fix(f3)
    y ~ normal(u[i, j, k], 1, observed = TRUE)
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
    y ~ normal(u[a, b], 1, observed = TRUE)
  }), dm)
  prior <- lmvn(val[1, ], mu, S) + lmvn(val[3, 2:3], mu[2:3], S[2:3, 2:3]) + ln(val[4, 1], mu[1], sqrt(S[1, 1]))
  expect_equal(a$lp(u = val), prior + lik)
  # 邊際不是條件
  expect_false(isTRUE(all.equal(lmvn(val[3, 2:3], mu[2:3], S[2:3, 2:3]), lmvn(val[3, ], mu, S) - ln(val[3, 1], mu[1], sqrt(S[1, 1])))))
  # 整列固定：預設不算，as_data 算；共變異矩陣由未知的 sd 組成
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
      y ~ normal(u[a, b], 1, observed = TRUE)
    }), list(count = count)))
    b <- fx(m, dm)
    rows <- if (count) 1:4 else c(1, 3, 4)
    expect_equal(b$lp(sg = sg, u = w), sum(lhn(sg, 1)) + sum(apply(w[rows, ], 1, lmvn, mu, Su)) + likw)
    expect_identical(b$tr$held$u$unknown, "sg")
  }
  one <- fx(jaba_model({
    u ~ multi_normal(mu, S) |> fix(c(NA, NA, 0))
    y ~ normal(u[b], 1, observed = TRUE)
  }), dm)
  expect_equal(one$lp(u = c(1, 1, 0)), lmvn(c(1, 1), mu[1:2], S[1:2, 1:2]) + ln(y, c(1, 1, 0)[dm$b]))
  stops <- function(e, msg) expect_error(dsl_translate(eval(call("jaba_model", e)), c(dm, list(gap = cbind(NA, rep(1, 4), NA)))), msg, fixed = TRUE)
  stops(quote({
    u ~ multi_normal(mu, S, dim = 4) |> fix(gap)
    y ~ normal(u[a, b], 1, observed = TRUE)
  }), "elements 1 and 3 free, which are not next to each other")
  stops(quote({
    u ~ multi_normal(mu, prec = S, dim = 4) |> fix(fu)
    y ~ normal(u[a, b], 1, observed = TRUE)
  }), "not prec =")
  stops(quote({
    u ~ multi_normal(mu, S, dim = 4) |> fix(fu, as_data = TRUE)
    y ~ normal(u[a, b], 1, observed = TRUE)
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
      y ~ normal(P[a, b], 1, observed = TRUE)
    }), list(count = count)))
    expect_equal(fx(m, dm)$lp(P = P), sum(apply(P[if (count) 1:3 else c(1, 3), ], 1, ld)) + ln(y, P[cbind(dm$a, dm$b)]))
  }
  # 整個矩陣固定
  iw <- \(as) fx(eval(substitute(jaba_model({
    W ~ inv_wishart(4, S) |> fix(S, as_data = as)
    z ~ multi_normal(c(0, 0), W, observed = TRUE)
  }), list(as = as))), dm)
  lik <- sum(apply(dm$z, 1, lmvn, c(0, 0), dm$S))
  ldS <- log(det(dm$S))
  liw <- 2 * ldS - 4 * log(2) - (0.5 * log(pi) + lgamma(2) + lgamma(1.5)) - 3.5 * ldS - 1
  expect_equal(iw(FALSE)$lp(), lik)
  expect_equal(iw(TRUE)$lp(), lik + liw)
  r <- fx(jaba_model({
    s ~ half_normal(1, dim = 2)
    R ~ lkj_corr(2, dim = 2) |> fix(diag(2))
    z ~ multi_normal(c(0, 0), sd = s, corr = R, observed = TRUE)
  }), dm)
  expect_equal(r$lp(s = c(1, 2)), sum(lhn(c(1, 2), 1)) + sum(apply(dm$z, 1, lmvn, c(0, 0), diag(c(1, 4)))))
  stops <- function(e, msg) {
    model <- eval(call("jaba_model", call("{", e, quote(y ~ normal(0, 1, observed = TRUE)))))
    expect_error(dsl_translate(model, c(dm, list(part = rbind(c(0.2, NA, NA), NA, NA), bad = rbind(NA, NA, c(1, 1, 1)), one = c(1, NA, NA, 1)))),
      msg, fixed = TRUE)
  }
  stops(quote(P ~ dirichlet(al, dim = 3) |> fix(part)), "the row adds up to 1")
  stops(quote(P ~ dirichlet(al, dim = 3) |> fix(bad)), "must be probabilities that add up to 1")
  stops(quote(W ~ inv_wishart(4, S) |> fix(one)), "Fix the whole matrix")
  stops(quote(W ~ wishart(4, S) |> fix(-S)), "symmetric positive definite")
  stops(quote(R ~ lkj_corr(1, dim = 2) |> fix(diag(2), as_data = TRUE)), "not available for lkj_corr()")
  stops(quote(x ~ ar1(0.5, 1, dim = 3) |> fix(c(0, NA, NA))), "every element is the parent of the next one")
  stops(quote(x ~ random_walk(1, dim = 3) |> fix(c(0, NA, NA))), "every element is the parent of the next one")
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
      y ~ normal(u[g], 1, observed = TRUE)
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
    y ~ normal(u[g], 1, observed = TRUE)
  }), dt), "holds different fixed values", fixed = TRUE)
  # 全部固定：沒有自由參數，也沒有等值限制
  a <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(m12) |> tie(tl)
    y ~ normal(u[g], tau, observed = TRUE)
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
      y ~ normal(cut[a, b], 1, observed = TRUE)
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
    y ~ normal(u[g], 1, observed = TRUE)
  }), list(count = count))), c(d, list(lo = lo, fw = replace(fv, 1:8, 1))))
  tn <- \(i) sum(dnorm(up[i], 0, 1.5, log = TRUE) - pnorm(lo[i], 0, 1.5, lower.tail = FALSE, log.p = TRUE))
  expect_equal(a(FALSE)$lp(tau = 1.5, u = up), lhn(1.5, 3) + tn(9:12) + ln(y, up[g]))
  expect_equal(a(TRUE)$lp(tau = 1.5, u = up), lhn(1.5, 3) + tn(1:12) + ln(y, up[g]))
  expect_error(dsl_translate(jaba_model({
    s ~ half_normal(1, dim = 2) |> fix(c(-1, NA))
    y ~ normal(0, s[1], observed = TRUE)
  }), d), "s")
})

test_that("a prior without unknown parameters: the same rule, and the log density moves by a constant", {
  mk <- \(count) fx(eval(substitute(jaba_model({
    u ~ normal(0, 2, dim = J) |> fix(fv, as_data = count)
    y ~ normal(u[g], 1, observed = TRUE)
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
    y ~ normal(u[g], 1, observed = TRUE)
  }), d)
  expect_equal(a$lp(u = u), ln(u[9:12], 0, 3) + ln(y, u[g]))
  expect_length(a$tr$held$u$unknown, 0L)
  expect_match(a$tr$held$tau$note, "holds the value of `tau`", fixed = TRUE)
  expect_false("tau" %in% ir_unknown_vars(a$ir))
  # tau 由 fix() 給值時，u 的估計法和估計 tau 時一樣；直接寫數字則不是
  lay <- ir_auto_layers(a$ir, names(d))
  expect_true("u" %in% c(lay$sr, lay$random))
  expect_match(lay$why[["u"]], "tau, which fix() holds", fixed = TRUE)
  # 整個向量固定
  b <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(m12)
    y ~ normal(u[g], tau, observed = TRUE)
  }), d)
  expect_equal(b$lp(tau = 2), lhn(2, 3) + ln(y, m12[g], 2))
  expect_identical(b$tr$held$u[c("n_fixed", "unknown")], list(n_fixed = 12L, unknown = "tau"))
})

test_that("rows of other variables keep reading the fixed values", {
  # w 的先驗讀到固定的 u
  a <- fx(jaba_model({
    tau ~ half_normal(3)
    u ~ normal(0, tau, dim = J) |> fix(f1)
    w ~ normal(u, 0.5, dim = J)
    y ~ normal(w[g], 1, observed = TRUE)
  }), c(d, list(f1 = replace(fv, 1:8, 1:8))))
  v <- replace(u, 1:8, 1:8)
  expect_equal(a$lp(tau = 2, u = v, w = m12), lhn(2, 3) + ln(v[9:12], 0, 2) + ln(m12, v, 0.5) + ln(y, m12[g]))
})

test_that("fix() takes TRUE or FALSE for as_data and one set of values", {
  tr <- \(rhs) dsl_translate(eval(substitute(jaba_model({
    u ~ R
    y ~ normal(u[g], 1, observed = TRUE)
  }), list(R = rhs))), d)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(fv, as_data = 1))), "must be TRUE .* or FALSE")
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(as_data = TRUE))), "write `u ~ dist(...) |> fix(values)`", fixed = TRUE)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(fv, TRUE))), "write `u ~ dist(...) |> fix(values)`", fixed = TRUE)
  expect_error(tr(quote(normal(0, 1, dim = J) |> fix(1:3))), "needs 12 values")
})

test_that("print(), the graph and ir_validate() show or check the fixed elements", {
  m <- jaba_model({
    tau ~ half_normal(3) |> fix(1)
    u ~ normal(0, tau, dim = J) |> fix(fv, as_data = TRUE)
    y ~ normal(u[g], 1, observed = TRUE)
  })
  out <- paste(utils::capture.output(print(m)), collapse = "\n")
  expect_match(out, "held by fix(): `tau` (not data for the parameters of its prior); `u` (data for", fixed = TRUE)
  a <- fx(m, d)
  nd <- ir_graph_data(a$ir)$nodes
  expect_identical(nd$n_fixed[match(c("tau", "u", "y"), nd$id)], c(1L, 8L, 0L))
  expect_match(nd$label[nd$id == "u"], "8 of 12 fixed", fixed = TRUE)
  expect_match(nd$label[nd$id == "tau"], "fixed", fixed = TRUE)
  expect_identical(nd$dist[match(c("tau", "u"), nd$id)], c("", "dnorm"))
  expect_false(any(grepl("NA", nd$label)))
  expect_identical(nd$role[nd$id == "u_fixed"], "obs")
  expect_match(ir_mermaid(a$ir), "8 of 12 fixed", fixed = TRUE)
  expect_match(ir_dot(a$ir), "8 of 12 fixed", fixed = TRUE)
  ly <- ir_layer(a$ir, c(d, a$tr$constants), random = "u")
  expect_true(ir_validate(ly))
  ly$layer$idx$u <- 1:12
  expect_error(ir_validate(ly), "estimate elements of `u` that fix() holds", fixed = TRUE)
})

test_that("jaba_to_stan() and jaba_to_pymc() follow the same rule or stop", {
  dt <- c(d, list(tl = c("a", "a", rep(NA, 10)), f1 = replace(fv, 1:8, c(5, 5, 1:6))))
  tr <- \(e, f) f(eval(call("jaba_model", e)), dt)
  has <- \(x, ...) for (p in c(...)) expect_match(x$code, p, fixed = TRUE)
  e <- quote({
    tau ~ half_normal(3)
    u ~ normal(m12, tau, dim = J) |> fix(f1)
    y ~ normal(u[g], 1)
  })
  s <- tr(e, jaba_to_stan)
  has(s, "u_free ~ normal((m12)[u_free_idx], tau);")
  expect_false(grepl("u_fixed", s$code))
  p <- tr(e, jaba_to_pymc)
  has(p, "pm.Normal(\"u_free\", mu=(data_m12)[u_free_idx], sigma=tau, shape=4)")
  expect_false(grepl("u_fixed", p$code))
  e[[3]] <- quote(u ~ normal(m12, tau, dim = J) |> fix(f1, as_data = TRUE))
  s <- tr(e, jaba_to_stan)
  has(s, "u_free ~ normal((m12)[u_free_idx], tau);", "u_fixed ~ normal((m12)[u_held_idx], tau);", "vector[n_held_u] u_fixed;")
  expect_equal(as.numeric(s$data$u_fixed), dt$f1[1:8])
  p <- tr(e, jaba_to_pymc)
  has(p, "pm.Normal(\"u_fixed\", mu=(data_m12)[u_held_idx], sigma=tau, observed=u_fixed)")
  expect_equal(as.numeric(p$data$u_held_idx), 0:7)
  # 同一個標籤只算一次
  e[[3]] <- quote(u ~ normal(0, tau, dim = J) |> fix(f1, as_data = TRUE) |> tie(tl))
  expect_equal(as.numeric(tr(e, jaba_to_stan)$data$u_fixed), c(5, 1:6))
  # 全部固定
  e[[3]] <- quote(u ~ normal(0, tau, dim = J) |> fix(m12))
  s <- tr(e, jaba_to_stan)
  has(s, "vector[J] u = u_fix_val;")
  expect_false(grepl("[^a]u ~|u_free", s$code))
  has(tr(e, jaba_to_pymc), "pt.as_tensor_variable(u_fix_val)")
  e[[2]] <- quote(tau ~ half_normal(3) |> fix(2))
  has(tr(e, jaba_to_stan), "real tau = tau_fix_val;")
  # 截斷在 PyMC 裡留著
  e[[3]] <- quote(u ~ normal(0, tau, dim = J, lower = -1) |> fix(f1))
  has(tr(e, jaba_to_pymc), "pm.Truncated(\"u_free\"")
  # tau 未知時截斷的機率不是常數，Stan 要寫出來，固定的值也一樣
  e[[2]] <- quote(tau ~ half_normal(3))
  e[[3]] <- quote(u ~ normal(m12, tau, dim = J, lower = -1, upper = up) |> fix(f1, as_data = TRUE))
  dt$up <- 7:18
  s <- tr(e, jaba_to_stan)
  has(s, "vector<lower=-1.0, upper=(to_vector(up))[u_free_idx]>[n_free_u] u_free;",
    "for (i in 1:n_free_u) u_free[i] ~ normal(each_u3[i], tau) T[-1.0, each_u4[i]];",
    "for (i in 1:n_held_u) u_fixed[i] ~ normal(each_u[i], tau) T[-1.0, each_u2[i]];")
  has(tr(e, jaba_to_pymc), "upper=(data_up)[u_held_idx], observed=u_fixed)", "upper=(data_up)[u_free_idx], shape=4)")
  for (f in list(jaba_to_stan, jaba_to_pymc)) {
    e[[3]] <- quote(u ~ normal(0, tau, dim = J) |> ordered() |> fix(m12) |> tie(tl))
    expect_error(tr(e, f), "with ordered() on `u` is not written", fixed = TRUE)
    e[[3]] <- quote(u ~ multi_normal(m12, S, dim = J) |> fix(f1))
    expect_error(tr(e, f), "multi_normal()` is not written", fixed = TRUE)
  }
})

test_that("fix() on a discrete variable that is summed over stops with what to write", {
  a <- fx(jaba_model({
    z ~ categorical(c(0.3, 0.7), dim = J) |> fix(z0)
    mu ~ normal(0, 2, dim = 2)
    y ~ normal(mu[z[g]], 1, observed = TRUE)
  }), c(d, list(z0 = c(1, 2, rep(NA, 10)))))
  expect_error(ir_layer(a$ir, d, fixed = "mu", marginalize = "z"), "Give the known classes in `data` as `z`", fixed = TRUE)
})

test_that("the writers do not use a name that the data or the model has", {
  dt <- list(J = 4L, y = c(1, 2, 3, 5), known = 1:4, part = c(NA, 2, NA, 4), u_fixed = c(10, 20, 30, 40))
  # 資料裡已經有 u_fixed，而且概似讀它
  m <- jaba_model({
    s ~ half_normal(1)
    u ~ normal(0, s, dim = J) |> fix(known, as_data = TRUE)
    y ~ normal(u + u_fixed, 1, observed = TRUE)
  })
  st <- jaba_to_stan(m, dt)
  py <- jaba_to_pymc(m, dt)
  for (r in list(st, py)) {
    expect_equal(as.numeric(r$data$u_fixed), dt$u_fixed)
    expect_equal(as.numeric(r$data$u_fixed2), 1:4)
  }
  expect_match(st$code, "u_fixed2 ~ normal(0.0, s);", fixed = TRUE)
  expect_match(st$code, "y ~ normal(u + to_vector(u_fixed), 1.0);", fixed = TRUE)
  expect_match(py$code, "pm.Normal(\"u_fixed2\", mu=0.0, sigma=s, observed=u_fixed2)", fixed = TRUE)
  expect_match(py$code, "mu=u + data_u_fixed", fixed = TRUE)
  # 固定值自己叫 u_fixed，別處沒有讀
  m2 <- jaba_model({
    s ~ half_normal(1)
    u ~ normal(0, s, dim = J) |> fix(u_fixed, as_data = TRUE)
    y ~ normal(u, 1, observed = TRUE)
  })
  expect_equal(as.numeric(jaba_to_pymc(m2, dt)$data$u_fixed2), dt$u_fixed)
  # 其他自己產生的名稱
  own <- c("u_fix_val", "u_free_idx", "u_held_idx", "u_src_idx", "u_free", "n_free_u")
  m3 <- jaba_model({
    s ~ half_normal(1)
    u ~ normal(0, s, dim = J) |> fix(part, as_data = TRUE) |> tie(c("a", NA, "a", NA))
    y ~ normal(u + u_fix_val + u_free_idx + u_held_idx + u_src_idx + u_free + n_free_u, 1, observed = TRUE)
  })
  d3 <- c(dt, stats::setNames(lapply(1:5, \(k) k * 10 + 1:4), own[1:5]), list(n_free_u = 7))
  for (f in list(jaba_to_stan, jaba_to_pymc)) {
    r <- f(m3, d3)
    for (v in own) expect_equal(as.numeric(r$data[[v]]), as.numeric(d3[[v]]), info = v)
    expect_true(all(c("u_fix_val2", "u_free_idx2", "u_src_idx2") %in% names(r$data)))
  }
  # 模式裡的變數叫 u_free
  m4 <- jaba_model({
    u_free ~ normal(0, 1)
    u ~ normal(u_free, 1, dim = J) |> fix(part)
    y ~ normal(u, 1, observed = TRUE)
  })
  expect_match(jaba_to_stan(m4, dt)$code, "u_free2 ~ normal(u_free, 1.0);", fixed = TRUE)
  expect_match(jaba_to_pymc(m4, dt)$code, "u_free2 = pm.Normal(\"u_free2\", mu=u_free", fixed = TRUE)
  # 沒有換名稱的地方：名稱重複時停，不蓋掉
  m5 <- jaba_model({
    s ~ half_normal(1)
    u_y <- 2 * s
    y ~ asymmetric_laplace(0, u_y, 0.5, observed = TRUE)
  })
  expect_error(jaba_to_pymc(m5, dt), "needs the name `u_y`", fixed = TRUE)
  m6 <- jaba_model({
    s ~ half_normal(1)
    mu_y ~ normal(0, s)
    y ~ normal(mu_y + known, s, observed = TRUE) |> censor(upper = 4)
  })
  expect_error(jaba_to_stan(m6, dt), "needs the name `mu_y`", fixed = TRUE)
})

test_that("the writers take one SD or mean per row or column of a matrix with fix()", {
  Lf <- matrix(c(1, NA, NA, 0, NA, NA), 3, 2)
  dt <- list(I = 3L, K = 2L, i = rep(1:3, 2), k = rep(1:2, each = 3), y = rnorm(6), Lf = Lf, M = matrix(1:6 / 10, 3))
  m <- jaba_model({
    s ~ half_normal(1, dim = K)
    b ~ normal(0, 1, dim = I)
    L ~ normal(b, s, dim = c(I, K)) |> fix(Lf, as_data = TRUE)
    y ~ normal(L[i, k], 1, observed = TRUE)
  })
  st <- jaba_to_stan(m, dt)
  expect_match(st$code, "L_free ~ normal((b)[L_free_r], (s)[L_free_c]);", fixed = TRUE)
  expect_match(st$code, "L_fixed ~ normal((b)[L_held_r], (s)[L_held_c]);", fixed = TRUE)
  expect_equal(as.numeric(st$data$L_held_c), c(1, 2))
  py <- jaba_to_pymc(m, dt)
  expect_match(py$code, "mu=(b)[L_free_r], sigma=(s)[L_free_c], shape=4)", fixed = TRUE)
  expect_equal(as.numeric(py$data$L_free_r), c(1, 2, 1, 2))
  m2 <- jaba_model({
    s ~ half_normal(1)
    L ~ normal(M, s, dim = c(I, K)) |> fix(Lf)
    y ~ normal(L[i, k], 1, observed = TRUE)
  })
  expect_match(jaba_to_stan(m2, dt)$code, "normal(gather2(M, L_free_r, L_free_c), s)", fixed = TRUE)
  expect_match(jaba_to_pymc(m2, dt)$code, "mu=(data_M)[L_free_r, L_free_c]", fixed = TRUE)
  # 兩軸一樣長：和 dsl_translate() 一樣，要有軸名
  m3 <- jaba_model({
    s ~ half_normal(1, dim = K)
    L ~ normal(0, s, dim = c(K, K)) |> fix(matrix(NA, 2, 2))
    y ~ normal(L[k, k], 1, observed = TRUE)
  })
  m4 <- jaba_model({
    s ~ half_normal(1, dim = c(row = K))
    L ~ normal(0, s, dim = c(row = K, col = K))
    y ~ normal(L[k, k], 1, observed = TRUE)
  })
  for (f in list(jaba_to_stan, jaba_to_pymc, dsl_translate)) expect_error(f(m3, dt), "axis|axes")
  expect_match(jaba_to_pymc(m4, dt)$code, "sigma=(s)[:, None]", fixed = TRUE)
  expect_match(jaba_to_stan(m4, dt)$code, "to_vector(L) ~ normal(0.0, to_vector(rep_matrix(s, 2)));", fixed = TRUE)
})

test_that("held$unknown looks at the elements that the prior of the fixed elements reads", {
  unk <- function(e, more = list()) dsl_translate(eval(call("jaba_model", e)), c(d, more))$held$u$unknown
  e <- quote({
    s ~ half_normal(1, dim = 2) |> fix(c(1, NA))
    u ~ normal(0, s[1], dim = J) |> fix(m12)
    y ~ normal(u[g], s[2], observed = TRUE)
  })
  expect_identical(unk(e), character())
  e[[3]][[3]][[2]][[3]] <- quote(s[2])
  expect_identical(unk(e), "s")
  # 索引向量：只看固定的元素讀到哪一個
  h <- rep(1:2, c(8, 4))
  e[[3]] <- quote(u ~ normal(0, s[h], dim = J) |> fix(fv))
  expect_identical(unk(e, list(h = h)), character())
  expect_identical(unk(e, list(h = 3L - h)), "s")
  # 經過決定性的量
  e <- quote({
    s ~ half_normal(1, dim = 2) |> fix(c(1, NA))
    k <- 2 * s[1]
    u ~ normal(0, k, dim = J) |> fix(m12)
    y ~ normal(u[g], s[2], observed = TRUE)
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
    Y ~ multi_normal(c(0, 0, 0), sd = exp(m - mean(m)), corr = S, observed = TRUE)
  }), list(Y = Y, S = S))
  sg <- exp(m - mean(m))
  expect_equal(a$lp(m = m), ln(m) + sum(apply(Y, 1, lmvn, 0, diag(sg) %*% S %*% diag(sg))))
})
