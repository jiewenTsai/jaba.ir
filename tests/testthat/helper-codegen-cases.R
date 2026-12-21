# jaba_to_stan()／jaba_to_pymc() 測試用的 6 個模式與模擬資料（2PL、旗艦型 c、GRM、Poisson GLMM、MNLFA、觀察變項 DSEM；取自 jaba2ppl 原型的 cases.R）
j2p_cases <- function() {
  out <- list()

  # T1 2PL
  set.seed(1); N <- 300L; J <- 10L
  th <- rnorm(N); a <- exp(rnorm(J, 0, 0.3)); b <- rnorm(J)
  p <- rep(1:N, J); it <- rep(1:J, each = N)
  out$t1_2pl <- list(
    model = jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
      y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
    }),
    data = list(N = N, J = J, person = p, item = it, y = rbinom(N * J, 1, plogis(a[it] * th[p] - b[it]))),
    pars = c(sprintf("a[%d]", 1:3), sprintf("b[%d]", 1:3)))

  # T2 旗艦型 c（縮小到 N = 150）
  set.seed(2); N <- 150L; J <- 6L; Tt <- 6L; tt <- (seq_len(Tt) - 1) / (Tt - 1)
  Sg <- matrix(c(1, 0.15, 0.15, 0.25), 2); eta <- matrix(rnorm(N * 2), N) %*% chol(Sg)
  tau <- rnorm(Tt, 0, 0.4); bb <- seq(-1, 1, length.out = J)
  g <- expand.grid(person = seq_len(N), item = seq_len(J), occ = seq_len(Tt))
  y <- rbinom(nrow(g), 1, plogis(eta[g$person, 1] + eta[g$person, 2] * tt[g$occ] + 0.5 * tt[g$occ] + tau[g$occ] - bb[g$item]))
  out$t2_flagc <- list(
    model = jaba_model({
      S ~ lkj_corr(eta = 2, dim = K)
      sd_eta ~ lognormal(0, 0.5, dim = K)
      gam ~ normal(0, 3)
      b ~ normal(0, 3, dim = J)
      sd_t ~ pc_sd(1, 0.01)
      tau ~ normal(0, sd_t, dim = Tt) |> laplace()
      eta ~ multi_normal(zero, sd = sd_eta, corr = S, dim = N) |> quadrature(points = 5)
      y ~ bernoulli(logit = eta[person, 1] + eta[person, 2] * tt[occ] + gam * tt[occ] + tau[occ] - b[item], observed = TRUE)
    }),
    data = list(y = y, person = g$person, item = g$item, occ = g$occ, tt = tt, N = N, J = J, Tt = Tt, K = 2L, zero = c(0, 0)),
    pars = c("sd_eta[1]", "sd_eta[2]", "gam", "sd_t", "b[1]"))

  # T3 GRM（每題各自的有序切點）
  set.seed(3); N <- 300L; J <- 6L; C <- 4L
  th <- rnorm(N); a <- exp(rnorm(J, 0, 0.3)); cuts <- t(replicate(J, sort(rnorm(C - 1))))
  p <- rep(1:N, J); it <- rep(1:J, each = N)
  yy <- vapply(seq_along(p), \(k) {
    pr <- plogis(cuts[it[k], ] - a[it[k]] * th[p[k]])
    sum(runif(1) > c(pr, 1)) + 1L
  }, integer(1))
  yy <- pmin(yy, C)
  out$t3_grm <- list(
    model = jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      cut ~ normal(0, 2, dim = c(J, Km1)) |> ordered(axis = 2)
      theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
      y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cut[item, ], observed = TRUE)
    }),
    data = list(N = N, J = J, Km1 = C - 1L, person = p, item = it, y = yy),
    pars = c("a[1]", "a[2]", "cut[1,1]", "cut[1,3]"))

  # T4 Poisson GLMM
  set.seed(4); G <- 40L; n <- 10L; gg <- rep(1:G, each = n); x <- rnorm(G * n); u <- rnorm(G, 0, 0.6)
  out$t4_pois <- list(
    model = jaba_model({
      b0 ~ normal(0, 2)
      b1 ~ normal(0, 2)
      s_u ~ half_normal(1)
      u ~ normal(0, s_u, dim = G) |> laplace()
      y ~ poisson(log = b0 + b1 * x + u[g], observed = TRUE)
    }),
    data = list(G = G, g = gg, x = x, y = rpois(G * n, exp(0.3 + 0.5 * x + u[gg]))),
    pars = c("b0", "b1", "s_u"))

  # T5 MNLFA（1 因素，平均／變異數調節與 DIF）
  set.seed(5); N <- 500L; J <- 6L
  x1 <- rnorm(N); x2 <- rbinom(N, 1, 0.5)
  la <- log(c(1, 1.2, 0.9, 1.4, 1.1, 0.8)); bj <- seq(-1, 1, length.out = J)
  et <- 0.4 * x1 - 0.5 * x2 + exp(0.25 * x1 - 0.3 * x2) * rnorm(N)
  p <- rep(1:N, J); it <- rep(1:J, each = N)
  ind1 <- as.numeric(1:J == 1)
  yy <- rbinom(N * J, 1, plogis(exp(la[it]) * et[p] - (bj[it] + 0.6 * x2[p] * ind1[it])))
  out$t5_mnlfa <- list(
    model = jaba_model({
      la ~ normal(0, 1, dim = J)
      b ~ normal(0, 2, dim = J)
      g ~ normal(0, 2, dim = 2)
      v ~ normal(0, 1, dim = 2)
      db ~ normal(0, 2)
      theta ~ normal(0, 1, dim = N) |> quadrature(points = 15)
      y ~ bernoulli(logit = exp(la[item]) * (g[1] * x1[person] + g[2] * x2[person] +
                      exp(v[1] * x1[person] + v[2] * x2[person]) * theta[person]) -
                      (b[item] + db * x2[person] * ind1[item]), observed = TRUE)
    }),
    data = list(N = N, J = J, person = p, item = it, x1 = x1, x2 = x2, ind1 = ind1, y = yy),
    pars = c("g[1]", "g[2]", "v[1]", "v[2]", "db"))

  # T6 觀察變項 DSEM（隨機平均、AR、對數殘差 SD）
  set.seed(6); N <- 100L; Tn <- 30L
  U <- matrix(rnorm(N * 3), N) %*% chol(matrix(c(1, .3, -.2, .3, 1, .1, -.2, .1, 1), 3))
  mu <- U[, 1]; ph <- 0.3 + 0.15 * U[, 2]; sg <- exp(0.4 * U[, 3])
  Y <- matrix(0, N, Tn)
  for (i in 1:N) { Y[i, 1] <- mu[i] + rnorm(1, 0, sg[i]); for (t in 2:Tn) Y[i, t] <- mu[i] + ph[i] * (Y[i, t - 1] - mu[i]) + rnorm(1, 0, sg[i]) }
  out$t6_dsem <- list(
    model = jaba_model({
      m0 ~ normal(0, 2)
      p0 ~ normal(0, 0.5)
      ls0 ~ normal(0, 1)
      s_mu ~ lognormal(0, 0.5)
      s_phi ~ lognormal(-1.5, 0.5)
      s_ls ~ lognormal(-1, 0.5)
      R ~ lkj_corr(eta = 2, dim = K)
      u ~ multi_normal(zero, cov = R, dim = N) |> quadrature(points = 5)
      y ~ normal(m0 + s_mu * u[person, 1] + (p0 + s_phi * u[person, 2]) * (ylag - m0 - s_mu * u[person, 1]),
                 exp(ls0 + s_ls * u[person, 3]), observed = TRUE)
    }),
    data = list(N = N, K = 3L, zero = c(0, 0, 0), person = rep(1:N, each = Tn - 1L),
                y = as.numeric(t(Y[, -1])), ylag = as.numeric(t(Y[, -Tn]))),
    pars = c("m0", "p0", "ls0", "s_mu", "s_phi", "s_ls"))
  out
}
