# R 內嵌語法（2026-12-06 起匯出 jaba_model()）：PyMC／Stan 風格的向量化寫法 → IR 的敘述（標準形式的分配）→ IR
# 敘述用 IR 的標準參數直接寫（dnorm(mean = , sd = )、dwish(df = , scale = )），不經過 BUGS 的位置參數與
# 精確度寫法；bugs_ir() 對已是標準形式的分配不再換算
#
#   model_2pl <- jaba_model({
#     a ~ lognormal(0, 1, dim = n_item)
#     b ~ normal(0, 2, dim = n_item)
#     theta ~ normal(0, 1, dim = n_person) |> quadrature()
#     eta <- a[item] * (theta[person] - b[item])
#     y ~ bernoulli(logit = eta)
#   })
#   fit <- jaba(model_2pl, data = list(y = , item = , person = , n_item = , n_person = ))
#
# 敘述：
# - x ~ 分配(..., dim = n)：隨機變數。x 在 data 裡是觀測值，否則是未知數（同 BUGS、Stan、Turing）；
#   dim 省略是一個，單變量分配可給 dim = c(n, k)
# - x ~ 分配(...) |> quadrature(points =)／grid(nodes =)／laplace()／enumerate()／vi()：未知數，並指定怎麼積掉
# - x ~ 分配(...) |> cut(se =)：模組化估計（cut.R）。x 只由測量模組決定，內部分兩步：先估 x，再固定 x 估其餘參數；
#   method = "ml"：se = "auto"（預設，依獨立單位數選）、"corrected"（兩步修正 SE）、"sandwich"（堆疊三明治）、"md"（三明治加 Mancl–DeRouen 修正）或 "naive"；
#   method = "bayes"：cut 後驗，cut(draws =, feedback =, seed =)；
#   cut(from = y[cond])（jaba.torch 加的，jaba 沒有）：模組 1 只用這些觀測與列，其餘用到 x 的觀測只進第二步
# - x <- 式子：決定性
# 不能寫 for 迴圈：每個敘述是向量化的。n 列的敘述翻成 for (i in 1:n)，
# 式子裡長度 n 的名稱加上 [i]（a[item] 變成 a[item[i]]、lambda[item, 2] 變成 lambda[item[i], 2]），長度 1 的不動
#
# 多變量分配（multi_normal、dirichlet、categorical 的 p、wishart、inv_wishart）的向量與矩陣引數：
# 名稱代表整個向量或矩陣（mu → mu[1:K]）；每列一個向量寫 mu[g, ]（→ mu[g[i], 1:K]）；
# 只用到資料的式子（rep(1, K)、diag(2)）先算出來，當成常數
# 序列（ar1、random_walk）翻成第一期加上 for (t in 2:T) 的遞迴
#
# 心計常用：ordered_logistic／ordered_probit(eta, cut[item, ])（GRM）、partial_credit(eta, steps[item, ], disc =)
# （PCM／GPCM）、bernoulli(probit =)（常態肩形）、dim = c(n, K) 的引數依長度對到列或欄（alpha ~ bernoulli(pk, ...)）、
# 彙總函數裡的整列 prod(alpha[person, ]^Q[item, ])（DINA）、inprod(a[item, ], theta[person, ])（補償型 MIRT）。
# 反應類別是 1..K
# - ordered_probit(mu[g], cut, scale = s[g])：HETOP（eta 和切點都除以 scale）
# - partial_credit(eta, b[item, ], disc = a[item, ])：disc 是整列時為 TPPCM（每個步驟各自的鑑別度）
# - categorical(logit = a[item, ] * theta[person] + c[item, ])：名義反應模式（每個類別一個 logit）
# - shash(mu, sigma, skew, tail)、asymmetric_laplace(mu, sigma, p)：SHASH 殘差與第 p 分位數迴歸
# - R ~ lkj_corr(eta, dim = K)：相關矩陣（對角為 1），由典型偏相關建 Cholesky，再接 multi_normal(cov = R)
# - y ~ 分配(...) |> censor(lower =, upper =)：設限資料（例如作答時間上限）；y 不能有 NA
# - negative_binomial(mu 或 log =, phi)、zero_inflated_poisson(mu 或 log =, zi)、weibull(shape, scale)、
#   logistic(mu, s)、beta_proportion(mu, phi)：計數、存活（可接 censor()）、比例
# - cls ~ categorical(logit = k01 * (g0 + g1 * z), dim = n) |> enumerate()：潛在類別迴歸
#   （k01 = c(0, 1) 是長度 K 的資料向量；式子裡長度 K 的名稱是整個向量，長度 n 的加 [i]）
# - X %*% beta：每列 inprod(X[列, ], beta)；彙總函數（sum、inprod …）裡的名稱是整個向量
# - 敘述的順序不影響意思（依相依關係排序）；translated code 用不到的 data 會略過
#
# R 剖析時就把 x |> f(m) 改寫成 f(x, m)，所以這裡看到的是 quadrature(分配, points = 15)

#' Write a model in the embedded R syntax
#'
#' The statements are vectorized, in the style of PyMC and Stan: no `for` loops.
#' A statement with `dim = n` runs over `1:n`, and names of length `n` in its
#' expressions are indexed by `i` (`b[item]` becomes `b[item[i]]`). The order of
#' the statements does not matter.
#'
#' * `x ~ dist(..., dim = n)`: a random variable. `x` is observed when it is in
#'   `data`, otherwise unknown.
#' * `x ~ dist(...) |> quadrature(points =)`, `|> grid(nodes =)`, `|> laplace()`,
#'   `|> enumerate()` or `|> vi()`: an unknown, and how it is integrated out. The
#'   usual split for psychometric models: person abilities by quadrature,
#'   effects with much information (schools, raters) by Laplace, the rest in the
#'   outer layer (ML or ELGM). `quadrature()` is adaptive Gauss-Hermite
#'   quadrature for any number of correlated elements per unit; without
#'   `points` it uses 10 per dimension for units of up to 3 dimensions, 7 for
#'   4, and 4 from 5 on (at most about 5,000 points per unit up to 6
#'   dimensions). `grid()` keeps a fixed grid: from 3 dimensions per unit it is
#'   much slower, and standard errors come from differences of the gradient.
#' * `x ~ dist(...) |> cut()`: modular (two-step) estimation. `x` is estimated
#'   from the measurement part only, then fixed while the rest is estimated.
#'   With `method = "ml"`, `cut(se =)` is `"auto"` (default; see below),
#'   `"corrected"` (two-step corrected SEs), `"sandwich"` (stacked sandwich), `"md"` (the sandwich with
#'   the Mancl and DeRouen (2001) bias correction, for few independent units)
#'   or `"naive"`; see also [jaba_pbmi()]. Both steps use the same data, so the errors of the two
#'   steps can partly cancel: in a two-factor SEM simulation (`bench/modular`
#'   in the source) the corrected SEs were 11 to 24% too large and the naive
#'   ones 4 to 11% too large, while the sandwich was within 4% (with 200 or 500
#'   persons; with few independent units the sandwich tends to be too small,
#'   which `"md"` corrects: with 30 schools, sandwich 0.066, `"md"` 0.075,
#'   [jaba_pbmi()] 0.074; it takes about twice as long as `"sandwich"`). In a
#'   simulation with 20 or 40 schools `"md"` gave 95% intervals close to
#'   nominal, but with 10 schools it was far too large: print() reports the
#'   largest unit leverage when it is above 0.75. `"auto"` follows these
#'   results: 100 or more independent units, `"sandwich"`; 20 to 99, `"md"`,
#'   falling back to `"corrected"` when the largest leverage is above 0.75;
#'   fewer than 20, `"corrected"`, and print() suggests [jaba_pbmi()].
#'   The measurement part gives each latent variable its own scale: with all
#'   loadings free, a standard normal for its marginal distribution, so a
#'   regression slope on it is in those units (a true slope of 0.4 between two
#'   unit-variance-residual factors comes out near 0.4 / sqrt(1 + 0.4^2)). To
#'   keep the units of a marker indicator, fix its loading first:
#'   `lambda ~ normal(0, 10, dim = J) |> fix(c(1, NA, NA, 1, NA, NA)) |> cut()`,
#'   and give the latent variables free SDs. Do not cut the model of a
#'   covariate whose missing values depend on the outcome: the cut parameters
#'   then come from the observed covariate values alone, and the regression
#'   coefficients stay biased as n grows (in a simulation with n = 5000, a
#'   slope bias of -0.012, about 0.70 SD; with missing completely at random
#'   there was no bias). With `method = "bayes"`, the cut posterior, with
#'   `cut(draws =, feedback =, seed =)`.
#'
#'   `cut(from = y)`, `cut(from = y[cond])` or `cut(from = c(y1, y2[cond]))`
#'   (jaba.torch only; jaba has no `from`): the measurement module uses only
#'   these observed variables, and of `y[cond]` only the values where `cond`
#'   (evaluated in `data`) is `TRUE`. Every other observation that uses the cut
#'   parameters enters stage 2 only, with the cut parameters fixed. Use it when
#'   the cut parameters were calibrated in another sample, for example item
#'   parameters from a calibration group, while a pilot group answered the same
#'   items in the same variable: `a ~ lognormal(0, 1, dim = J) |>
#'   cut(from = y[cohort == 1])`. Write `from` once (the other `cut()`s share
#'   it). Selecting rows needs `y` to be a vector whose statement uses data and
#'   parameters directly (no deterministic statement); data vectors with one
#'   value per row of `y` (such as `person`, `item`) are subset with it.
#'   Latent elements seen only in the other rows stay in the measurement module
#'   with no data, which costs time but does not change the estimates.
#' * `x <- expression`: deterministic.
#'
#' Distributions use the parameter names of PyMC and Stan (`normal(mu, sigma)`,
#' `bernoulli(logit =)`, `ordered_logistic(eta, cut)`, `partial_credit()`,
#' `multi_normal(mu, cov =)`, ...).
#'
#' @param expr A `{ ... }` block of statements.
#' @return An object of class `jaba_dsl`, accepted by [jaba()] and by the
#'   estimators ([jaba_ml()], [jaba_elgm()], [jaba_mcmc()], [jaba_vi()]).
#' @examples
#' set.seed(1)
#' n_person <- 200
#' n_item <- 5
#' theta0 <- rnorm(n_person)
#' b0 <- seq(-1, 1, length.out = n_item)
#' person <- rep(seq_len(n_person), times = n_item)
#' item <- rep(seq_len(n_item), each = n_person)
#' y <- rbinom(n_person * n_item, 1, plogis(theta0[person] - b0[item]))
#' rasch <- jaba_model({
#'   b ~ normal(0, 5, dim = n_item)
#'   sigma ~ half_normal(2)
#'   theta ~ normal(0, sigma, dim = n_person) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item])
#' })
#' \donttest{
#' fit <- jaba(rasch, data = list(y = y, person = person, item = item,
#'   n_person = n_person, n_item = n_item), method = "ml")
#' fit
#' }
#' @export
jaba_model <- function(expr) {
  structure(list(expr = substitute(expr), env = parent.frame()), class = "jaba_dsl")
}

#' Define a jaba model blueprint
#'
#' @param expr A `{ ... }` model block.
#' @return A `jaba_dsl` object.
#' @export
jaba <- function(expr) {
  structure(list(expr = substitute(expr), env = parent.frame()), class = "jaba_dsl")
}

# 分配：引數名稱（PyMC／Stan 的名稱，依位置順序）、哪些引數是向量（vec）或矩陣（mat）、
# 每次抽出的形狀（out：scalar 一個數、vector 長度 K、matrix K × K、series 一條長度 T 的序列），
# 以及翻成 IR 標準形式分配的函數（ir；引數是已翻好的式子）
dsl_dists <- list(
  normal = list(args = c("mu", "sigma"), ir = \(a) call("dnorm", mean = a$mu, sd = a$sigma)),
  lognormal = list(args = c("mu", "sigma"), ir = \(a) call("dlnorm", meanlog = a$mu, sdlog = a$sigma)),
  half_normal = list(args = "sigma", ir = \(a) call("T", call("dnorm", mean = 0, sd = a$sigma), 0, Inf)),
  student_t = list(args = c("nu", "mu", "sigma"), ir = \(a) call("dt", df = a$nu, mu = a$mu, sigma = a$sigma)),
  exponential = list(args = "lam", ir = \(a) call("dexp", rate = a$lam)),
  pc_sd = list(args = c("u", "alpha"), ir = \(a) call("dpc_sd", u = a$u, alpha = a$alpha %||% 0.01)),
  pc_prec = list(args = c("u", "alpha"), ir = \(a) call("dpc_prec", u = a$u, alpha = a$alpha %||% 0.01)),
  flat = list(args = character(0), ir = \(a) call("dflat")),
  half_flat = list(args = character(0), ir = \(a) call("dhalfflat")),
  gamma = list(args = c("alpha", "beta"), ir = \(a) call("dgamma", shape = a$alpha, scale = call("/", 1, a$beta))),
  beta = list(args = c("alpha", "beta"), ir = \(a) call("dbeta", shape1 = a$alpha, shape2 = a$beta)),
  uniform = list(args = c("lower", "upper"), ir = \(a) call("dunif", min = a$lower, max = a$upper)),
  bernoulli = list(args = c("p", "logit", "probit"), ir = \(a) call("dbern", prob = dsl_prob(a, "bernoulli"))),
  binomial = list(args = c("n", "p", "logit", "probit"), ir = \(a) call("dbin", prob = dsl_prob(a, "binomial"), size = a$n)),
  # 序位反應（GRM、累積 logit／probit）：類別 1..K，P(y <= k) = F(cutpoints[k] - eta)
  # scale =（HETOP、異質序位）：P(y <= k) = F((cutpoints[k] - eta) / scale)
  ordered_logistic = list(args = c("eta", "cutpoints", "scale"), vec = "cutpoints",
    ir = \(a) dsl_ord("dordlogit", a)),
  ordered_probit = list(args = c("eta", "cutpoints", "scale"), vec = "cutpoints",
    ir = \(a) dsl_ord("dordprobit", a)),
  # 部分給分（PCM；給 disc 就是 GPCM）：類別 1..K，log P(y = k) ∝ sum_{h < k} disc * (eta - steps[h])；
  # disc 是整列（a[item, ]）時每個步驟一個斜率（TPPCM）
  partial_credit = list(args = c("eta", "steps", "disc"), vec = "steps", vec_maybe = "disc",
    ir = \(a) call(if (dsl_has_range(a$disc)) "dtppcm" else "dpcm", eta = a$eta, cut = a$steps, disc = a$disc %||% 1)),
  # sinh-arcsinh（Jones & Pewsey 2009）：skew 偏態（0 對稱）、tail 尾部（1 常態，< 1 厚尾）
  shash = list(args = c("mu", "sigma", "skew", "tail"),
    ir = \(a) call("dshash", mu = a$mu, sigma = a$sigma, nu = a$skew %||% 0, tau = a$tail %||% 1)),
  # 非對稱 Laplace（分量迴歸的工作概似）：mu 是 p 分量
  asymmetric_laplace = list(args = c("mu", "sigma", "p"), ir = \(a) call("dald", mu = a$mu, sigma = a$sigma, tau = a$p)),
  poisson = list(args = c("mu", "log"), ir = \(a) {
    dsl_one_of(a, c("mu", "log"), "poisson")
    call("dpois", lambda = if (is.null(a$log)) a$mu else call("exp", a$log))
  }),
  # 負二項（Stan 的 neg_binomial_2、glm.nb 的 theta）：平均 mu，變異數 mu + mu^2 / phi
  negative_binomial = list(args = c("mu", "phi", "log"), ir = \(a) {
    dsl_one_of(a, c("mu", "log"), "negative_binomial")
    mu <- if (is.null(a$log)) a$mu else call("exp", a$log)
    call("dnegbin", prob = call("/", a$phi, call("+", a$phi, mu)), size = a$phi)
  }),
  # 零膨脹 Poisson：zi 是結構零的機率
  zero_inflated_poisson = list(args = c("mu", "zi", "log"), ir = \(a) {
    dsl_one_of(a, c("mu", "log"), "zero_inflated_poisson")
    call("dzipois", lambda = if (is.null(a$log)) a$mu else call("exp", a$log), zi = a$zi)
  }),
  # Weibull（R 的 shape、scale；survreg 的 scale = 1 / shape、截距 = log(scale)）
  weibull = list(args = c("shape", "scale"), ir = \(a) call("dweib", shape = a$shape, scale = a$scale)),
  logistic = list(args = c("mu", "s"), ir = \(a) call("dlogis", location = a$mu, scale = a$s)),
  # Beta 迴歸（betareg、glmmTMB 的 beta_family）：平均 mu、精準度 phi
  beta_proportion = list(args = c("mu", "phi"), ir = \(a) {
    call("dbeta", shape1 = call("*", a$mu, a$phi), shape2 = call("*", call("-", 1, a$mu), a$phi))
  }),
  # 類別：p = 機率（會正規化），或 logit = 每個類別的 logit（nominal response model、多項 logit）
  categorical = list(args = c("p", "logit"), vec = c("p", "logit"), ir = \(a) {
    dsl_one_of(a, c("p", "logit"), "categorical")
    if (is.null(a$logit)) call("dcat", prob = a$p) else call("dcatlogit", z = a$logit)
  }),
  # 相關矩陣（LKJ；Lewandowski et al. 2009）：R ~ lkj_corr(eta, dim = K)，用典型偏相關（CPC）建構，見 dsl_lkj()
  lkj_corr = list(args = "eta", out = "corr"),
  dirichlet = list(args = "alpha", vec = "alpha", out = "vector", ir = \(a) call("ddirch", alpha = a$alpha)),
  multi_normal = list(args = c("mu", "cov", "prec"), vec = "mu", mat = c("cov", "prec"), out = "vector", ir = \(a) {
    dsl_one_of(a, c("cov", "prec"), "multi_normal")
    call("dmnorm", mean = a$mu, cov = if (is.null(a$cov)) call("inverse", a$prec) else a$cov)
  }),
  # Stan 的 wishart(nu, Sigma)、inv_wishart(nu, Sigma)：Sigma 是尺度矩陣
  wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix", ir = \(a) call("dwish", df = a$nu, scale = a$Sigma)),
  inv_wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix",
    ir = \(a) call("dinvwish", df = a$nu, scale = a$Sigma)),
  # 自訂對數概似（SAS NLMIXED 的 general(ll)）：y ~ loglik(每列的對數密度式子)；只用在觀測值
  loglik = list(args = "ll", ir = \(a) call("dloglik", ll = a$ll)),
  # 平穩的 AR(1)，平均 0：第一期 N(0, sigma / sqrt(1 - rho^2))，之後 N(rho * x[t - 1], sigma)
  ar1 = list(args = c("rho", "sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = call("/", a$sigma, call("sqrt", call("-", 1, call("^", a$rho, 2))))),
    step = \(a, prev) call("dnorm", mean = call("*", a$rho, prev), sd = a$sigma))),
  # 隨機漫步：第一期 N(0, init_sigma)，之後 N(x[t - 1], sigma)
  random_walk = list(args = c("sigma", "init_sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = a$init_sigma),
    step = \(a, prev) call("dnorm", mean = prev, sd = a$sigma)))
)

dsl_one_of <- function(a, nms, dist) {
  given <- !vapply(nms, \(x) is.null(a[[x]]), logical(1))
  if (sum(given) != 1) {
    stop(sprintf("jaba_model: %s() needs exactly one of %s", dist, paste0(nms, " =", collapse = " and ")), call. = FALSE)
  }
}

# 機率參數：p =、logit =、probit = 擇一（寫成 ilogit()／phi()，jaba 會在 logit／probit 尺度上計算）
dsl_prob <- function(a, dist) {
  dsl_one_of(a, c("p", "logit", "probit"), dist)
  if (!is.null(a$logit)) return(call("ilogit", a$logit))
  if (!is.null(a$probit)) return(call("phi", a$probit))
  a$p
}

# 序位分配加 scale：eta 和切點都除以 scale
dsl_ord <- function(dist, a) {
  if (is.null(a$scale)) return(call(dist, eta = a$eta, cut = a$cutpoints))
  call(dist, eta = call("/", a$eta, a$scale), cut = call("/", a$cutpoints, a$scale))
}

dsl_has_range <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name(":"))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_range(x), logical(1)))
}

dsl_has_empty <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name("[")) && any(vapply(as.list(e)[-(1:2)], dsl_is_empty, logical(1)))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_empty(x), logical(1)))
}

# 列內的彙總函數：引數裡可以寫整列 x[rows, ]（翻成 x[rows[i], 1:K]），例如 DINA 的
# prod(alpha[person, ]^Q[item, ])、補償型 MIRT 的 inprod(a[item, ], theta[person, ])
dsl_reducers <- c("inprod", "sum", "prod", "max", "min", "mean")

# 這個呼叫是不是彙總：min()、max() 只有一個引數時才是（max(v[person, ])），
# 兩個以上引數時照 BUGS 逐元素算（max(0, x)）
dsl_is_reducer <- function(e) {
  if (!is.call(e) || !is.name(e[[1]])) return(FALSE)
  fn <- as.character(e[[1]])
  fn %in% dsl_reducers && !(fn %in% c("min", "max") && length(e) > 2)
}

# 常用 R 函數名 → BUGS 名稱
dsl_fun_alias <- c(inv_logit = "ilogit", plogis = "ilogit", pnorm = "phi", Phi = "phi", qlogis = "logit")

dsl_rename_funs <- function(e, in_red = FALSE) {
  if (!is.call(e)) return(e)
  f <- e[[1]]
  if (is.name(f)) {
    fn <- as.character(f)
    if (fn %in% names(dsl_fun_alias)) e[[1]] <- as.name(dsl_fun_alias[[fn]])
    if (in_red && fn == "^") e[[1]] <- as.name("pow")
    in_red <- in_red || dsl_is_reducer(e)
  }
  if (identical(f, as.name("["))) return(e)
  for (k in seq_along(e)[-1]) e[[k]] <- dsl_rename_funs(e[[k]], in_red)
  e
}

# 積分方式：管線函數 → jaba() 的 latent 名稱與可給的引數
# - quadrature(points =)：自適應求積（sr_adaptive）；grid(nodes =)：固定格點（sr_grid）
# - laplace()：Laplace；enumerate()：離散變數逐一加總（marginalize）
# - vi(method =, q =, S =)：高斯變分近似（jaba_vi()）；目前要所有連續的潛在變數一起用
# integrate("quadrature"／"grid"／"laplace"／"sum") 是同義的舊寫法
dsl_methods <- list(
  quadrature = list(latent = "quadrature", args = "points"),
  grid = list(latent = "grid", args = "nodes"),
  laplace = list(latent = "laplace", args = character()),
  enumerate = list(latent = "sum", args = character()),
  vi = list(latent = "laplace", args = c("method", "q", "S"))
)
dsl_integrate_alias <- c(quadrature = "quadrature", grid = "grid", laplace = "laplace", sum = "enumerate")

# 管線的方法呼叫 → list(name, args)（引數還沒求值）
dsl_method <- function(m, name) {
  fn <- as.character(m[[1]])
  if (length(m) < 2) stop(sprintf("jaba_model: write `%s ~ dist(...) |> %s()`", name, fn), call. = FALSE)
  args <- as.list(m)[-(1:2)]
  if (fn == "integrate") {
    if (length(args) == 0L) return(list(name = "quadrature", args = list()))
    if (length(args) == 1L && identical(names(args), "points")) {
      return(list(name = "quadrature", args = args))
    }
    if (length(args) != 1 || !is.character(args[[1]]) || !args[[1]] %in% names(dsl_integrate_alias)) {
      stop(sprintf("jaba_model: integrate() takes points = ... or %s; or write |> quadrature(), |> laplace(), ...",
        paste0("\"", names(dsl_integrate_alias), "\"", collapse = ", ")), call. = FALSE)
    }
    return(list(name = dsl_integrate_alias[[args[[1]]]], args = list()))
  }
  spec <- dsl_methods[[fn]]
  nm <- names(args) %||% rep("", length(args))
  if (any(nm == "") || !all(nm %in% spec$args)) {
    takes <- if (length(spec$args) == 0) "no arguments" else paste0(spec$args, " =", collapse = ", ")
    stop(sprintf("jaba_model: %s() takes %s", fn, takes), call. = FALSE)
  }
  list(name = fn, args = args)
}

# 將單一 `obs ~ dist(...)` 或 `{ obs1 ~ dist1(...); obs2 ~ dist2(...) }` 轉成對數密度呼叫式子
dsl_mix_comp_expr <- function(comp, default_obs = NULL) {
  to_lpdf <- function(obs_sym, rhs) {
    if (!is.call(rhs) || !is.name(rhs[[1]]) || !as.character(rhs[[1]]) %in% names(dsl_dists)) {
      stop("jaba_model: mixture() component must be a distribution call: ", deparse1(rhs), call. = FALSE)
    }
    m <- dsl_match(rhs)
    m$args <- lapply(m$args, dsl_rename_funs)
    ir_call <- dsl_dists[[m$dist]]$ir(m$args)
    d_nm <- as.character(ir_call[[1]])
    d_args <- as.list(ir_call)[-1]
    if (identical(d_nm, "dbern") && is.call(d_args$prob)) {
      fn <- as.character(d_args$prob[[1]])
      if (identical(fn, "ilogit")) {
        d_nm <- "dbern_logit"; d_args <- list(eta = d_args$prob[[2]])
      } else if (identical(fn, "phi")) {
        d_nm <- "dbern_probit"; d_args <- list(eta = d_args$prob[[2]])
      } else if (identical(fn, "icloglog")) {
        d_nm <- "dbern_cloglog"; d_args <- list(eta = d_args$prob[[2]])
      }
    } else if (identical(d_nm, "dpois") && is.call(d_args$lambda) && identical(d_args$lambda[[1]], as.name("exp"))) {
      d_nm <- "dpois_log"; d_args <- list(log_lambda = d_args$lambda[[2]])
    }
    as.call(c(list(as.name(paste0("lpdf_", d_nm)), obs_sym), d_args))
  }
  if (!is.null(default_obs)) return(to_lpdf(default_obs, comp))
  if (is.call(comp) && identical(comp[[1]], as.name("~"))) {
    return(to_lpdf(comp[[2]], comp[[3]]))
  }
  if (is.call(comp) && identical(comp[[1]], as.name("{"))) {
    items <- as.list(comp)[-1]
    if (length(items) == 0L) stop("jaba_model: empty component block in mixture()", call. = FALSE)
    lps <- lapply(items, \(it) {
      if (!is.call(it) || !identical(it[[1]], as.name("~"))) {
        stop("jaba_model: each line in a mixture() block must be `obs ~ dist(...)`: ", deparse1(it), call. = FALSE)
      }
      to_lpdf(it[[2]], it[[3]])
    })
    return(Reduce(\(a, b) call("+", a, b), lps))
  }
  stop("jaba_model: mixture() component must be `obs ~ dist(...)` or `{ ... }`: ", deparse1(comp), call. = FALSE)
}

# 一個敘述 → list(kind = "stoch"／"determ", name, dist、args（依名稱對好）、dim, method, value)
# ~ 是隨機變數（在 data 裡就是觀測值，否則是未知數），<- 是決定性式子
dsl_statement <- function(s) {
  # 獨立對數概似敘述 loglik(expr)：免除虛擬資料 dummy，由編譯層自動補內部觀測佔位向量
  if (is.call(s) && identical(s[[1]], as.name("loglik"))) {
    if (length(s) != 2L) {
      stop("jaba_model: write standalone loglik(expr) with one log-likelihood expression", call. = FALSE)
    }
    return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE,
      dist = "loglik", args = list(ll = dsl_rename_funs(s[[2]])),
      dim = NULL, lower = NULL, upper = NULL, method = NULL, fix = NULL, censor = NULL))
  }
  # 聯合多結果混合敘述 mixture(w, { y ~ dist1; rt ~ dist2 }, { y ~ dist3; rt ~ dist4 })
  if (is.call(s) && identical(s[[1]], as.name("mixture"))) {
    if (length(s) != 4L) {
      stop("jaba_model: write mixture(weight, comp1, comp2) with a mixing weight and two components", call. = FALSE)
    }
    w_expr <- dsl_rename_funs(s[[2]])
    lp1 <- dsl_mix_comp_expr(s[[3]])
    lp2 <- dsl_mix_comp_expr(s[[4]])
    ll_expr <- call("log_mix", w_expr, lp1, lp2)
    return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE,
      dist = "loglik", args = list(ll = ll_expr),
      dim = NULL, lower = NULL, upper = NULL, method = NULL, fix = NULL, censor = NULL))
  }
  # 單一結果混合敘述 y ~ mixture(w, dist1(...), dist2(...))
  if (is.call(s) && identical(s[[1]], as.name("~")) && is.call(s[[3]]) && identical(s[[3]][[1]], as.name("mixture"))) {
    rhs <- s[[3]]
    if (length(rhs) != 4L) {
      stop("jaba_model: write y ~ mixture(weight, dist1(...), dist2(...))", call. = FALSE)
    }
    w_expr <- dsl_rename_funs(rhs[[2]])
    lp1 <- dsl_mix_comp_expr(rhs[[3]], default_obs = s[[2]])
    lp2 <- dsl_mix_comp_expr(rhs[[4]], default_obs = s[[2]])
    ll_expr <- call("log_mix", w_expr, lp1, lp2)
    return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE,
      dist = "loglik", args = list(ll = ll_expr),
      dim = NULL, lower = NULL, upper = NULL, method = NULL, fix = NULL, censor = NULL))
  }
  if (!is.call(s) || !(identical(s[[1]], as.name("<-")) || identical(s[[1]], as.name("~")))) {
    stop("jaba_model: each statement is `x ~ dist(...)` or `x <- expression`; for loops are not allowed ",
      "(write the statement vectorized): ", deparse1(s), call. = FALSE)
  }
  lhs <- s[[2]]
  if (!is.name(lhs)) stop("jaba_model: the left side must be a plain name, not ", deparse1(lhs), call. = FALSE)
  name <- as.character(lhs)
  rhs <- s[[3]]
  method <- NULL
  fix <- NULL
  # |> fix(值)：固定部分元素（NA 的元素照常估計），例如每個因素的第一個負荷量固定為 1
  if (is.call(rhs) && identical(rhs[[1]], as.name("fix"))) {
    if (length(rhs) != 3 || !is.null(names(rhs)[3]) && nzchar(names(rhs)[3])) {
      stop(sprintf("jaba_model: write `%s ~ dist(...) |> fix(values)`, NA for the elements to estimate", name), call. = FALSE)
    }
    fix <- rhs[[3]]
    rhs <- rhs[[2]]
  }
  # |> censor(lower =, upper =)：資料在界限上或超出界限的值只知道「至少／至多」（時間限制、偵測極限）
  censor <- NULL
  if (is.call(rhs) && identical(rhs[[1]], as.name("censor"))) {
    cargs <- as.list(rhs)[-(1:2)]
    if (length(cargs) == 0 || is.null(names(cargs)) || !all(names(cargs) %in% c("lower", "upper")) ||
        anyDuplicated(names(cargs))) {
      stop(sprintf("jaba_model: write `%s ~ dist(...) |> censor(lower =, upper =)` (one or both)", name), call. = FALSE)
    }
    censor <- cargs
    rhs <- rhs[[2]]
  }
  if (is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% c(names(dsl_methods), "integrate")) {
    method <- dsl_method(rhs, name)
    rhs <- rhs[[2]]
  }
  is_dist <- is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% names(dsl_dists)
  if (!is.null(fix) && !is.null(method)) {
    stop(sprintf("jaba_model: `%s` cannot be both fixed and integrated out", name), call. = FALSE)
  }
  if (identical(s[[1]], as.name("<-"))) {
    if (is_dist || !is.null(method) || !is.null(fix)) {
      stop(sprintf("jaba_model: a distribution is written with `~`: %s ~ %s", name, deparse1(s[[3]])), call. = FALSE)
    }
    return(list(kind = "determ", name = name, value = dsl_rename_funs(rhs)))
  }
  if (!is_dist) stop("jaba_model: the right side of `~` must be a distribution: ", deparse1(s), call. = FALSE)
  m <- dsl_match(rhs)
  m$args <- lapply(m$args, dsl_rename_funs)
  if (!is.null(censor) && (!is.null(method) || !is.null(fix))) {
    stop(sprintf("jaba_model: censor() is for observed data; `%s` cannot also be fixed or integrated out", name), call. = FALSE)
  }
  c(list(kind = "stoch", name = name, method = method, fix = fix, censor = censor), m)
}

# 分配呼叫的引數依名稱對好（位置引數依 dsl_dists 的順序），dim 另外取出
dsl_match <- function(rhs) {
  dist <- as.character(rhs[[1]])
  spec <- dsl_dists[[dist]]
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  dim <- args[["dim"]]
  lower <- args[["lower"]]
  upper <- args[["upper"]]
  extra <- c("dim", "lower", "upper")
  args <- args[!nm %in% extra]
  nm <- nm[!nm %in% extra]
  bad <- setdiff(nm[nm != ""], spec$args)
  if (length(bad) > 0) {
    stop(sprintf("jaba_model: %s() has no argument %s; its arguments are %s, dim, lower, upper", dist,
      paste(bad, collapse = ", "), paste(spec$args, collapse = ", ")), call. = FALSE)
  }
  if ((!is.null(lower) || !is.null(upper)) && !dist %in% dsl_truncatable) {
    stop(sprintf("jaba_model: lower = and upper = are available for %s, not for %s()",
      paste0(dsl_truncatable, "()", collapse = ", "), dist), call. = FALSE)
  }
  free <- setdiff(spec$args, nm)
  pos <- which(nm == "")
  if (length(pos) > length(free)) stop(sprintf("jaba_model: too many arguments in %s()", dist), call. = FALSE)
  nm[pos] <- free[seq_along(pos)]
  names(args) <- nm
  list(dist = dist, args = args, dim = dim, lower = lower, upper = upper)
}

# lower =、upper = 可用的分配：翻成截斷 T(分配, lower, upper)，密度除以 F(upper) - F(lower)
# （同 Stan 的 real<lower = 0> 加上先驗；用在資料上就是截斷資料）
dsl_truncatable <- c("normal", "lognormal", "student_t", "exponential", "gamma", "beta")

dsl_truncate <- function(dcall, s, ctx, n, i) {
  if (is.null(s$lower) && is.null(s$upper)) return(dcall)
  bound <- function(b, inf) {
    if (is.null(b)) return(inf)
    rows <- dsl_rows(b, ctx$dims)
    if (rows != 1L && rows != n) {
      stop(sprintf("jaba_model: lower/upper of `%s` must have length 1 or %d", s$name, n), call. = FALSE)
    }
    dsl_index(b, ctx$dims, n, i)
  }
  call("T", dcall, bound(s$lower, -Inf), bound(s$upper, Inf))
}

dsl_is_empty <- function(x) is.symbol(x) && !nzchar(as.character(x))

dsl_dims_of <- function(v, dims) {
  d <- dims[[v]]
  if (is.null(d)) stop(sprintf("jaba_model: `%s` is used before it is defined (and is not in `data`)", v), call. = FALSE)
  d
}

# 幾個列數要一致：1 或同一個 n
dsl_common <- function(r, e) {
  n <- max(c(1L, r))
  if (any(r != 1L & r != n)) {
    stop(sprintf("jaba_model: lengths %s do not match in %s", paste(unique(r), collapse = " and "), deparse1(e)), call. = FALSE)
  }
  n
}

# 每列一個數的式子有幾列（1 = 不隨列變）。矩陣要用索引取出一個數：lambda[item, 2]
dsl_rows <- function(e, dims, in_red = FALSE) {
  if (is.numeric(e) || is.logical(e)) {
    if (length(e) != 1) stop("jaba_model: write vectors of numbers in `data`, not in the code", call. = FALSE)
    return(1L)
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, dims)
    if (length(d) > 1) stop(sprintf("jaba_model: `%s` is a matrix; index it, as in %s[rows, 1]", v, v), call. = FALSE)
    # 彙總函數裡的名稱是整個向量（sum(w)、inprod(X[rows, ], beta)），不隨列變
    if (in_red) return(1L)
    return(as.integer(d))
  }
  if (!is.call(e)) return(1L)
  if (identical(e[[1]], as.name("["))) {
    if (!is.name(e[[2]])) stop("jaba_model: index a name, as in a[item]: ", deparse1(e), call. = FALSE)
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, dims)
    idx <- as.list(e)[-(1:2)]
    if (length(idx) != length(d)) {
      stop(sprintf("jaba_model: `%s` has %d dimension(s); give %d index(es): %s", v, length(d), length(d), deparse1(e)),
        call. = FALSE)
    }
    empty <- vapply(idx, dsl_is_empty, logical(1))
    if (any(empty) && !in_red) {
      stop("jaba_model: an empty index (a whole row) is only allowed inside ",
        paste0(dsl_reducers, "()", collapse = ", "), " and in the vector arguments of multi_normal(), ",
        "dirichlet(), categorical(), ordered_logistic(), ordered_probit() and partial_credit(): ", deparse1(e), call. = FALSE)
    }
    return(dsl_common(vapply(idx[!empty], dsl_rows, integer(1), dims = dims), e))
  }
  if (identical(e[[1]], as.name("("))) return(dsl_rows(e[[2]], dims, in_red))
  red <- in_red || dsl_is_reducer(e)
  dsl_common(vapply(as.list(e)[-1], dsl_rows, integer(1), dims = dims, in_red = red), e)
}

# n 列的敘述：長度 n 的名稱加上 [i]，索引式裡也一樣（a[item] → a[item[i]]）。
# 彙總函數裡（in_red）的名稱是整個向量：w → w[1:K]
dsl_index <- function(e, dims, n, i, in_red = FALSE) {
  if (in_red && is.name(e)) {
    k <- dims[[as.character(e)]]
    if (length(k) == 1 && k > 1L) return(call("[", e, call(":", 1L, as.integer(k))))
  }
  is_br <- is.call(e) && identical(e[[1]], as.name("["))
  if (is_br && is.name(e[[2]])) {
    d <- dims[[as.character(e[[2]])]]
    for (k in seq_along(e)[-(1:2)]) {
      if (dsl_is_empty(e[[k]]) && length(d) == length(e) - 2) e[[k]] <- call(":", 1L, as.integer(d[k - 2]))
    }
  }
  # 索引式本身不在彙總裡（X[X_row, ] 的 X_row 照列加 [i]）
  red <- !is_br && (in_red || dsl_is_reducer(e))
  if (n == 1L) {
    if (is.call(e)) for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_index(e[[k]], dims, n, i, red)
    return(e)
  }
  if (is.name(e)) {
    v <- as.character(e)
    k <- dims[[v]] %||% 1L
    if (length(k) == 1 && k == n) return(call("[", e, i))
    if (length(k) == 1 && k == 1L) return(e)
    stop(sprintf("jaba_model: `%s` has length %s where length %d is needed; index it, as in %s[index]", v,
      paste(k, collapse = " x "), n, v), call. = FALSE)
  }
  if (!is.call(e)) return(e)
  if (is_br) {
    for (k in seq_along(e)[-(1:2)]) {
      if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_index(e[[k]], dims, n, i)
    }
    return(e)
  }
  for (k in seq_along(e)[-1]) e[[k]] <- dsl_index(e[[k]], dims, n, i, red)
  e
}

# X %*% beta（X 是 n × p 的矩陣名稱、beta 是長度 p 的向量）→ 每列 inprod(X[X_row, ], beta)，
# X_row = 1:n 是加進常數的列編號
dsl_matmul <- function(e, ctx) {
  if (!is.call(e)) return(e)
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_matmul(e[[k]], ctx)
  if (!identical(e[[1]], as.name("%*%"))) return(e)
  a <- e[[2]]
  d <- if (is.name(a)) ctx$dims[[as.character(a)]]
  if (length(d) != 2) {
    stop("jaba_model: write a matrix product as X %*% beta with a matrix name X: ", deparse1(e), call. = FALSE)
  }
  rn <- dsl_new_name(ctx, paste0(as.character(a), "_row"))
  ctx$constants[[rn]] <- seq_len(d[1])
  ctx$dims[[rn]] <- as.integer(d[1])
  call("inprod", as.call(list(as.name("["), a, as.name(rn), quote(expr = ))), e[[3]])
}

# 敘述依相依關係排序（BUGS 是宣告式的，順序不影響意思）：原本順序可行就不動；有循環就報錯
dsl_order <- function(stmts) {
  nms <- vapply(stmts, `[[`, character(1), "name")
  deps <- lapply(stmts, \(s) {
    parts <- c(list(s$value, s$dim, s$fix), s$args, s$censor, s$method$args)
    v <- unique(unlist(lapply(parts, \(p) if (is.null(p)) character(0) else all.vars(p))))
    setdiff(intersect(v, nms), s$name)
  })
  placed <- logical(length(stmts))
  ord <- integer(0)
  while (length(ord) < length(stmts)) {
    ready <- which(!placed & vapply(deps, \(d) all(d %in% nms[placed]), logical(1)))
    if (length(ready) == 0) {
      stop("jaba_model: these statements depend on each other in a cycle: ", paste(nms[!placed], collapse = ", "),
        call. = FALSE)
    }
    placed[ready[1]] <- TRUE
    ord <- c(ord, ready[1])
  }
  stmts[ord]
}

# 只用到資料的式子（rep(1, K)、diag(2)）：先算出來，存成常數 <敘述名稱>_<引數名稱>
dsl_constant <- function(e, ctx, label) {
  if (!all(all.vars(e) %in% ctx$data_names)) return(NULL)
  value <- eval(e, ctx$env)
  nm <- label
  while (nm %in% ctx$taken) nm <- paste0(nm, "_")
  ctx$taken <- c(ctx$taken, nm)
  ctx$constants[[nm]] <- value
  ctx$dims[[nm]] <- dim(value) %||% length(value)
  as.name(nm)
}

# 向量引數 → list(expr, K)：名稱是整個向量；v[rows, ] 每列一個向量；只用到資料的式子先算出來
dsl_vec_arg <- function(e, ctx, n, i, label) {
  # 式子：只用到資料就先算成常數；否則逐列的向量式（整列 v[rows, ]、長度 K 的向量、長度 n 的名稱加 [i]）
  if (is.call(e) && !identical(e[[1]], as.name("["))) {
    cn <- if (dsl_has_empty(e)) NULL else dsl_constant(e, ctx, label)
    if (is.null(cn)) return(dsl_vec_expr(e, ctx, n, i, label))
    e <- cn
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, ctx$dims)
    if (length(d) > 1) stop(sprintf("jaba_model: `%s` is a matrix; for one row per unit write %s[rows, ]", v, v), call. = FALSE)
    return(list(expr = call("[", e, call(":", 1L, as.integer(d))), K = as.integer(d)))
  }
  if (is.call(e) && identical(e[[1]], as.name("[")) && length(e) == 4 && dsl_is_empty(e[[4]])) {
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, ctx$dims)
    if (length(d) != 2) stop(sprintf("jaba_model: `%s` is not a matrix: %s", v, deparse1(e)), call. = FALSE)
    if (dsl_is_empty(e[[3]])) {
      stop(sprintf("jaba_model: give the rows in %s[rows, ] (an index such as person): %s", v, deparse1(e)),
        call. = FALSE)
    }
    rows <- dsl_rows(e[[3]], ctx$dims)
    if (rows != 1L && rows != n) stop(sprintf("jaba_model: the rows in %s must have length 1 or %d", deparse1(e), n), call. = FALSE)
    e[[3]] <- dsl_index(e[[3]], ctx$dims, n, i)
    e[[4]] <- call(":", 1L, as.integer(d[2]))
    return(list(expr = e, K = as.integer(d[2])))
  }
  stop(sprintf("jaba_model: write the vector `%s` as a name, v[rows, ], or an expression of data only", label), call. = FALSE)
}

# 向量的式子（a[item, ] * theta[person] + c[item, ]）：整列 v[rows, ] 照上面，長度 n 的名稱加 [i]，
# 長度 K（不等於 n）的名稱是整個向量
dsl_vec_expr <- function(e, ctx, n, i, label) {
  K <- integer()
  walk <- function(x) {
    if (is.call(x) && identical(x[[1]], as.name("["))) {
      if (!any(vapply(as.list(x)[-(1:2)], dsl_is_empty, logical(1)))) return(dsl_index(x, ctx$dims, n, i))
      r <- dsl_vec_arg(x, ctx, n, i, label)
      K <<- c(K, r$K)
      return(r$expr)
    }
    if (is.name(x)) {
      d <- ctx$dims[[as.character(x)]]
      if (!is.null(d) && length(d) == 1 && d != 1L && d != n) {
        K <<- c(K, as.integer(d))
        return(call("[", x, call(":", 1L, as.integer(d))))
      }
      return(dsl_index(x, ctx$dims, n, i))
    }
    if (!is.call(x)) return(x)
    for (k in seq_along(x)[-1]) x[[k]] <- walk(x[[k]])
    x
  }
  out <- walk(e)
  if (length(K) == 0) {
    stop(sprintf(paste0("jaba_model: the vector `%s` needs a whole row v[rows, ] or a vector of length K (for ",
      "example k01 * (g0 + g1 * z) with k01 = c(0, 1) in data): %s"), label, deparse1(e)), call. = FALSE)
  }
  if (length(unique(K)) != 1) {
    stop(sprintf("jaba_model: the rows in the vector `%s` have different lengths (%s)", label, paste(unique(K), collapse = ", ")),
      call. = FALSE)
  }
  list(expr = out, K = K[1])
}

# 矩陣引數 → list(expr, K)：K × K 的名稱，或只用到資料的式子
dsl_mat_arg <- function(e, ctx, label) {
  if (is.call(e)) {
    cn <- dsl_constant(e, ctx, label)
    if (is.null(cn)) stop(sprintf("jaba_model: write the matrix `%s` as a name or an expression of data only", label), call. = FALSE)
    e <- cn
  }
  if (!is.name(e)) stop(sprintf("jaba_model: write the matrix `%s` as a name or an expression of data only", label), call. = FALSE)
  v <- as.character(e)
  d <- dsl_dims_of(v, ctx$dims)
  if (length(d) != 2 || d[1] != d[2]) stop(sprintf("jaba_model: `%s` must be a square matrix", v), call. = FALSE)
  rng <- call(":", 1L, as.integer(d[1]))
  list(expr = call("[", e, rng, rng), K = as.integer(d[1]))
}

# 一個分配的引數翻好：純量引數依 n 列加 [i]；向量、矩陣引數見上。回傳 list(args, K)
dsl_dist_args <- function(s, ctx, n, i) {
  spec <- dsl_dists[[s$dist]]
  out <- list()
  K <- integer()
  for (nm in names(s$args)) {
    e <- s$args[[nm]]
    label <- paste0(s$name, "_", nm)
    if (nm %in% spec$vec || nm %in% spec$vec_maybe && dsl_has_empty(e)) {
      r <- dsl_vec_arg(e, ctx, n, i, label)
      K <- c(K, r$K)
      out[[nm]] <- r$expr
    } else if (nm %in% spec$mat) {
      r <- dsl_mat_arg(e, ctx, label)
      K <- c(K, r$K)
      out[[nm]] <- r$expr
    } else {
      rows <- dsl_rows(e, ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: argument %s of %s() for `%s` has length %d; it must have length 1 or %d", nm, s$dist,
          s$name, rows, n), call. = FALSE)
      }
      out[[nm]] <- dsl_index(e, ctx$dims, n, i)
    }
  }
  if (length(unique(K)) > 1) {
    stop(sprintf("jaba_model: the vector and matrix arguments of %s() for `%s` have different sizes (%s)", s$dist, s$name,
      paste(unique(K), collapse = ", ")), call. = FALSE)
  }
  list(args = out, K = if (length(K) > 0) K[1] else NA_integer_)
}

dsl_loop <- function(stmt, var, n, from = 1L) {
  if (n < from) return(NULL)
  call("for", var, call(":", as.integer(from), as.integer(n)), stmt)
}

# 一個分配敘述（未知數或觀測）→ IR 敘述的清單，並記下左邊的形狀
dsl_dist_stmt <- function(s, ctx, iv) {
  spec <- dsl_dists[[s$dist]]
  out_type <- spec$out %||% "scalar"
  i <- iv$i
  j <- iv$j
  x <- as.name(s$name)
  op <- as.name("~")
  dim <- if (s$kind == "obs") ctx$dims[[s$name]] else if (is.null(s$dim)) NULL else as.integer(eval(s$dim, ctx$env))
  if (!is.null(dim) && (anyNA(dim) || any(dim < 1) || length(dim) > 2)) {
    stop(sprintf("jaba_model: dim of `%s` must be one or two positive numbers", s$name), call. = FALSE)
  }
  if (out_type == "corr") return(dsl_lkj(s, ctx, dim))
  if (out_type == "scalar") {
    if (length(dim) == 2) {
      if (s$kind == "obs") stop(sprintf("jaba_model: observed `%s` must be a vector for %s()", s$name, s$dist), call. = FALSE)
      # 引數依長度對到列或欄：長度 n → [i]、長度 k → [j]、n × k 矩陣 → [i, j]（n 等於 k 時要自己寫索引）
      tmp <- list()
      bc <- function(e) {
        if (is.name(e) && !is.null(ctx$dims[[as.character(e)]])) {
          d <- ctx$dims[[as.character(e)]]
          v <- as.character(e)
          to <- if (identical(as.integer(d), as.integer(dim))) call("[", e, i, j) else if (length(d) == 1 && d == dim[1] &&
            d != 1) call("[", e, i) else if (length(d) == 1 && d == dim[2] && d != 1) call("[", e, j) else NULL
          if (length(d) == 1 && d != 1 && d == dim[1] && d == dim[2]) {
            stop(sprintf("jaba_model: `%s` has length %d, both the rows and columns of `%s`; index it", v, d, s$name),
              call. = FALSE)
          }
          if (is.null(to)) return(e)
          nm <- paste0(".bc", length(tmp) + 1)
          tmp[[nm]] <<- to
          ctx$dims[[nm]] <- 1L
          return(as.name(nm))
        }
        if (!is.call(e) || identical(e[[1]], as.name("["))) return(e)
        for (k in seq_along(e)[-1]) e[[k]] <- bc(e[[k]])
        e
      }
      s$args <- lapply(s$args, bc)
      da <- dsl_dist_args(s, ctx, 1L, i)
      rhs <- do.call(substitute, list(dsl_truncate(spec$ir(da$args), s, ctx, 1L, i), tmp))
      for (nm in names(tmp)) ctx$dims[[nm]] <- NULL
      stmt <- call("~", call("[", x, i, j), rhs)
      ctx$dims[[s$name]] <- dim
      return(list(dsl_loop(dsl_loop(stmt, j, dim[2]), i, dim[1])))
    }
    n <- dim %||% 1L
    da <- dsl_dist_args(s, ctx, n, i)
    lhs <- if (n == 1L && s$kind == "unknown") x else call("[", x, i)
    stmt <- call("~", lhs, dsl_truncate(spec$ir(da$args), s, ctx, n, i))
    ctx$dims[[s$name]] <- n
    return(list(if (n == 1L && s$kind == "unknown") stmt else dsl_loop(stmt, i, n)))
  }
  if (out_type == "vector") {
    # 觀測：資料是 n × K 矩陣（每列一次）或長度 K 的向量（一次）
    n <- if (s$kind == "obs") (if (length(dim) == 2) dim[1] else 1L) else (dim %||% 1L)
    if (length(n) != 1) stop(sprintf("jaba_model: dim of `%s` is the number of draws, one number", s$name), call. = FALSE)
    da <- dsl_dist_args(s, ctx, n, i)
    K <- da$K
    if (s$kind == "obs" && utils::tail(dim, 1) != K) {
      stop(sprintf("jaba_model: `%s` has %d columns but %s() has dimension %d", s$name, utils::tail(dim, 1), s$dist, K),
        call. = FALSE)
    }
    rng <- call(":", 1L, K)
    lhs <- if (n == 1L) call("[", x, rng) else call("[", x, i, rng)
    stmt <- call("~", lhs, spec$ir(da$args))
    ctx$dims[[s$name]] <- if (n == 1L) K else c(n, K)
    return(list(if (n == 1L) stmt else dsl_loop(stmt, i, n)))
  }
  if (out_type == "matrix") {
    if (!is.null(s$dim) || s$kind == "obs") stop(sprintf("jaba_model: %s() gives one matrix; it takes no dim", s$dist), call. = FALSE)
    da <- dsl_dist_args(s, ctx, 1L, i)
    rng <- call(":", 1L, da$K)
    ctx$dims[[s$name]] <- c(da$K, da$K)
    return(list(call("~", call("[", x, rng, rng), spec$ir(da$args))))
  }
  # series：第一期，接著 for (t in 2:T) 依前一期
  if (s$kind == "obs" || length(dim) != 1) {
    stop(sprintf("jaba_model: %s() needs dim = the length of the series", s$dist), call. = FALSE)
  }
  da <- dsl_dist_args(s, ctx, 1L, i)
  t <- iv$t
  first <- call("~", call("[", x, 1L), spec$ir$first(da$args))
  step <- call("~", call("[", x, t), spec$ir$step(da$args, call("[", x, call("-", t, 1L))))
  ctx$dims[[s$name]] <- dim
  Filter(Negate(is.null), list(first, dsl_loop(step, t, dim, from = 2L)))
}

dsl_new_name <- function(ctx, v) {
  while (v %in% ctx$taken) v <- paste0(v, "_")
  ctx$taken <- c(ctx$taken, v)
  v
}

# lkj_corr(eta, dim = K)：K(K - 1) / 2 個典型偏相關 z = 2u - 1，u ~ Beta(b, b)，第 c 欄 b = eta + (K - 1 - c) / 2
# （LKJ 密度正好是這些 Beta 的乘積；Lewandowski et al. 2009）。Cholesky 因子 L 逐列建：
# L[r, c] = z[r, c] * sqrt(1 - sum_{m < c} L[r, m]^2)，對角 L[r, r] = sqrt(1 - sum_{m < r} L[r, m]^2)；R = L L'。
# K 小，展開成純量敘述
dsl_lkj <- function(s, ctx, dim) {
  if (s$kind == "obs") stop(sprintf("jaba_model: lkj_corr() is for a parameter; `%s` is in `data`", s$name), call. = FALSE)
  if (length(dim) != 1 || dim < 2) stop(sprintf("jaba_model: lkj_corr() needs dim = K (K >= 2) for `%s`", s$name), call. = FALSE)
  K <- as.integer(dim)
  eta <- eval(s$args$eta %||% 1, ctx$env)
  u <- as.name(dsl_new_name(ctx, paste0(s$name, "_cpc")))
  L <- as.name(dsl_new_name(ctx, paste0(s$name, "_L")))
  b_name <- dsl_new_name(ctx, paste0(s$name, "_shape"))
  m_var <- as.name(dsl_new_name(ctx, "m"))
  R <- as.name(s$name)
  pairs <- which(lower.tri(diag(K)), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  M <- nrow(pairs)
  ctx$constants[[b_name]] <- eta + (K - 1 - pairs[, 2]) / 2
  ctx$dims[[b_name]] <- M
  b <- call("[", as.name(b_name), m_var)
  out <- list(call("for", m_var, call(":", 1L, M), call("~", call("[", u, m_var), call("dbeta", shape1 = b, shape2 = b))))
  el <- function(r, c) call("[", L, r, c)
  sumsq <- function(r, upto) Reduce(\(a, b) call("+", a, b), lapply(seq_len(upto), \(m) call("^", el(r, m), 2L)))
  for (r in seq_len(K)) {
    for (c in seq_len(K)) {
      val <- if (c > r) {
        0
      } else if (r == 1) {
        1
      } else if (c == r) {
        call("sqrt", call("-", 1, sumsq(r, r - 1)))
      } else {
        z <- call("-", call("*", 2, call("[", u, which(pairs[, 1] == r & pairs[, 2] == c))), 1)
        if (c == 1) z else call("*", z, call("sqrt", call("-", 1, sumsq(r, c - 1))))
      }
      out <- c(out, list(call("<-", el(r, c), val)))
    }
  }
  for (r in seq_len(K)) {
    for (c in seq_len(K)) {
      val <- if (r == c) 1 else Reduce(\(a, b) call("+", a, b), lapply(seq_len(min(r, c)), \(m) call("*", el(r, m), el(c, m))))
      out <- c(out, list(call("<-", call("[", R, r, c), val)))
    }
  }
  ctx$dims[[s$name]] <- c(K, K)
  out
}

# censor()：在界限上或超出界限的值換成 NA，另加 y_cens[i] ~ dinterval(y[i], y_limits[i, 1:2])
# （0 = 左設限 y <= lower、1 = 觀測到、2 = 右設限 y >= upper）。jaba 把 NA 的列換成 log F(lower) 或 log(1 - F(upper))
dsl_censor <- function(s, ctx, iv, y) {
  if (!is.null(dsl_dists[[s$dist]]$out) || !is.null(dim(y))) {
    stop(sprintf("jaba_model: censor() is for univariate distributions and vector data (`%s`)", s$name), call. = FALSE)
  }
  if (anyNA(y)) stop(sprintf("jaba_model: censor(): `%s` has missing values; drop those rows (long format)", s$name), call. = FALSE)
  n <- length(y)
  lim <- function(b, inf) {
    if (is.null(b)) return(rep(inf, n))
    v <- eval(b, ctx$env)
    if (!is.numeric(v) || !length(v) %in% c(1, n)) {
      stop(sprintf("jaba_model: censor() limits of `%s` must be numbers of length 1 or %d", s$name, n), call. = FALSE)
    }
    rep_len(v, n)
  }
  lo <- lim(s$censor$lower, -Inf)
  hi <- lim(s$censor$upper, Inf)
  if (any(lo >= hi)) stop(sprintf("jaba_model: censor() for `%s`: lower must be below upper", s$name), call. = FALSE)
  code <- ifelse(y <= lo, 0, ifelse(y >= hi, 2, 1))
  y_new <- y
  y_new[!is.na(code) & code != 1] <- NA
  c_name <- dsl_new_name(ctx, paste0(s$name, "_cens"))
  l_name <- dsl_new_name(ctx, paste0(s$name, "_limits"))
  ctx$constants[[l_name]] <- cbind(lo, hi, deparse.level = 0)
  i <- iv$i
  stmt <- call("~", call("[", as.name(c_name), i), call("dinterval", t = call("[", as.name(s$name), i),
    c = call("[", as.name(l_name), i, call(":", 1L, 2L))))
  list(code = list(dsl_loop(stmt, i, n)), data = stats::setNames(list(y_new, code), c(s$name, c_name)))
}

#' The embedded syntax to IR statements
#'
#' @param model A `jaba_dsl` object.
#' @param data Named list of data and constants.
#' @return list(code = BUGS `{` call, latent = list(method = names) or NULL, constants = constants computed from
#'   expressions of data (for example rep(1, K)), sr_adaptive (quadrature points), sr_grid (grid nodes per variable),
#'   vi (jaba_vi() settings when vi() is used))
#' @noRd
dsl_translate <- function(model, data) {
  body <- model$expr
  if (!is.call(body) || !identical(body[[1]], as.name("{"))) stop("jaba_model: write the model as a { ... } block", call. = FALSE)
  if (length(body) < 2) stop("jaba_model: the model has no statements", call. = FALSE)
  stmts <- lapply(as.list(body)[-1], dsl_statement)
  ll_idx <- 0L
  for (si in seq_along(stmts)) {
    if (isTRUE(stmts[[si]]$standalone_ll)) {
      ll_idx <- ll_idx + 1L
      stmts[[si]]$name <- paste0(".jaba_ll_", ll_idx)
    }
  }
  defined <- vapply(stmts, `[[`, character(1), "name")
  dup <- unique(defined[duplicated(defined)])
  if (length(dup) > 0) stop("jaba_model: defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)
  stmts <- dsl_order(stmts)
  defined <- vapply(stmts, `[[`, character(1), "name")
  # 迴圈變數：不和任何名稱重複
  taken <- c(all.names(body), names(data))
  free <- Filter(\(v) !v %in% taken, c("i", "j", "t", "k", "l", paste0("i", 1:100)))
  iv <- list(i = as.name(free[1]), j = as.name(free[2]), t = as.name(free[3]))
  ctx <- new.env(parent = emptyenv())
  ctx$dims <- lapply(data, \(x) as.integer(dim(x) %||% length(x)))
  ctx$env <- list2env(data, parent = model$env)
  ctx$data_names <- names(data)
  ctx$taken <- c(taken, unlist(lapply(iv, as.character)))
  ctx$constants <- list()
  out <- list()
  latent <- list()
  opts <- list()
  fixes <- list()
  maps <- list()
  overrides <- list()
  for (s in stmts) {
    if (s$kind == "stoch") s$kind <- if (is.null(data[[s$name]])) "unknown" else "obs"
    if (!is.null(s$value)) s$value <- dsl_matmul(s$value, ctx)
    if (!is.null(s$args)) s$args <- lapply(s$args, dsl_matmul, ctx = ctx)
    if (identical(s$dist, "loglik")) {
      if (isTRUE(s$standalone_ll)) {
        n_ll <- dsl_rows(s$args$ll, ctx$dims)
        overrides[[s$name]] <- numeric(n_ll)
        ctx$dims[[s$name]] <- as.integer(n_ll)
        s$kind <- "obs"
      } else {
        if (s$kind != "obs") stop(sprintf("jaba_model: loglik() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
        # 式子裡的 y 指資料本身：換成一份常數，避免宣告引用自己
        cn <- paste0(s$name, "_value")
        while (cn %in% ctx$taken) cn <- paste0(cn, "_")
        ctx$taken <- c(ctx$taken, cn)
        ctx$constants[[cn]] <- data[[s$name]]
        ctx$dims[[cn]] <- ctx$dims[[s$name]]
        s$args$ll <- do.call(substitute, list(s$args$ll, stats::setNames(list(as.name(cn)), s$name)))
      }
    }
    if (!is.null(s$fix) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so fix() does not apply", s$name), call. = FALSE)
    }
    # 部分給成資料（有 NA）時，管線作用在缺的元素上（例如幾個人的 θ 已知，其餘求積，E78）
    if (s$kind == "obs" && !is.null(s$method) && !anyNA(data[[s$name]])) {
      stop(sprintf(paste0("jaba_model: `%s` is in `data` (observed), so it cannot be integrated out; ",
        "give NA for the elements to integrate"), s$name), call. = FALSE)
    }
    if (s$kind == "determ" && !is.null(data[[s$name]])) {
      stop(sprintf("jaba_model: `%s` is in `data`; observed variables are written `%s ~ dist(...)`", s$name, s$name),
        call. = FALSE)
    }
    if (s$kind == "determ") {
      n <- dsl_rows(s$value, ctx$dims)
      ctx$dims[[s$name]] <- n
      lhs <- if (n == 1L) as.name(s$name) else call("[", as.name(s$name), iv$i)
      stmt <- call("<-", lhs, dsl_index(s$value, ctx$dims, n, iv$i))
      out <- c(out, list(if (n == 1L) stmt else dsl_loop(stmt, iv$i, n)))
    } else {
      out <- c(out, dsl_dist_stmt(s, ctx, iv))
    }
    if (!is.null(s$censor)) {
      if (s$kind != "obs") stop(sprintf("jaba_model: censor() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
      cs <- dsl_censor(s, ctx, iv, data[[s$name]])
      out <- c(out, cs$code)
      overrides <- c(overrides, cs$data)
    }
    if (!is.null(s$fix)) {
      if (!is.null(dsl_dists[[s$dist]]$out)) {
        stop(sprintf("jaba_model: fix() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
      }
      vals <- eval(s$fix, ctx$env)
      n_el <- prod(ctx$dims[[s$name]])
      if (length(vals) == 1) vals <- rep(vals, n_el)
      if (length(vals) != n_el) {
        stop(sprintf("jaba_model: fix() for `%s` needs %d values (NA for the ones to estimate)", s$name, n_el), call. = FALSE)
      }
      if (length(ctx$dims[[s$name]]) == 2) vals <- matrix(vals, ctx$dims[[s$name]][1])
      free <- is.na(vals)
      fixes[[s$name]] <- vals
      maps[[s$name]] <- factor(ifelse(free, cumsum(free), NA))
    }
    if (!is.null(s$method)) {
      m <- s$method
      latent[[dsl_methods[[m$name]]$latent]] <- c(latent[[dsl_methods[[m$name]]$latent]], s$name)
      opts[[m$name]][[s$name]] <- lapply(m$args, eval, envir = ctx$env)
    }
  }
  # 未知數不在 data 裡，模式裡也沒有東西用到它：多半是忘了給資料
  used <- unique(unlist(lapply(stmts, \(s) c(all.vars(s$value), unlist(lapply(s$args, all.vars))))))
  unused <- vapply(stmts, \(s) s$kind == "stoch" && !isTRUE(s$standalone_ll) && is.null(data[[s$name]]) && !s$name %in% used, logical(1))
  if (any(unused)) {
    v <- defined[unused][1]
    stop(sprintf("jaba_model: `%s ~ ...` is not in `data` and nothing in the model uses it; if it is observed, give `%s` in `data`",
      v, v), call. = FALSE)
  }
  same_opts <- function(nm, what) {
    vals <- unique(lapply(opts[[nm]], \(a) a[[what]]))
    if (length(vals) > 1) stop(sprintf("jaba_model: %s(%s =) must be the same for every variable", nm, what), call. = FALSE)
    vals[[1]]
  }
  sr_adaptive <- if (!is.null(opts$quadrature)) same_opts("quadrature", "points")
  sr_grid <- if (!is.null(opts$grid)) {
    nodes <- lapply(opts$grid, \(a) a$nodes)
    if (any(vapply(nodes, is.null, logical(1)))) nodes <- NULL
    nodes
  }
  vi <- NULL
  if (!is.null(opts$vi)) {
    other <- setdiff(names(opts), c("vi", "enumerate"))
    if (length(other) > 0) {
      stop(sprintf("jaba_model: vi() applies to all continuous latent variables together; use vi() instead of %s()",
        other[1]), call. = FALSE)
    }
    if (!is.null(opts$enumerate)) stop("jaba_model: vi() with enumerate() is not available yet", call. = FALSE)
    a <- opts$vi[[1]]
    if (length(unique(opts$vi)) > 1) stop("jaba_model: vi() must have the same settings for every variable", call. = FALSE)
    vi <- list(vi_method = a$method, q = a$q, S = a$S)
    vi <- vi[!vapply(vi, is.null, logical(1))]
  }
  list(code = as.call(c(list(as.name("{")), out)), latent = if (length(latent) > 0) latent, constants = ctx$constants,
    sr_adaptive = sr_adaptive, sr_grid = sr_grid, vi = vi, fix = fixes, map = maps, data = overrides)
}
