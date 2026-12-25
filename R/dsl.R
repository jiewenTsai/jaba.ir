# R 內嵌語法（DSL v2，2026-12 起以 jaba_model() 為主入口）：
# PyMC／Stan 風格的向量化寫法（DSL）→ IR 標準形式敘述 → 圖層級 IR（ir_compile / ir_layer）
#
#   model_2pl <- jaba_model({
#     a ~ lognormal(0, 1, dim = "item")
#     b ~ normal(0, 2, dim = "item")
#     theta ~ normal(0, 1, dim = "person") |> latent()
#     eta <- a[item] * (theta[person] - b[item])
#     y ~ bernoulli(logit = eta, observed = TRUE)
#   })
#
# 核心工程原則（PyMC 風格「只有一種正確寫法，該錯就錯」）：
# 1. 單一規範寫法與可組合管線（dsl_peel_pipes）：
#    fix() / tie() / ordered() / cut() / censor() / quadrature() / grid() / laplace() / enumerate() / vi() / latent()
#    可依任意合法順序組合，重複修飾或互斥組合立即報錯。
#    strict = TRUE（預設）下禁止舊別名 integrate()、非標準連結函數別名（一律用 plogis/pnorm/qlogis/qnorm）
#    以及無左邊的裸 mixture()/loglik()；可透過 options(jaba.ir.strict = FALSE) 或 strict = FALSE 相容舊稿。
# 2. 心計原生原語：
#    - |> ordered(axis = )：嚴格遞增切點變換（strict 模式下 ordered_logistic/ordered_probit 的自由切點必加）
#    - |> tie(map)：參數相等拘束（可與 |> fix() 與 |> ordered() 組合；自動降階為單一自由參數 + 決定性映射，絕不重複計先驗）
#    - multi_normal(mu, sd = s, corr = R)：直接銜接 lkj_corr() 與標準差向量，自動組裝共變異矩陣
# 3. 關閉隱式魔法（strict = TRUE）：
#    - 觀測敘述須明確標註 observed = TRUE
#    - 封閉詞法作用域（只讀 data 與 coords，不隱式滲入 .GlobalEnv / parent.frame()）
#    - 具名維度與 coords（dim = c(person = N, item = J) 或 dim = c("person", "item")），2D/3D 廣播依軸名對齊並攔截軸名衝突
# 4. 3D 陣列、多組 enumerate() 與一階離散馬可夫鏈 markov(init, trans, dim = ...) |> enumerate()（LTA / HMM）
# 5. 模式與推論解耦：|> latent() + dsl_set_inference(model, ...) / dsl_translate(..., inference = list(...))

#' Write a model in the embedded R DSL syntax
#'
#' The statements are vectorized, in the style of PyMC and Stan: no `for` loops.
#' A statement with `dim = n` (or named `dim = c(person = n)` / `dim = "person"`
#' with `coords`) runs over `1:n`, and names of length `n` in its expressions are
#' indexed by `i` (`b[item]` becomes `b[item[i]]`). The order of the statements
#' does not matter.
#'
#' * `x ~ dist(..., dim = n)`: a stochastic parameter.
#' * `y ~ dist(..., observed = TRUE)`: an observed random variable (in strict
#'   mode `observed = TRUE` is required for variables in `data`).
#' * `x ~ dist(...) |> quadrature(points =)`, `|> grid(nodes =)`, `|> laplace()`,
#'   `|> enumerate()`, `|> vi()`, or `|> latent()`: a latent variable, either
#'   with an explicit marginalization strategy or deferred via `latent()` and
#'   assigned through [dsl_set_inference()] or `dsl_translate(..., inference = )`.
#' * `x ~ dist(..., lower =, upper =)`: bounds, for the distributions that can be
#'   truncated. For `dim = n` a bound is one number or `n` numbers. For a matrix
#'   parameter it is one number, a matrix with one value for every element, or a
#'   vector as long as one axis.
#' * `x ~ dist(...) |> fix(values)`: fix selected elements (`NA` for free). The
#'   values must lie in the range of the prior.
#' * `x ~ dist(...) |> tie(map)`: constrain elements sharing the same non-`NA`
#'   label to a single free parameter (composable with `fix()`, `ordered()`,
#'   and `cut()`).
#' * `x ~ dist(...) |> ordered(axis = )`: enforce strictly ascending order along
#'   an axis (required for free `cutpoints` in `ordered_logistic()` and
#'   `ordered_probit()` in strict mode). `cutpoints` may be an expression that
#'   increases, like `k[item, ] - theta[person]` or `k[item, ] * s` with `s > 0`.
#' * `x ~ dist(...) |> cut(se =, draws =, feedback =, seed =, mode =, from =)`:
#'   modular (two-step / cut-posterior) estimation.
#' * `y ~ dist(..., observed = TRUE) |> censor(lower =, upper =)`: censored data.
#' * `x <- expression`: deterministic quantity.
#'
#' @section What an expression may contain:
#' An expression is evaluated row by row, so the functions in it must work on
#' one value at a time.
#'
#' * Arithmetic, comparisons, `ifelse()` and the elementwise functions of R
#'   (`exp()`, `log()`, `sqrt()`, `plogis()`, `pnorm()`, `lgamma()`, ...). The
#'   extra arguments of `pnorm()`, `qnorm()`, `plogis()`, `qlogis()` (mean or
#'   location, sd or scale, `lower.tail`) and the base of `log()` are computed as
#'   in R. `log.p = TRUE` stops: write `log(pnorm(...))`.
#' * `sum()`, `prod()`, `mean()`, `min()`, `max()`, `inprod()` and
#'   `%*%` inside a row.
#'   `max(a, b)` and `min(a, b)` with two arguments compare the two values of the
#'   row; `max(x)` with one argument is the largest element of `x`.
#'   An index with one value per row stays one value per row in them:
#'   `sum(X[row, ] * b)` is a sum for every row, and `sum(a[p])` stops. For the sum
#'   over all rows, name the vector first: `v <- a[p]`, then `sum(v)`.
#' * Your own function, when it works on one value at a time. Register it before
#'   you fit, so that every engine finds it:
#'   `options(jaba.ir.custom_funs = list(softplus = function(x) log1p(exp(x))))`.
#'   It is tried on a few numbers first; a function that mixes rows stops.
#' * `round()`, `signif()`, `floor()`, `ceiling()`, `trunc()`, `as.integer()`,
#'   `%%` and `%/%` of data or of a discrete variable. Of a continuous unknown
#'   they stop: the result jumps, and its derivative is 0 between the jumps.
#' * A function that needs the whole vector (`cumsum()`, `rev()`, `rank()`,
#'   `scale()`, `length()`, ...) may be used on data only. It is then computed
#'   once from the complete data. On a parameter it stops, and so does
#'   `softmax()`: use `categorical(logit = )`.
#'
#' A row with one value needs parameters with one value: `y ~ normal(b[1:3], 1)`
#' stops. Ranges belong in `sum(b[1:3])` or in the vector argument of a
#' distribution such as `categorical()`.
#'
#' When the number of rows equals the number of categories, a vector of that
#' length in a vector argument can mean one value per row or one value per
#' category. The model then stops and asks you to index it, for example `u[person]`.
#'
#' @param expr A `{ ... }` block of statements.
#' @return An object of class `jaba_dsl`.
#' @export
jaba_model <- function(expr) {
  structure(list(expr = substitute(expr), env = parent.frame(), inference = list()), class = "jaba_dsl")
}

# 印出模型：幾行敘述、原始碼、dsl_set_inference() 改過的積分方法
#' @export
print.jaba_dsl <- function(x, ...) {
  body <- x$expr
  stmts <- if (is.call(body) && identical(body[[1L]], as.name("{"))) as.list(body)[-1L] else list(body)
  n_stoch <- sum(vapply(stmts, \(st) is.call(st) && identical(st[[1L]], as.name("~")), logical(1)))
  cat(sprintf("jaba model: %d statements (%d with `~`, %d deterministic)\n", length(stmts), n_stoch,
    length(stmts) - n_stoch))
  for (st in stmts) cat(paste0("  ", deparse(st, width.cutoff = 100L)), sep = "\n")
  if (length(x$inference) > 0L) {
    cat("inference set with dsl_set_inference():", paste(names(x$inference), collapse = ", "), "\n")
  }
  cat("Not checked against data yet: the engine does that when it is given `data`.\n")
  invisible(x)
}

#' Define a jaba model blueprint (deprecated)
#'
#' Deprecated alias of [jaba_model()]. Use [jaba_model()] in new code.
#'
#' @param expr A `{ ... }` model block.
#' @return A `jaba_dsl` object.
#' @export
jaba <- function(expr) {
  .Deprecated("jaba_model")
  structure(list(expr = substitute(expr), env = parent.frame(), inference = list()), class = "jaba_dsl")
}

# 分配：引數名稱（PyMC／Stan 的名稱，依位置順序）、哪些引數是向量（vec）或矩陣（mat）、
# 每次抽出的形狀（out：scalar 一個數、vector 長度 K、matrix K × K、series 連續序列、markov 一階離散馬可夫鏈），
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
  # 逆 Gamma（Stan 的 inv_gamma(alpha, beta)）：密度 ∝ x^(-alpha-1) exp(-beta / x)，beta 是尺度。
  # IR 的 dinvgamma 是 (shape, rate)，密度裡的尺度是 1 / rate（jaba 的 vec_dist$dinvgamma），所以 rate = 1 / beta
  inv_gamma = list(args = c("alpha", "beta"), ir = \(a) call("dinvgamma", shape = a$alpha, rate = call("/", 1, a$beta))),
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
  # Laplace（Stan 的 double_exponential(mu, sigma)）：密度 exp(-|x - mu| / sigma) / (2 sigma)。
  # 等於 dald(mu, sigma / 2, tau = 0.5)：tau (1 - tau) / s * exp(-0.5 |x - mu| / s)，s = sigma / 2
  double_exponential = list(args = c("mu", "sigma"),
    ir = \(a) call("dald", mu = a$mu, sigma = call("/", a$sigma, 2), tau = 0.5)),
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
  # Weibull（R 的 shape、scale）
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
  # 相關矩陣（LKJ；Lewandowski et al. 2009）：R ~ lkj_corr(eta, dim = K)
  lkj_corr = list(args = "eta", out = "corr"),
  dirichlet = list(args = "alpha", vec = "alpha", out = "vector", ir = \(a) call("ddirch", alpha = a$alpha)),
  # 多變量常態：支援 cov =、prec =、或 (sd =, corr =) 組合（直接接 lkj_corr）
  multi_normal = list(args = c("mu", "cov", "prec", "sd", "corr"), vec = c("mu", "sd"),
    mat = c("cov", "prec", "corr"), out = "vector", ir = \(a) {
      has_cov <- !is.null(a$cov)
      has_prec <- !is.null(a$prec)
      has_sd <- !is.null(a$sd)
      has_corr <- !is.null(a$corr)
      if (has_sd || has_corr) {
        stop("jaba_model: multi_normal(sd =, corr =) must be lowered via dsl_dist_stmt()", call. = FALSE)
      }
      if (has_cov + has_prec != 1L) {
        stop("jaba_model: multi_normal() needs exactly one of cov =, prec =, or (sd = and corr =)", call. = FALSE)
      }
      call("dmnorm", mean = a$mu, cov = if (has_cov) a$cov else call("inverse", a$prec))
    }),
  # Stan 的 wishart(nu, Sigma)、inv_wishart(nu, Sigma)：Sigma 是尺度矩陣
  wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix", ir = \(a) call("dwish", df = a$nu, scale = a$Sigma)),
  inv_wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix",
    ir = \(a) call("dinvwish", df = a$nu, scale = a$Sigma)),
  # 自訂對數概似（SAS NLMIXED 的 general(ll)）：y ~ loglik(expr, observed = TRUE)
  loglik = list(args = "ll", ir = \(a) call("dloglik", ll = a$ll)),
  # 平穩的 AR(1)，平均 0：第一期 N(0, sigma / sqrt(1 - rho^2))，之後 N(rho * x[t - 1], sigma)
  ar1 = list(args = c("rho", "sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = call("/", a$sigma, call("sqrt", call("-", 1, call("^", a$rho, 2))))),
    step = \(a, prev) call("dnorm", mean = call("*", a$rho, prev), sd = a$sigma))),
  # 隨機漫步：第一期 N(0, init_sigma)，之後 N(x[t - 1], sigma)
  random_walk = list(args = c("sigma", "init_sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = a$init_sigma),
    step = \(a, prev) call("dnorm", mean = prev, sd = a$sigma))),
  # 一階離散馬可夫鏈（LTA / HMM）：z ~ markov(init = pi0, trans = P, dim = T 或 c(N, T)) |> enumerate()
  markov = list(args = c("init", "trans"), vec = "init", mat = "trans", out = "markov")
)

dsl_one_of <- function(a, nms, dist) {
  given <- !vapply(nms, \(x) is.null(a[[x]]), logical(1))
  if (sum(given) != 1L) {
    stop(sprintf("jaba_model: %s() needs exactly one of %s", dist, paste0(nms, " =", collapse = " and ")), call. = FALSE)
  }
}

# 機率參數：p =、logit =、probit = 擇一（寫成 ilogit()／phi()，IR 會在 logit／probit 尺度上計算）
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

dsl_is_range <- function(e) is.call(e) && identical(e[[1]], as.name(":"))

# 式子裡有沒有給向量的切片（空的軸或範圍），彙總函數裡面的不算
dsl_has_slice <- function(e) {
  if (!is.call(e) || dsl_is_reducer(e)) return(FALSE)
  if (identical(e[[1]], as.name("["))) {
    return(any(vapply(as.list(e)[-(1:2)], \(x) dsl_is_empty(x) || dsl_is_range(x), logical(1))))
  }
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_slice(x), logical(1)))
}

dsl_has_empty <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name("[")) && any(vapply(as.list(e)[-(1:2)], dsl_is_empty, logical(1)))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_has_empty(x), logical(1)))
}

# 列內的彙總函數：引數裡可以寫整列 x[rows, ]（翻成 x[rows[i], 1:K]）
dsl_reducers <- c("inprod", "sum", "prod", "max", "min", "mean")

dsl_is_reducer <- function(e) {
  if (!is.call(e) || !is.name(e[[1]])) return(FALSE)
  fn <- as.character(e[[1]])
  fn %in% dsl_reducers && !(fn %in% c("min", "max") && length(e) > 2L)
}

# 規範 R 連結函數（strict = TRUE 唯一允許）與舊別名映射
dsl_fun_canonical <- c(plogis = "ilogit", pnorm = "phi", qlogis = "logit", qnorm = "probit")
dsl_fun_legacy <- c(
  inv_logit = "plogis", ilogit = "plogis", expit = "plogis",
  Phi = "pnorm", phi = "pnorm", iprobit = "pnorm",
  logit = "qlogis", probit = "qnorm"
)
# 相容別名表（供 strict = FALSE 與外部檢視）
dsl_fun_alias <- c(
  inv_logit = "ilogit", ilogit = "ilogit", expit = "ilogit", plogis = "ilogit",
  pnorm = "phi", Phi = "phi", phi = "phi", iprobit = "phi",
  qlogis = "logit", logit = "logit", qnorm = "probit", probit = "probit"
)

dsl_rename_funs <- function(e, in_red = FALSE, strict = TRUE) {
  if (!is.call(e)) return(e)
  f <- e[[1]]
  fn <- ""
  if (is.name(f)) {
    fn <- as.character(f)
    if (isTRUE(strict) && fn %in% names(dsl_fun_legacy)) {
      stop(sprintf(
        "jaba_model (strict): use canonical R function `%s()` instead of `%s()` (or use strict = FALSE in dsl_translate() or cond_model())",
        dsl_fun_legacy[[fn]], fn
      ), call. = FALSE)
    }
    if (fn %in% names(dsl_fun_alias)) e[[1]] <- as.name(dsl_fun_alias[[fn]])
    if (in_red && fn == "^") e[[1]] <- as.name("pow")
    in_red <- in_red || dsl_is_reducer(e)
  }
  if (identical(f, as.name("["))) return(e)
  for (k in seq_along(e)[-1]) {
    if (!dsl_is_empty(e[[k]]) && !is.null(e[[k]])) e[[k]] <- dsl_rename_funs(e[[k]], in_red, strict = strict)
  }
  if (fn %in% c(names(dsl_fun_alias), names(dsl_link_args), dsl_one_arg)) e <- dsl_link_call(e, fn)
  e
}

# 積分與推論策略：管線函數 → IR/引擎的 latent 名稱與可給的引數
dsl_methods <- list(
  quadrature = list(latent = "quadrature", args = "points"),
  grid = list(latent = "grid", args = "nodes"),
  laplace = list(latent = "laplace", args = character()),
  enumerate = list(latent = "sum", args = character()),
  variational = list(latent = "laplace", args = c("method", "q", "S")),
  vi = list(latent = "laplace", args = c("method", "q", "S")),
  latent = list(latent = "auto", args = character())
)
dsl_method_canonical <- function(name) {
  if (identical(name, "variational")) "vi" else name
}
dsl_integrate_alias <- c(quadrature = "quadrature", grid = "grid", laplace = "laplace", sum = "enumerate")
dsl_cut_args <- c("se", "draws", "feedback", "seed", "mode", "from")
dsl_cut_se_choices <- c("auto", "corrected", "sandwich", "md", "naive")

# 管線的方法呼叫 → list(name, args)（引數還沒求值）
dsl_method <- function(m, name, strict = TRUE) {
  fn <- as.character(m[[1]])
  if (length(m) < 2L) stop(sprintf("jaba_model: write `%s ~ dist(...) |> %s()`", name, fn), call. = FALSE)
  args <- as.list(m)[-(1:2)]
  if (fn == "integrate") {
    if (isTRUE(strict)) {
      stop(sprintf(
        "jaba_model (strict): `|> integrate()` is removed; use `|> quadrature()`, `|> laplace()`, `|> enumerate()`, `|> grid()`, or `|> latent()` for `%s` (or use strict = FALSE in dsl_translate() or cond_model())",
        name
      ), call. = FALSE)
    }
    if (length(args) == 0L) return(list(name = "quadrature", args = list()))
    if (length(args) == 1L && identical(names(args), "points")) {
      return(list(name = "quadrature", args = args))
    }
    if (length(args) != 1L || !is.character(args[[1]]) || !args[[1]] %in% names(dsl_integrate_alias)) {
      stop(sprintf("jaba_model: integrate() takes points = ... or %s; or write |> quadrature(), |> laplace(), ...",
        paste0("\"", names(dsl_integrate_alias), "\"", collapse = ", ")), call. = FALSE)
    }
    return(list(name = dsl_integrate_alias[[args[[1]]]], args = list()))
  }
  spec <- dsl_methods[[fn]]
  nm <- names(args) %||% rep("", length(args))
  if (any(nm == "") || !all(nm %in% spec$args) || anyDuplicated(nm)) {
    takes <- if (length(spec$args) == 0L) "no arguments" else paste0(spec$args, " =", collapse = ", ")
    stop(sprintf("jaba_model: %s() takes %s", fn, takes), call. = FALSE)
  }
  list(name = dsl_method_canonical(fn), args = args)
}

# 任意順序剝離可組合管線修飾子：fix / tie / ordered / cut / censor / method
dsl_peel_pipes <- function(rhs, name, strict = TRUE) {
  method_verbs <- c(names(dsl_methods), "integrate")
  all_verbs <- c("fix", "tie", "ordered", "cut", "censor", method_verbs)
  out <- list(rhs = rhs, fix = NULL, tie = NULL, ordered = NULL, cut = NULL, censor = NULL, method = NULL)
  seen <- character()

  while (is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% all_verbs) {
    fn <- as.character(rhs[[1]])
    key <- if (fn %in% method_verbs) "method" else fn
    if (key %in% seen) {
      if (key == "method") {
        stop(sprintf("jaba_model: `%s` has more than one integration/latent pipe modifier", name), call. = FALSE)
      }
      stop(sprintf("jaba_model: `%s` repeats `|> %s()`", name, fn), call. = FALSE)
    }
    if (length(rhs) < 2L) {
      stop(sprintf("jaba_model: write `%s ~ dist(...) |> %s(...)`", name, fn), call. = FALSE)
    }
    seen <- c(seen, key)
    if (fn == "fix") {
      if (length(rhs) != 3L || (!is.null(names(rhs)[3]) && nzchar(names(rhs)[3]))) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> fix(values)`, NA for the elements to estimate", name), call. = FALSE)
      }
      out$fix <- rhs[[3]]
    } else if (fn == "tie") {
      if (length(rhs) != 3L || (!is.null(names(rhs)[3]) && nzchar(names(rhs)[3]))) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> tie(map)` with a label vector/matrix/array", name), call. = FALSE)
      }
      out$tie <- rhs[[3]]
    } else if (fn == "ordered") {
      oargs <- as.list(rhs)[-(1:2)]
      if (length(oargs) == 0L) {
        out$ordered <- list(axis = NULL)
      } else if (length(oargs) == 1L && (is.null(names(oargs)) || names(oargs)[1] %in% c("", "axis"))) {
        out$ordered <- list(axis = oargs[[1]])
      } else {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> ordered()` or `|> ordered(axis = k)`", name), call. = FALSE)
      }
    } else if (fn == "cut") {
      cargs <- as.list(rhs)[-(1:2)]
      if (length(cargs) > 0L) {
        nm <- names(cargs) %||% rep("", length(cargs))
        if (any(nm == "") || !all(nm %in% dsl_cut_args) || anyDuplicated(nm)) {
          stop(sprintf("jaba_model: cut() for `%s` takes named arguments from %s", name,
            paste0(dsl_cut_args, " =", collapse = ", ")), call. = FALSE)
        }
      }
      out$cut <- cargs
    } else if (fn == "censor") {
      cargs <- as.list(rhs)[-(1:2)]
      if (length(cargs) == 0L || is.null(names(cargs)) || !all(names(cargs) %in% c("lower", "upper")) ||
          anyDuplicated(names(cargs))) {
        stop(sprintf("jaba_model: write `%s ~ dist(...) |> censor(lower =, upper =)` (one or both)", name), call. = FALSE)
      }
      out$censor <- cargs
    } else {
      out$method <- dsl_method(rhs, name, strict = strict)
    }
    rhs <- rhs[[2]]
  }

  out$rhs <- rhs
  # 互斥組合立即攔截
  if (!is.null(out$censor) && (!is.null(out$method) || !is.null(out$fix) || !is.null(out$tie) ||
      !is.null(out$ordered) || !is.null(out$cut))) {
    stop(sprintf("jaba_model: censor() is for observed data; `%s` cannot combine censor() with fix/tie/ordered/cut/method", name),
      call. = FALSE)
  }
  if (!is.null(out$method) && (!is.null(out$fix) || !is.null(out$tie) || !is.null(out$ordered) || !is.null(out$cut))) {
    stop(sprintf("jaba_model: `%s` cannot combine integration (`|> %s()`) with fix()/tie()/ordered()/cut()",
      name, out$method$name), call. = FALSE)
  }
  if (!is.null(out$ordered) && !is.null(out$fix) && is.null(out$tie)) {
    stop(sprintf(
      "jaba_model: `%s` cannot combine ordered() with fix() directly (fixing inside an ordered transform fixes log-differences); use `|> ordered() |> fix(...) |> tie(...)` to fix an entire anchor slice",
      name
    ), call. = FALSE)
  }
  out
}

# 檢查並標準化推論設定項目（供 dsl_set_inference 與 dsl_translate(inference = ) 使用）
dsl_parse_inference_spec <- function(spec, var) {
  if (is.null(spec) || (is.character(spec) && length(spec) == 1L && identical(spec, "fixed"))) {
    return(list(clear = TRUE))
  }
  if (is.character(spec) && length(spec) == 1L) {
    if (!spec %in% names(dsl_methods)) {
      stop(sprintf("jaba_model: unknown inference strategy `%s` for `%s`; choose from %s or \"fixed\"",
        spec, var, paste(names(dsl_methods), collapse = ", ")), call. = FALSE)
    }
    return(list(name = dsl_method_canonical(spec), args = list()))
  }
  if (is.list(spec) && length(spec) >= 1L) {
    nm <- names(spec) %||% rep("", length(spec))
    if (nm[1] == "" && is.character(spec[[1]]) && length(spec[[1]]) == 1L) {
      strat <- spec[[1]]
      rest <- spec[-1]
    } else if ("strategy" %in% nm && is.character(spec[["strategy"]]) && length(spec[["strategy"]]) == 1L) {
      strat <- spec[["strategy"]]
      rest <- spec[nm != "strategy"]
    } else if ("method" %in% nm && is.character(spec[["method"]]) && length(spec[["method"]]) == 1L &&
        spec[["method"]] %in% c(names(dsl_methods), "fixed")) {
      strat <- spec[["method"]]
      rest <- spec[-match("method", nm)]
    } else {
      stop(sprintf("jaba_model: inference spec for `%s` must be a strategy name or list(\"quadrature\", points = 15)", var),
        call. = FALSE)
    }
    if (identical(strat, "fixed")) return(list(clear = TRUE))
    if (!strat %in% names(dsl_methods)) {
      stop(sprintf("jaba_model: unknown inference strategy `%s` for `%s`", strat, var), call. = FALSE)
    }
    rnm <- names(rest) %||% rep("", length(rest))
    allowed <- dsl_methods[[strat]]$args
    if (length(rest) > 0L && (any(rnm == "") || !all(rnm %in% allowed) || anyDuplicated(rnm))) {
      takes <- if (length(allowed) == 0L) "no arguments" else paste0(allowed, " =", collapse = ", ")
      stop(sprintf("jaba_model: inference strategy %s for `%s` takes %s", strat, var, takes), call. = FALSE)
    }
    return(list(name = dsl_method_canonical(strat), args = rest, evaluated = TRUE))
  }
  stop(sprintf("jaba_model: invalid inference spec for `%s`", var), call. = FALSE)
}

#' Override latent-variable inference strategies on a `jaba_dsl` blueprint
#'
#' Returns a new `jaba_dsl` blueprint with updated inference strategies without
#' mutating the original model definition. Variables declared with `|> latent()`
#' (or any existing marginalization pipe) can be switched between `"quadrature"`,
#' `"laplace"`, `"grid"`, `"enumerate"`, `"vi"`, or `"fixed"`.
#'
#' @param model A `jaba_dsl` object created by [jaba_model()].
#' @param ... Named inference specifications, e.g.
#'   `theta = "laplace"`, `theta = list("quadrature", points = 15)`,
#'   `u = "laplace"`, `z = "enumerate"`.
#' @return A new `jaba_dsl` object with updated `$inference`.
#' @export
dsl_set_inference <- function(model, ...) {
  if (!inherits(model, "jaba_dsl")) {
    stop("jaba_model: dsl_set_inference() requires a `jaba_dsl` object from jaba_model()", call. = FALSE)
  }
  specs <- list(...)
  if (length(specs) == 0L) return(model)
  nm <- names(specs) %||% rep("", length(specs))
  if (any(nm == "") || anyDuplicated(nm)) {
    stop("jaba_model: dsl_set_inference() arguments must all have unique variable names", call. = FALSE)
  }
  parsed <- stats::setNames(lapply(nm, \(v) dsl_parse_inference_spec(specs[[v]], v)), nm)
  out <- model
  out$inference <- utils::modifyList(out$inference %||% list(), parsed)
  out
}

# 解析 LHS：單一變數名 y 或多結果 c(y1, y2, ...)
dsl_parse_lhs_vars <- function(lhs) {
  if (is.name(lhs)) return(as.character(lhs))
  if (is.call(lhs) && identical(lhs[[1]], as.name("c")) && length(lhs) >= 3L) {
    items <- as.list(lhs)[-1]
    if (!all(vapply(items, is.name, logical(1)))) {
      stop("jaba_model: multi-outcome LHS must be plain variable names, e.g. `c(y, rt)`: ", deparse1(lhs), call. = FALSE)
    }
    nms <- vapply(items, as.character, character(1))
    if (anyDuplicated(nms)) {
      stop("jaba_model: duplicate variable on LHS: ", deparse1(lhs), call. = FALSE)
    }
    return(nms)
  }
  stop("jaba_model: the left side must be a plain name (or `c(y1, y2)` for joint mixture/loglik), not ",
    deparse1(lhs), call. = FALSE)
}

# 將單一 `obs ~ dist(...)` 或 `{ obs1 ~ dist1(...); obs2 ~ dist2(...) }` 轉成對數密度呼叫式子
# 回傳 list(expr = call, targets = character)
dsl_mix_comp_expr <- function(comp, default_obs = NULL, strict = TRUE) {
  to_lpdf <- function(obs_sym, rhs) {
    if (!is.name(obs_sym)) {
      stop("jaba_model: mixture() target must be a variable name: ", deparse1(obs_sym), call. = FALSE)
    }
    if (!is.call(rhs) || !is.name(rhs[[1]]) || !as.character(rhs[[1]]) %in% names(dsl_dist_table())) {
      stop("jaba_model: mixture() component must be a distribution call: ", deparse1(rhs), call. = FALSE)
    }
    m <- dsl_match(rhs)
    spec <- dsl_dist_table()[[m$dist]]
    if (!is.null(spec$out) || !is.function(spec$ir) || length(spec$vec) > 0L || length(spec$mat) > 0L) {
      stop(sprintf("jaba_model: mixture() component `%s()` is not supported (use scalar-parameter univariate distributions)",
        m$dist), call. = FALSE)
    }
    if (!is.null(m$lower) || !is.null(m$upper)) {
      stop(sprintf("jaba_model: mixture() component `%s()` does not support lower=/upper= truncation", m$dist),
        call. = FALSE)
    }
    if (!is.null(m$dim) || !is.null(m$observed)) {
      stop("jaba_model: do not set `dim =` or `observed =` inside a mixture() component; set `observed = TRUE` on mixture()",
        call. = FALSE)
    }
    m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
    ir_call <- spec$ir(m$args)
    d_nm <- as.character(ir_call[[1]])
    if (d_nm %in% c("T", "dflat", "dhalfflat")) {
      stop(sprintf("jaba_model: mixture() component `%s()` is not supported; use a distribution without truncation", m$dist), call. = FALSE)
    }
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
    list(expr = as.call(c(list(as.name(paste0("lpdf_", d_nm)), obs_sym), d_args)),
         targets = as.character(obs_sym))
  }
  if (!is.null(default_obs)) return(to_lpdf(default_obs, comp))
  if (is.call(comp) && identical(comp[[1]], as.name("~"))) {
    return(to_lpdf(comp[[2]], comp[[3]]))
  }
  if (is.call(comp) && identical(comp[[1]], as.name("{"))) {
    items <- as.list(comp)[-1]
    if (length(items) == 0L) stop("jaba_model: empty component block in mixture()", call. = FALSE)
    parts <- lapply(items, \(it) {
      if (!is.call(it) || !identical(it[[1]], as.name("~"))) {
        stop("jaba_model: each line in a mixture() block must be `obs ~ dist(...)`: ", deparse1(it), call. = FALSE)
      }
      to_lpdf(it[[2]], it[[3]])
    })
    return(list(
      expr = Reduce(\(a, b) call("+", a, b), lapply(parts, `[[`, "expr")),
      targets = unique(unlist(lapply(parts, `[[`, "targets"), use.names = FALSE))
    ))
  }
  stop("jaba_model: mixture() component must be `obs ~ dist(...)` or `{ ... }`: ", deparse1(comp), call. = FALSE)
}

dsl_parse_observed_flag <- function(val, where) {
  if (is.null(val)) return(NULL)
  if (!is.logical(val) || length(val) != 1L || is.na(val)) {
    stop(sprintf("jaba_model: `observed` in %s must be TRUE or FALSE", where), call. = FALSE)
  }
  val
}

# 解析 mixture(weight, comp1, ..., compK, observed = TRUE)
dsl_parse_mixture <- function(rhs, lhs_vars = NULL, strict = TRUE) {
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  obs_flag <- NULL
  if ("observed" %in% nm) {
    obs_flag <- dsl_parse_observed_flag(args[["observed"]], "mixture()")
    keep <- nm != "observed"
    args <- args[keep]
    nm <- nm[keep]
  }
  bad_nm <- nm[nm != ""]
  if (length(bad_nm) > 0L) {
    stop(sprintf("jaba_model: mixture() takes positional (weight, comp1, ..., compK) plus optional observed = TRUE, not `%s`",
      bad_nm[1]), call. = FALSE)
  }
  if (length(args) < 3L) {
    stop("jaba_model: mixture() needs a weight and at least two components: mixture(w, comp1, comp2, ...)", call. = FALSE)
  }
  w_expr <- dsl_rename_funs(args[[1]], strict = strict)
  comp_raw <- args[-1]
  default_obs <- if (!is.null(lhs_vars) && length(lhs_vars) == 1L) as.name(lhs_vars[1]) else NULL
  parsed_comps <- lapply(comp_raw, dsl_mix_comp_expr, default_obs = default_obs, strict = strict)
  if (!is.null(lhs_vars) && length(lhs_vars) > 1L) {
    for (ci in seq_along(parsed_comps)) {
      tgs <- parsed_comps[[ci]]$targets
      if (!setequal(tgs, lhs_vars)) {
        stop(sprintf(
          "jaba_model: mixture() component %d models (%s), which does not match LHS c(%s)",
          ci, paste(tgs, collapse = ", "), paste(lhs_vars, collapse = ", ")
        ), call. = FALSE)
      }
    }
  }
  all_targets <- unique(unlist(lapply(parsed_comps, `[[`, "targets"), use.names = FALSE))
  list(
    kind = "stoch",
    name = NA_character_,
    standalone_ll = TRUE,
    lhs_vars = lhs_vars %||% all_targets,
    dist = "loglik",
    args = list(),
    mixture = list(weight = w_expr, comps = lapply(parsed_comps, `[[`, "expr")),
    dim = NULL, lower = NULL, upper = NULL, observed = obs_flag,
    method = NULL, fix = NULL, tie = NULL, ordered = NULL, cut = NULL, censor = NULL
  )
}

# 一個敘述 → list(kind = "stoch"／"determ", ...)
dsl_statement <- function(s, strict = TRUE) {
  # 獨立裸 loglik(expr)：strict = TRUE 禁用，strict = FALSE 維持舊相容
  if (is.call(s) && identical(s[[1]], as.name("loglik"))) {
    if (isTRUE(strict)) {
      stop("jaba_model (strict): bare `loglik(...)` is not allowed; write `y ~ loglik(expr, observed = TRUE)` or `c(y1, y2) ~ loglik(expr, observed = TRUE)` (or use strict = FALSE in dsl_translate() or cond_model())",
        call. = FALSE)
    }
    if (length(s) != 2L) {
      stop("jaba_model: write standalone loglik(expr) with one log-likelihood expression", call. = FALSE)
    }
    return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE, lhs_vars = character(),
      dist = "loglik", args = list(ll = dsl_rename_funs(s[[2]], strict = strict)),
      dim = NULL, lower = NULL, upper = NULL, observed = NULL,
      method = NULL, fix = NULL, tie = NULL, ordered = NULL, cut = NULL, censor = NULL))
  }
  # 獨立裸 mixture(w, ...)：strict = TRUE 禁用，strict = FALSE 維持舊相容
  if (is.call(s) && identical(s[[1]], as.name("mixture"))) {
    if (isTRUE(strict)) {
      stop("jaba_model (strict): bare `mixture(...)` is not allowed; write `y ~ mixture(w, d1, d2, observed = TRUE)` or `c(y1, y2) ~ mixture(w, { ... }, { ... }, observed = TRUE)` (or use strict = FALSE in dsl_translate() or cond_model())",
        call. = FALSE)
    }
    return(dsl_parse_mixture(s, lhs_vars = NULL, strict = strict))
  }
  if (!is.call(s) || !(identical(s[[1]], as.name("<-")) || identical(s[[1]], as.name("~")))) {
    stop("jaba_model: each statement is `x ~ dist(...)` or `x <- expression`; for loops are not allowed ",
      "(write the statement vectorized): ", deparse1(s), call. = FALSE)
  }
  is_tilde <- identical(s[[1]], as.name("~"))
  lhs_vars <- dsl_parse_lhs_vars(s[[2]])
  rhs <- s[[3]]

  # 單一或多結果混合敘述：y ~ mixture(...) 或 c(y, rt) ~ mixture(...)
  if (is_tilde && is.call(rhs) && identical(rhs[[1]], as.name("mixture"))) {
    return(dsl_parse_mixture(rhs, lhs_vars = lhs_vars, strict = strict))
  }
  # 多結果自訂對數概似：c(y, rt) ~ loglik(expr, observed = TRUE)
  if (is_tilde && length(lhs_vars) > 1L) {
    if (is.call(rhs) && identical(rhs[[1]], as.name("loglik"))) {
      m <- dsl_match(rhs)
      m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
      return(list(kind = "stoch", name = NA_character_, standalone_ll = TRUE, lhs_vars = lhs_vars,
        dist = "loglik", args = m$args, dim = NULL, lower = NULL, upper = NULL, observed = m$observed,
        method = NULL, fix = NULL, tie = NULL, ordered = NULL, cut = NULL, censor = NULL))
    }
    stop("jaba_model: multi-outcome LHS `c(...)` is only supported with mixture() or loglik(): ", deparse1(s), call. = FALSE)
  }

  name <- lhs_vars[1]
  peeled <- dsl_peel_pipes(rhs, name, strict = strict)
  base_rhs <- peeled$rhs
  is_dist <- is.call(base_rhs) && is.name(base_rhs[[1]]) && as.character(base_rhs[[1]]) %in% names(dsl_dist_table())

  if (!is_tilde) {
    if (is_dist || !is.null(peeled$method) || !is.null(peeled$fix) || !is.null(peeled$tie) ||
        !is.null(peeled$ordered) || !is.null(peeled$cut) || !is.null(peeled$censor)) {
      stop(sprintf("jaba_model: a distribution or pipe modifier is written with `~`: %s ~ %s", name, deparse1(s[[3]])),
        call. = FALSE)
    }
    return(list(kind = "determ", name = name, value = dsl_rename_funs(base_rhs, strict = strict)))
  }

  if (!is_dist) stop("jaba_model: the right side of `~` must be a distribution: ", deparse1(s), call. = FALSE)
  m <- dsl_match(base_rhs)
  m$args <- lapply(m$args, dsl_rename_funs, strict = strict)
  m$lower <- dsl_rename_funs(m$lower, strict = strict)
  m$upper <- dsl_rename_funs(m$upper, strict = strict)
  c(list(kind = "stoch", name = name, method = peeled$method, fix = peeled$fix, tie = peeled$tie,
    ordered = peeled$ordered, cut = peeled$cut, censor = peeled$censor), m)
}

# 分配呼叫的引數依名稱對好（位置引數依 dsl_dists 的順序），dim / lower / upper / observed 另外取出
dsl_match <- function(rhs) {
  dist <- as.character(rhs[[1]])
  spec <- dsl_dist_table()[[dist]]
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  dim <- args[["dim"]]
  lower <- args[["lower"]]
  upper <- args[["upper"]]
  observed <- dsl_parse_observed_flag(args[["observed"]], paste0(dist, "()"))
  extra <- c("dim", "lower", "upper", "observed")
  args <- args[!nm %in% extra]
  nm <- nm[!nm %in% extra]
  bad <- setdiff(nm[nm != ""], spec$args)
  if (length(bad) > 0L) {
    stop(sprintf("jaba_model: %s() has no argument %s; its arguments are %s, dim, lower, upper, observed", dist,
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
  list(dist = dist, args = args, dim = dim, lower = lower, upper = upper, observed = observed)
}

# 內建的分配加上使用者登記的。登記的方式是 options(jaba.ir.custom_dists = list(名稱 = 引數名稱的向量))，
# 只收每列一個數、引數都是純量的分配，翻成 IR 的 d_<名稱>(引數 = ...)。
# 密度不在 jaba.ir 裡：後端要認得 d_<名稱>（jaba 用 cond_distribution() 登記）
dsl_dist_table <- function() {
  custom <- getOption("jaba.ir.custom_dists", list())
  if (length(custom) == 0L) return(dsl_dists)
  clash <- intersect(names(custom), names(dsl_dists))
  if (length(clash) > 0L) {
    stop(sprintf("jaba_model: custom distribution `%s` has the name of a built-in distribution", clash[1]), call. = FALSE)
  }
  c(dsl_dists, lapply(stats::setNames(names(custom), names(custom)), \(nm) {
    args <- as.character(custom[[nm]])
    list(args = args, ir = \(a) {
      missing <- setdiff(args, names(a))
      if (length(missing) > 0L) {
        stop(sprintf("jaba_model: %s() needs the argument %s", nm, paste(missing, collapse = ", ")), call. = FALSE)
      }
      as.call(c(list(as.name(paste0("d_", nm))), a[args]))
    })
  }))
}

# lower =、upper = 可用的分配：翻成截斷 T(分配, lower, upper)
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

# 矩陣或三維參數的界限：對到軸以後每個元素要剩一個數
dsl_check_bound <- function(s, b, dim, ctx) {
  left <- setdiff(all.vars(s[[b]]), names(Filter(\(d) identical(as.integer(d), 1L), ctx$dims)))
  bad <- Filter(\(v) is.null(ctx$dims[[v]]) || prod(ctx$dims[[v]]) > 1L, left)
  rows <- tryCatch(dsl_rows(s[[b]], ctx$dims), error = \(err) NA_integer_)
  if (identical(rows, 1L)) return(invisible())
  size <- paste(dim, collapse = " x ")
  what <- if (length(bad) == 1L) sprintf(", and `%s` has %s", bad, paste(ctx$dims[[bad]], collapse = " x ")) else ""
  stop(sprintf(paste0("jaba_model: `%s` of `%s` does not fit its dimensions %s%s. It can be one number, a %s array with one value ",
    "for every element, or a vector as long as one axis (%s), when the axes differ in length or have names"), b, s$name, size, what, size,
  paste(dim, collapse = " or ")), call. = FALSE)
}

dsl_is_empty <- function(x) is.symbol(x) && !nzchar(as.character(x))

dsl_dims_of <- function(v, dims) {
  d <- dims[[v]]
  if (is.null(d)) stop(sprintf("jaba_model: `%s` is used before it is defined (and is not in `data`)", v), call. = FALSE)
  d
}

# 在 ctx$env 下安全求值（strict = TRUE 時不滲漏外部環境，並給清楚的錯誤訊息）
dsl_eval <- function(expr, ctx, label = deparse1(expr), env = ctx$env) {
  tryCatch(
    eval(expr, env),
    error = function(err) {
      if (isTRUE(ctx$strict)) {
        stop(sprintf(
          "jaba_model (strict): cannot evaluate `%s` from `data` alone (outer R environment is closed in strict mode): %s",
          label, conditionMessage(err)
        ), call. = FALSE)
      }
      stop(sprintf("jaba_model: cannot evaluate `%s`: %s", label, conditionMessage(err)), call. = FALSE)
    }
  )
}

# 解析 dim = ...：支援數值、具名數值 c(person = N, item = J)、與 coords 字串向量 c("person", "item")
dsl_eval_dim <- function(dim_expr, ctx, name) {
  if (is.null(dim_expr)) return(list(dims = NULL, dim_names = NULL))
  val <- dsl_eval(dim_expr, ctx, paste0("dim of `", name, "`"))
  if (is.character(val)) {
    if (length(val) == 0L || anyNA(val) || any(!nzchar(val))) {
      stop(sprintf("jaba_model: character dim of `%s` must be non-empty coordinate names", name), call. = FALSE)
    }
    if (is.null(ctx$coords)) {
      stop(sprintf("jaba_model: dim = c(%s) for `%s` requires `coords = list(...)` in dsl_translate()",
        paste0("\"", val, "\"", collapse = ", "), name), call. = FALSE)
    }
    miss <- setdiff(val, names(ctx$coords))
    if (length(miss) > 0L) {
      stop(sprintf("jaba_model: dim of `%s` references unknown coord(s): %s (available: %s)",
        name, paste(miss, collapse = ", "), paste(names(ctx$coords), collapse = ", ")), call. = FALSE)
    }
    if (anyDuplicated(val)) {
      dup_ax <- val[duplicated(val)][1L]
      stop(sprintf("jaba_model: dim of `%s` has duplicate axis name `%s`; every axis must have a unique name",
        name, dup_ax), call. = FALSE)
    }
    dims <- as.integer(vapply(val, \(cn) length(ctx$coords[[cn]]), integer(1)))
    return(list(dims = dims, dim_names = as.character(val)))
  }
  if (!is.numeric(val) || length(val) == 0L || anyNA(val) || any(val < 1) || any(val != floor(val))) {
    stop(sprintf("jaba_model: dim of `%s` must be positive integer(s) or coordinate name(s)", name), call. = FALSE)
  }
  nm <- names(val)
  dims <- as.integer(unname(val))
  dim_names <- NULL
  if (!is.null(nm) && any(nzchar(nm))) {
    if (any(!nzchar(nm))) {
      stop(sprintf("jaba_model: dim of `%s` mixes named and unnamed axes; name all axes or none", name), call. = FALSE)
    }
    if (anyDuplicated(nm)) {
      dup_ax <- nm[duplicated(nm)][1L]
      stop(sprintf("jaba_model: dim of `%s` has duplicate axis name `%s`; every axis must have a unique name",
        name, dup_ax), call. = FALSE)
    }
    dim_names <- nm
    if (!is.null(ctx$coords)) {
      for (a in seq_along(dim_names)) {
        cn <- dim_names[a]
        if (cn %in% names(ctx$coords) && length(ctx$coords[[cn]]) != dims[a]) {
          stop(sprintf("jaba_model: dim `%s` = %d for `%s` conflicts with length(coords$%s) = %d",
            cn, dims[a], name, cn, length(ctx$coords[[cn]])), call. = FALSE)
        }
      }
    }
  }
  list(dims = dims, dim_names = dim_names)
}

# 幾個列數要一致：1 或同一個 n
dsl_common <- function(r, e) {
  n <- max(c(1L, r))
  if (any(r != 1L & r != n)) {
    stop(sprintf("jaba_model: lengths %s do not match in %s", paste(unique(r), collapse = " and "), deparse1(e)), call. = FALSE)
  }
  n
}

# 每列一個數的式子有幾列（1 = 不隨列變）。多維陣列要用索引取出一個數：lambda[item, 2] 或 cut[item, 1, group]
dsl_rows <- function(e, dims, in_red = FALSE) {
  if (is.numeric(e) || is.logical(e)) {
    if (length(e) != 1L) stop("jaba_model: write vectors of numbers in `data`, not in the code", call. = FALSE)
    return(1L)
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, dims)
    if (length(d) > 1L) stop(sprintf("jaba_model: `%s` is an array; index it, as in %s[rows, 1]", v, v), call. = FALSE)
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
      stop("jaba_model: an empty index (a whole slice) is only allowed inside ",
        paste0(dsl_reducers, "()", collapse = ", "), " and in the vector/matrix arguments of distributions: ",
        deparse1(e), call. = FALSE)
    }
    rows <- vapply(idx[!empty], \(ix) {
      if (!in_red || !dsl_is_range(ix)) return(dsl_rows(ix, dims))
      dsl_common(vapply(as.list(ix)[-1], dsl_rows, integer(1), dims = dims), e)
    }, integer(1))
    return(dsl_common(rows, e))
  }
  if (dsl_is_range(e)) {
    stop(sprintf(paste0("jaba_model: the range %s gives several values where every row needs one; ",
      "write the name alone (x: one value per row) or an index with one value per row (x[index]). ",
      "Ranges are allowed inside %s and in the vector arguments of distributions"), deparse1(e),
    paste0(dsl_reducers, "()", collapse = ", ")), call. = FALSE)
  }
  if (identical(e[[1]], as.name("("))) return(dsl_rows(e[[2]], dims, in_red))
  if (identical(e[[1]], as.name("c")) && length(e) > 2L) {
    stop("jaba_model: write vectors of numbers in `data`, not inline `c(...)`: ", deparse1(e), call. = FALSE)
  }
  red <- in_red || dsl_is_reducer(e)
  dsl_common(vapply(as.list(e)[-1], dsl_rows, integer(1), dims = dims, in_red = red), e)
}

# n 列的敘述：長度 n 的名稱加上 [i]，索引式裡也一樣（a[item] → a[item[i]]）。
# 彙總函數裡（in_red）的名稱是整個向量：w → w[1:K]
dsl_index <- function(e, dims, n, i, in_red = FALSE) {
  if (in_red && is.name(e)) {
    k <- dims[[as.character(e)]]
    if (length(k) == 1L && k > 1L) return(call("[", e, call(":", 1L, as.integer(k))))
  }
  is_br <- is.call(e) && identical(e[[1]], as.name("["))
  if (is_br && is.name(e[[2]])) {
    d <- dims[[as.character(e[[2]])]]
    for (k in seq_along(e)[-(1:2)]) {
      if (dsl_is_empty(e[[k]]) && length(d) == length(e) - 2L) e[[k]] <- call(":", 1L, as.integer(d[k - 2L]))
    }
  }
  red <- !is_br && (in_red || dsl_is_reducer(e))
  if (n == 1L) {
    if (is.call(e)) for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_index(e[[k]], dims, n, i, red)
    return(e)
  }
  if (is.name(e)) {
    v <- as.character(e)
    k <- dims[[v]] %||% 1L
    if (length(k) == 1L && k == n) return(call("[", e, i))
    if (length(k) == 1L && k == 1L) return(e)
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

# 記下變數某一軸的標籤：索引它的因子的水準，或 coords 的座標。同一軸被兩組不同的標籤索引時作廢（NA），
# 之後照整數命名。因子的整數碼照水準的順序（預設是字母順序），不一定是資料裡出現的順序，
# 所以 a[1] 是哪一題要看水準，後端用這份標籤把元素叫成 a[水準]
dsl_note_labels <- function(ctx, v, ax, lv) {
  cur <- ctx$axis_labels[[v]] %||% list()
  key <- as.character(ax)
  old <- cur[[key]]
  cur[[key]] <- if (is.null(old) || identical(old, as.character(lv))) as.character(lv) else NA_character_
  ctx$axis_labels[[v]] <- cur
  invisible(NULL)
}

# 每個變數每一軸的標籤（沒有就是 NULL）。長度要等於那一軸的大小，而且不重複，否則不用
dsl_axis_labels <- function(ctx) {
  out <- list()
  vars <- unique(c(names(ctx$axis_labels), names(ctx$dim_names)))
  for (v in vars) {
    d <- ctx$dims[[v]]
    if (is.null(d)) next
    lab <- vector("list", length(d))
    for (a in seq_along(d)) {
      l <- ctx$axis_labels[[v]][[as.character(a)]]
      cn <- ctx$dim_names[[v]]
      if (is.null(l) && !is.null(cn) && length(cn) >= a && !is.null(ctx$coords) && !is.null(ctx$coords[[cn[a]]])) {
        l <- as.character(ctx$coords[[cn[a]]])
      }
      if (is.character(l) && !anyNA(l) && length(l) == d[a] && !anyDuplicated(l)) lab[[a]] <- l
    }
    if (any(!vapply(lab, is.null, logical(1)))) out[[v]] <- lab
  }
  out
}

# 將索引處的 factor / character 資料向量對齊 coords 座標軸（避免 alphabetical factor 置換與非數值索引退化）
dsl_map_coord_idx <- function(e, ctx) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    dn_v <- ctx$dim_names[[v]]
    idx_list <- as.list(e)[-(1:2)]
    for (ax in seq_along(idx_list)) {
      if (dsl_is_empty(idx_list[[ax]])) next
      ix <- idx_list[[ax]]
      if (is.name(ix)) {
        nm <- as.character(ix)
        if (!is.null(ctx$orig_data) && nm %in% names(ctx$orig_data)) {
          raw_col <- ctx$orig_data[[nm]]
          if (is.factor(raw_col) || is.character(raw_col)) {
            ax_coord <- if (!is.null(dn_v) && length(dn_v) >= ax) dn_v[ax] else NULL
            if (!is.null(ax_coord) && nzchar(ax_coord) && !is.null(ctx$coords) && !is.null(ctx$coords[[ax_coord]])) {
              lvls <- as.character(ctx$coords[[ax_coord]])
              chr <- as.character(raw_col)
              mapped <- match(chr, lvls)
              bad_v <- unique(chr[!is.na(chr) & is.na(mapped)])
              if (length(bad_v) > 0L) {
                stop(sprintf("jaba_model: index `%s` into `%s` contains value(s) not in `coords$%s`: %s",
                  nm, v, ax_coord, paste(utils::head(bad_v, 5L), collapse = ", ")), call. = FALSE)
              }
              if (!is.null(ctx$mapped_coord_of[[nm]]) && !identical(ctx$mapped_coord_of[[nm]], lvls)) {
                stop(sprintf("jaba_model: factor/character index `%s` is used across axes with incompatible `coords` levels", nm),
                  call. = FALSE)
              }
              ctx$mapped_coord_of[[nm]] <- lvls
              ctx$overrides[[nm]] <- as.integer(mapped)
              ctx$env[[nm]] <- as.integer(mapped)
              dsl_note_labels(ctx, v, ax, lvls)
            } else if (is.character(raw_col)) {
              stop(sprintf("jaba_model: character index `%s` into `%s` requires `coords = list(...)` and a named coordinate dimension on `%s`",
                nm, v, v), call. = FALSE)
            } else {
              # factor 但目標軸無具名 coords：轉為整數代碼存入 overrides，讓 ir_ref 辨識為靜態數值索引而非全向量讀取
              if (is.null(ctx$mapped_coord_of[[nm]])) {
                ctx$overrides[[nm]] <- as.integer(raw_col)
                ctx$env[[nm]] <- as.integer(raw_col)
              }
              dsl_note_labels(ctx, v, ax, levels(raw_col))
            }
          }
        }
      } else {
        e[[ax + 2L]] <- dsl_map_coord_idx(ix, ctx)
      }
    }
    return(e)
  }
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_map_coord_idx(e[[k]], ctx)
  e
}

# X %*% beta（X 是 n × p 的矩陣名稱、beta 是長度 p 的向量）→ 每列 inprod(X[X_row, ], beta)
dsl_matmul <- function(e, ctx) {
  e <- dsl_map_coord_idx(e, ctx)
  if (!is.call(e)) return(e)
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) e[[k]] <- dsl_matmul(e[[k]], ctx)
  if (!identical(e[[1]], as.name("%*%"))) return(e)
  a <- e[[2]]
  d <- if (is.name(a)) ctx$dims[[as.character(a)]]
  if (length(d) != 2L) {
    stop("jaba_model: write a matrix product as X %*% beta with a matrix name X: ", deparse1(e), call. = FALSE)
  }
  rn <- dsl_new_name(ctx, paste0(as.character(a), "_row"))
  ctx$constants[[rn]] <- seq_len(d[1])
  ctx$dims[[rn]] <- as.integer(d[1])
  call("inprod", as.call(list(as.name("["), a, as.name(rn), quote(expr = ))), e[[3]])
}

# 敘述依相依關係排序（宣告式，順序不影響意思）；有循環就報錯
dsl_order <- function(stmts) {
  nms <- vapply(stmts, `[[`, character(1), "name")
  deps <- lapply(stmts, \(s) {
    parts <- c(list(s$value, s$dim, s$fix, s$tie, s$lower, s$upper), s$args, s$censor, s$method$args)
    if (!is.null(s$mixture)) {
      parts <- c(parts, list(s$mixture$weight), s$mixture$comps)
    }
    v <- unique(unlist(lapply(parts, \(p) if (is.null(p)) character(0) else all.vars(p))))
    setdiff(intersect(v, nms), c(s$name, s$lhs_vars))
  })
  placed <- logical(length(stmts))
  ord <- integer(0)
  while (length(ord) < length(stmts)) {
    ready <- which(!placed & vapply(deps, \(d) all(d %in% nms[placed]), logical(1)))
    if (length(ready) == 0L) {
      stop("jaba_model: these statements depend on each other in a cycle: ", paste(nms[!placed], collapse = ", "),
        call. = FALSE)
    }
    placed[ready[1]] <- TRUE
    ord <- c(ord, ready[1])
  }
  stmts[ord]
}

# 只用到資料的式子（rep(1, K)、diag(2)）：先算出來，存成常數
dsl_constant <- function(e, ctx, label) {
  if (!all(all.vars(e) %in% ctx$data_names)) return(NULL)
  value <- dsl_eval(e, ctx, label, env = dsl_fold_env(ctx))
  nm <- label
  while (nm %in% ctx$taken) nm <- paste0(nm, "_")
  ctx$taken <- c(ctx$taken, nm)
  ctx$constants[[nm]] <- value
  ctx$dims[[nm]] <- dim(value) %||% length(value)
  as.name(nm)
}

# 向量引數 → list(expr, K)：支援 1D 名稱、2D 切片 v[rows, ] / v[, col]、3D 切片 v[item, , group]、或資料常數式
dsl_vec_arg <- function(e, ctx, n, i, label, target_axis = NULL) {
  if (is.call(e) && !identical(e[[1]], as.name("["))) {
    # 資料的長度不只一種（每列一個值的 x 乘上每類一個值的 v）：不能整個算一次，R 會循環補齊
    cn <- if (dsl_has_empty(e) || dsl_mixed_lengths(e, ctx)) NULL else dsl_constant(e, ctx, label)
    if (is.null(cn)) return(dsl_vec_expr(e, ctx, n, i, label, target_axis))
    e <- cn
  }
  if (is.name(e)) {
    v <- as.character(e)
    d <- dsl_dims_of(v, ctx$dims)
    if (length(d) > 1L) stop(sprintf("jaba_model: `%s` is an array; slice one axis, as in %s[rows, ]", v, v), call. = FALSE)
    k_ax <- if (!is.null(ctx$dim_names[[v]])) ctx$dim_names[[v]][1L] else NULL
    return(list(expr = call("[", e, call(":", 1L, as.integer(d))), K = as.integer(d), k_axis = k_ax))
  }
  if (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, ctx$dims)
    idx <- as.list(e)[-(1:2)]
    ranged <- vapply(idx, dsl_is_range, logical(1))
    if (length(idx) != length(d) || (length(d) < 2L && !any(ranged))) {
      stop(sprintf("jaba_model: `%s` has %d dimension(s); cannot slice as %s", v, length(d), deparse1(e)), call. = FALSE)
    }
    empty <- which(vapply(idx, dsl_is_empty, logical(1)) | ranged)
    if (length(empty) != 1L) {
      stop(sprintf("jaba_model: vector slice `%s` must leave exactly one axis empty or give it a range (e.g. %s[rows, ] or %s[item, , group])",
        deparse1(e), v, v), call. = FALSE)
    }
    for (ax in setdiff(seq_along(idx), empty)) {
      rows <- dsl_rows(idx[[ax]], ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: index on axis %d of %s must have length 1 or %d", ax, deparse1(e), n), call. = FALSE)
      }
      e[[ax + 2L]] <- dsl_index(idx[[ax]], ctx$dims, n, i)
    }
    rng <- c(1L, as.integer(d[empty]))
    if (ranged[empty]) {
      ends <- as.list(idx[[empty]])[-1]
      if (!all(unlist(lapply(ends, all.vars)) %in% ctx$data_names)) {
        stop(sprintf("jaba_model: the range in %s must use numbers or `data` only", deparse1(e)), call. = FALSE)
      }
      vals <- lapply(ends, dsl_eval, ctx = ctx, env = dsl_index_env(ctx))
      if (any(lengths(vals) != 1L)) {
        stop(sprintf("jaba_model: the range in %s must be the same in every row", deparse1(e)), call. = FALSE)
      }
      rng <- vapply(vals, as.integer, integer(1))
      if (rng[1] > rng[2]) stop(sprintf("jaba_model: the range in %s runs backwards", deparse1(e)), call. = FALSE)
    }
    e[[empty + 2L]] <- call(":", rng[1], rng[2])
    k_ax <- if (!is.null(ctx$dim_names[[v]]) && length(ctx$dim_names[[v]]) >= empty) ctx$dim_names[[v]][empty] else NULL
    return(list(expr = e, K = rng[2] - rng[1] + 1L, k_axis = k_ax))
  }
  stop(sprintf("jaba_model: write the vector `%s` as a name, a 2D/3D slice (e.g. v[rows, ] or v[item, , group]), or an expression of data only",
    label), call. = FALSE)
}

# 逐元素的部分有沒有兩種以上的長度（1 不算）
dsl_mixed_lengths <- function(e, ctx) {
  lens <- integer()
  walk <- function(x) {
    if (is.name(x)) {
      d <- ctx$dims[[as.character(x)]]
      if (length(d) == 1L && d > 1L) lens <<- c(lens, as.integer(d))
    } else if (is.call(x) && !identical(x[[1]], as.name("[")) && !dsl_is_reducer(x) &&
      as.character(x[[1]])[1] %in% dsl_elementwise) {
      for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]])) walk(x[[k]])
    }
  }
  walk(e)
  length(unique(lens)) > 1L
}

# 引數在哪個值上一定有限、導數也有限（沒選到的那一邊改在這裡算）
dsl_safe_at <- c(log = 1, log10 = 1, log2 = 1, log1p = 0, sqrt = 1, exp = 0, expm1 = 0, cosh = 0, sinh = 0, tan = 0,
  logit = .5, qlogis = .5, probit = .5, qnorm = .5, cloglog = .5, acos = 0, asin = 0, atanh = 0, acosh = 2,
  gamma = 1, lgamma = 1, digamma = 1, trigamma = 1, factorial = 1, lfactorial = 1)

# ifelse(test, yes, no) 改寫成 test * yes + (1 - test) * no 時，沒選到的那一邊如果是 Inf 或 NaN，0 * Inf 會讓整列變成 NaN，
# 導數也是。所以那一邊裡分母、log() 這類函數的引數 x 換成 on * x + off * 安全的值：選到時是 x，沒選到時結果有限
dsl_guard_branch <- function(e, on, off) {
  p <- \(z) call("(", z)
  number <- function(x) {
    while (is.call(x) && as.character(x[[1]])[1] %in% c("(", "-") && length(x) == 2L) x <- x[[2]]
    is.numeric(x)
  }
  guard <- function(x, at) if (number(x)) x else p(call("+", call("*", p(on), p(x)), call("*", p(off), at)))
  walk <- function(x) {
    if (!is.call(x) || identical(x[[1]], as.name("["))) return(x)
    for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]])) x[[k]] <- walk(x[[k]])
    fn <- if (is.name(x[[1]])) as.character(x[[1]]) else ""
    if (fn == "/" && length(x) == 3L) x[[3]] <- guard(x[[3]], 1)
    if (fn %in% c("^", "pow") && length(x) == 3L && !(is.numeric(x[[3]]) && x[[3]] >= 1 && x[[3]] == round(x[[3]]))) {
      x[[2]] <- guard(x[[2]], 1)
      x[[3]] <- guard(x[[3]], 1)
    }
    if (fn %in% names(dsl_safe_at) && length(x) >= 2L) x[[2]] <- guard(x[[2]], dsl_safe_at[[fn]])
    x
  }
  walk(e)
}

# 翻好的式子（一列一個向量）裡，R 只給一個數的寫法：
# - ifelse(一個數, 向量, 向量) 只回傳第一個元素：改寫成 test * yes + (1 - test) * no，逐元素算
# - 兩個引數的 max()、min() 是全部元素的最大值：停下來
dsl_vec_elementwise <- function(e, label) {
  is_vec <- function(x) {
    if (!is.call(x) || dsl_is_reducer(x)) return(FALSE)
    if (identical(x[[1]], as.name("["))) return(any(vapply(as.list(x)[-(1:2)], dsl_is_range, logical(1))))
    any(vapply(as.list(x)[-1], is_vec, logical(1)))
  }
  walk <- function(x) {
    if (!is.call(x) || identical(x[[1]], as.name("[")) || dsl_is_reducer(x)) return(x)
    for (k in seq_along(x)[-1]) x[[k]] <- walk(x[[k]])
    fn <- if (is.name(x[[1]])) as.character(x[[1]]) else ""
    if (fn %in% c("max", "min") && is_vec(x)) {
      stop(sprintf("jaba_model: `%s()` in the vector `%s` gives one number, not one number per element. Write p%s(...): %s",
        fn, label, fn, deparse1(x)), call. = FALSE)
    }
    if (fn == "ifelse" && is_vec(x)) {
      a <- as.list(match.call(ifelse, x))[-1]
      if (length(a) == 3L && !is_vec(a$test)) {
        p <- \(z) call("(", z)
        # test 是數（0 是假，其他是真），不是比較式：先變成 0 或 1
        while (is.call(a$test) && identical(a$test[[1]], as.name("("))) a$test <- a$test[[2]]
        is_logic <- is.call(a$test) && as.character(a$test[[1]])[1] %in% c("==", "!=", "<", ">", "<=", ">=", "&", "|", "!")
        if (!is_logic) a$test <- call("!=", p(a$test), 0)
        off <- call("-", 1, p(a$test))
        yes <- dsl_guard_branch(a$yes, a$test, off)
        no <- dsl_guard_branch(a$no, off, a$test)
        return(p(call("+", call("*", p(a$test), p(yes)), call("*", p(off), p(no)))))
      }
    }
    x
  }
  walk(e)
}

# 向量的式子（a[item, ] * theta[person] + c[item, ] 或 exp(log_s)）
dsl_vec_expr <- function(e, ctx, n, i, label, target_axis = NULL) {
  # 預先掃描切片空軸名稱與 1D 變數座標／來源，於 N == K 時精確區分類別軸 [1:K] 與觀測軸 [i]
  slice_axes <- character()
  sym_1d <- character()
  scan_e <- function(x) {
    if (dsl_is_reducer(x)) return(invisible(NULL))
    if (is.call(x) && identical(x[[1]], as.name("["))) {
      idx_x <- as.list(x)[-(1:2)]
      emp <- which(vapply(idx_x, \(ix) dsl_is_empty(ix) || dsl_is_range(ix), logical(1)))
      if (length(emp) == 1L && is.name(x[[2]])) {
        vn <- as.character(x[[2]])
        dn_v <- ctx$dim_names[[vn]]
        if (!is.null(dn_v) && length(dn_v) >= emp && nzchar(dn_v[emp])) {
          slice_axes <<- unique(c(slice_axes, dn_v[emp]))
        }
      }
      return(invisible(NULL))
    }
    if (is.name(x)) {
      vn <- as.character(x)
      d <- ctx$dims[[vn]]
      if (!is.null(d) && length(d) == 1L && d != 1L) sym_1d <<- unique(c(sym_1d, vn))
      return(invisible(NULL))
    }
    if (is.call(x)) for (k in seq_along(x)[-1]) scan_e(x[[k]])
  }
  scan_e(e)

  k_axis_hint <- if (length(slice_axes) == 1L) slice_axes[1L] else NULL
  sym_n <- sym_1d[vapply(sym_1d, \(vn) identical(as.integer(ctx$dims[[vn]]), as.integer(n)), logical(1))]
  if (is.null(k_axis_hint) && length(sym_n) > 0L) {
    named_axes <- unique(unlist(lapply(sym_n, \(vn) ctx$dim_names[[vn]]), use.names = FALSE))
    named_axes <- setdiff(named_axes[nzchar(named_axes)], target_axis)
    has_unnamed_data <- any(vapply(sym_n, \(vn) (vn %in% ctx$data_names) && is.null(ctx$dim_names[[vn]]), logical(1)))
    if (length(named_axes) == 1L && (has_unnamed_data || any(!(sym_n %in% ctx$data_names)))) {
      k_axis_hint <- named_axes[1L]
    }
  }
  is_k_vec_sym <- function(vn, d, allow_n_as_k) {
    if (is.null(d) || length(d) != 1L || d == 1L) return(FALSE)
    if (d != n) return(TRUE)
    vn_ax <- if (!is.null(ctx$dim_names[[vn]])) ctx$dim_names[[vn]][1L] else NULL
    if (!is.null(k_axis_hint)) {
      if (!is.null(vn_ax) && identical(vn_ax, k_axis_hint)) return(TRUE)
      if (!is.null(vn_ax) && !identical(vn_ax, k_axis_hint)) return(FALSE)
      if (vn %in% ctx$data_names) return(FALSE)
    }
    if (!allow_n_as_k) return(FALSE)
    # allow_n_as_k 回退（N == K 且無切片）：若同時含模型參數與觀測資料欄位（如 alpha + beta * x），
    # 僅將模型參數視為 [1:K] 類別向量，資料共變項 x 維持逐觀測 x[i]
    # 資料欄位在這個回退裡一律維持逐觀測：沒有類別軸的線索時，長度 N 的資料是共變項，不是 K 個類別的值
    # （0.2.0 曾把 categorical(logit = g0 + z) 的 z 當成 z[1:K]，每個人拿到整個 z 當 logit，靜默算錯；2026-12-21）
    !(vn %in% ctx$data_names)
  }

  run_walk <- function(allow_n_as_k = FALSE) {
    K <- integer()
    walk <- function(x) {
      if (is.call(x) && (dsl_is_reducer(x) || (identical(x[[1]], as.name("[")) && !dsl_has_slice(x)))) {
        rows <- dsl_rows(x, ctx$dims)
        if (rows != 1L && rows != n) {
          stop(sprintf("jaba_model: %s in the vector `%s` has %d rows; it must have 1 or %d", deparse1(x), label, rows, n),
            call. = FALSE)
        }
        return(dsl_index(x, ctx$dims, n, i))
      }
      if (is.call(x) && identical(x[[1]], as.name("["))) {
        r <- dsl_vec_arg(x, ctx, n, i, label)
        K <<- c(K, r$K)
        return(r$expr)
      }
      if (is.name(x)) {
        vn <- as.character(x)
        d <- ctx$dims[[vn]]
        if (is_k_vec_sym(vn, d, allow_n_as_k)) {
          K <<- c(K, as.integer(d))
          return(call("[", x, call(":", 1L, as.integer(d))))
        }
        return(dsl_index(x, ctx$dims, n, i))
      }
      if (!is.call(x)) return(x)
      for (k in seq_along(x)[-1]) x[[k]] <- walk(x[[k]])
      x
    }
    list(expr = walk(e), K = K)
  }
  res <- run_walk(allow_n_as_k = FALSE)
  # 長度同時等於列數與類別數的名稱：沒有軸名也沒有索引時分不出是哪一個，停下來
  if (n > 1L && length(sym_n) > 0L && (length(res$K) == 0L || n %in% res$K)) {
    clear <- vapply(sym_n, \(vn) {
      ax <- ctx$dim_names[[vn]][1L]
      (!is.null(ax) && (!is.null(k_axis_hint) || ax %in% target_axis)) || (!is.null(k_axis_hint) && vn %in% ctx$data_names)
    }, logical(1))
    open <- sym_n[!clear]
    if (length(open) > (length(res$K) == 0L)) {
      stop(sprintf(paste0("jaba_model: in the vector `%s`, %s could be one value per row or one value per category, ",
        "because both numbers are %d. Say which: %s[1:%d] is one value per category; %s[row] with `row = 1:%d` in `data` ",
        "is one value per row: %s"), label, paste0("`", open, "`", collapse = " and "), n, open[1], n, open[1], n, deparse1(e)),
      call. = FALSE)
    }
  }
  if (length(res$K) == 0L && n > 1L) {
    res <- run_walk(allow_n_as_k = TRUE)
  }
  K <- res$K
  if (length(K) == 0L) {
    stop(sprintf(paste0("jaba_model: the vector `%s` needs a slice v[rows, ] or a vector of length K (for ",
      "example k01 * (g0 + g1 * z) with k01 = c(0, 1) in data): %s"), label, deparse1(e)), call. = FALSE)
  }
  if (length(unique(K)) != 1L) {
    stop(sprintf("jaba_model: the slices in the vector `%s` have different lengths (%s)", label, paste(unique(K), collapse = ", ")),
      call. = FALSE)
  }
  list(expr = dsl_vec_elementwise(res$expr, label), K = K[1])
}

# 矩陣引數 → list(expr, K)：K × K 的名稱、3D 切片 M[, , g]、或只用到資料的式子
dsl_mat_arg <- function(e, ctx, label, n = 1L, i = NULL) {
  if (is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    d <- dsl_dims_of(v, ctx$dims)
    idx <- as.list(e)[-(1:2)]
    empty <- which(vapply(idx, dsl_is_empty, logical(1)))
    if (length(d) == 3L && length(idx) == 3L && length(empty) == 2L) {
      if (d[empty[1]] != d[empty[2]]) {
        stop(sprintf("jaba_model: matrix slice `%s` must be square (got %d x %d)",
          deparse1(e), d[empty[1]], d[empty[2]]), call. = FALSE)
      }
      ax <- setdiff(1:3, empty)
      rows <- dsl_rows(idx[[ax]], ctx$dims)
      if (rows != 1L && rows != n) {
        stop(sprintf("jaba_model: index on axis %d of %s must have length 1 or %d", ax, deparse1(e), n), call. = FALSE)
      }
      e[[ax + 2L]] <- dsl_index(idx[[ax]], ctx$dims, n, i)
      K <- as.integer(d[empty[1]])
      rng <- call(":", 1L, K)
      e[[empty[1] + 2L]] <- rng
      e[[empty[2] + 2L]] <- rng
      return(list(expr = e, K = K))
    }
  }
  if (is.call(e)) {
    cn <- dsl_constant(e, ctx, label)
    if (is.null(cn)) stop(sprintf("jaba_model: write the matrix `%s` as a name, a 3D slice M[, , g], or an expression of data only", label), call. = FALSE)
    e <- cn
  }
  if (!is.name(e)) stop(sprintf("jaba_model: write the matrix `%s` as a name or an expression of data only", label), call. = FALSE)
  v <- as.character(e)
  d <- dsl_dims_of(v, ctx$dims)
  if (length(d) != 2L || d[1] != d[2]) stop(sprintf("jaba_model: `%s` must be a square matrix", v), call. = FALSE)
  rng <- call(":", 1L, as.integer(d[1]))
  list(expr = call("[", e, rng, rng), K = as.integer(d[1]))
}

# 一個分配的引數翻好：純量引數依 n 列加 [i]；向量、矩陣引數見上。回傳 list(args, K)
dsl_dist_args <- function(s, ctx, n, i, target_axis = NULL) {
  spec <- dsl_dist_table()[[s$dist]]
  out <- list()
  K <- integer()
  for (nm in names(s$args)) {
    e <- s$args[[nm]]
    label <- paste0(s$name, "_", nm)
    if (nm %in% spec$vec || (nm %in% spec$vec_maybe && dsl_has_slice(e))) {
      r <- dsl_vec_arg(e, ctx, n, i, label, target_axis)
      K <- c(K, r$K)
      out[[nm]] <- r$expr
    } else if (nm %in% spec$mat) {
      r <- dsl_mat_arg(e, ctx, label, n = n, i = i)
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
  if (length(unique(K)) > 1L) {
    stop(sprintf("jaba_model: the vector and matrix arguments of %s() for `%s` have different sizes (%s)", s$dist, s$name,
      paste(unique(K), collapse = ", ")), call. = FALSE)
  }
  list(args = out, K = if (length(K) > 0L) K[1] else NA_integer_)
}

dsl_loop <- function(stmt, var, n, from = 1L) {
  if (n < from) return(NULL)
  call("for", var, call(":", as.integer(from), as.integer(n)), stmt)
}

# 遞迴將表達式內所有範圍切片（如 s[1:K]、exp(log_s[1:K])、2 * s[g[i], 1:K]、R[1:K, 1:K]）的 1:K 換成純量索引 reps
dsl_replace_range_slots <- function(expr, reps) {
  if (!is.call(expr)) return(expr)
  if (identical(expr[[1]], as.name("["))) {
    out <- expr
    slot <- 0L
    for (k in seq_along(out)[-(1:2)]) {
      if (!dsl_is_empty(out[[k]]) && is.call(out[[k]]) && identical(out[[k]][[1]], as.name(":"))) {
        slot <- slot + 1L
        out[[k]] <- reps[[slot]]
      } else if (!dsl_is_empty(out[[k]])) {
        out[[k]] <- dsl_replace_range_slots(out[[k]], reps)
      }
    }
    return(out)
  }
  out <- expr
  for (k in seq_along(out)[-1]) {
    if (!dsl_is_empty(out[[k]])) out[[k]] <- dsl_replace_range_slots(out[[k]], reps)
  }
  out
}

# 2D / 3D 具名或無名軸向廣播對齊（支援 dim = c(person = N, item = J) 即使 N == J，並攔截軸名不符）
dsl_broadcast_arg <- function(e, target_name, target_dims, target_dnames, idx_vars, ctx, tmp_env) {
  bc <- function(x) {
    if (is.name(x) && !is.null(ctx$dims[[as.character(x)]])) {
      v <- as.character(x)
      d <- as.integer(ctx$dims[[v]])
      dn <- ctx$dim_names[[v]]
      if (length(d) == 1L && d == 1L) return(x)

      matched_axes <- NULL
      # 具名軸向優先：雙邊都有具名軸時嚴格按軸名比對（即使維度長度相同也能消除歧義，軸名不符立即報錯）
      if (!is.null(target_dnames) && !is.null(dn)) {
        if (anyDuplicated(dn) || anyDuplicated(target_dnames)) {
          stop(sprintf("jaba_model: duplicate axis names are not allowed in named broadcasting (`%s` -> `%s`)",
            v, target_name), call. = FALSE)
        }
        pos <- match(dn, target_dnames)
        if (anyNA(pos)) {
          bad_ax <- dn[which(is.na(pos))[1L]]
          stop(sprintf(
            "jaba_model: axis `%s` of `%s` does not match axes (%s) of `%s`",
            bad_ax, v, paste(target_dnames, collapse = ", "), target_name
          ), call. = FALSE)
        }
        if (any(target_dims[pos] != d)) {
          stop(sprintf(
            "jaba_model: axis lengths of `%s` (%s) do not match `%s` (%s)",
            v, paste(d, collapse = " x "), target_name, paste(target_dims[pos], collapse = " x ")
          ), call. = FALSE)
        }
        matched_axes <- pos
      } else if (identical(d, as.integer(target_dims))) {
        matched_axes <- seq_along(target_dims)
      } else if (length(d) == 1L) {
        hits <- which(target_dims == d)
        if (length(hits) > 1L) {
          stop(sprintf(
            "jaba_model: `%s` has length %d, matching multiple axes of `%s` (%s); index it or use named dimensions (`coords`)",
            v, d, target_name, paste(target_dims, collapse = " x ")
          ), call. = FALSE)
        }
        if (length(hits) == 1L) matched_axes <- hits
      } else if (length(d) < length(target_dims)) {
        stop(sprintf(
          "jaba_model: cannot implicitly broadcast %dD `%s` (%s) into %dD `%s` (%s) without named dimensions (`coords`)",
          length(d), v, paste(d, collapse = " x "), length(target_dims), target_name, paste(target_dims, collapse = " x ")
        ), call. = FALSE)
      }

      if (is.null(matched_axes)) return(x)
      to <- as.call(c(list(as.name("["), x), idx_vars[matched_axes]))
      nm <- paste0(".bc", length(tmp_env$map) + 1L)
      tmp_env$map[[nm]] <- to
      ctx$dims[[nm]] <- 1L
      return(as.name(nm))
    }
    # 彙總函數裡的名稱是整個向量，不對到某一軸
    if (!is.call(x) || identical(x[[1]], as.name("[")) || dsl_is_reducer(x)) return(x)
    for (m in seq_along(x)[-1]) {
      if (!dsl_is_empty(x[[m]])) x[[m]] <- bc(x[[m]])
    }
    x
  }
  bc(e)
}

# 一階離散馬可夫鏈（LTA / HMM）：markov(init = pi0, trans = P, dim = T 或 c(N, T))
dsl_markov <- function(s, ctx, dim, iv) {
  if (s$kind == "obs") {
    stop(sprintf("jaba_model: markov() is for latent discrete state chains; `%s` is in `data`", s$name), call. = FALSE)
  }
  if (!is.null(s$method) && !s$method$name %in% c("enumerate", "latent")) {
    stop(sprintf("jaba_model: markov() for `%s` only supports `|> enumerate()` or `|> latent()`, not `|> %s()`",
      s$name, s$method$name), call. = FALSE)
  }
  if (is.null(dim) || !(length(dim) %in% c(1L, 2L))) {
    stop(sprintf("jaba_model: markov() for `%s` needs dim = T (1D chain) or dim = c(N, T) (panel chain)", s$name),
      call. = FALSE)
  }
  n_units <- if (length(dim) == 2L) as.integer(dim[1L]) else 1L
  n_time <- as.integer(dim[length(dim)])
  if (n_time < 2L) {
    stop(sprintf("jaba_model: markov() for `%s` needs at least 2 time points (got %d)", s$name, n_time), call. = FALSE)
  }
  if (is.null(s$args$init) || is.null(s$args$trans)) {
    stop(sprintf("jaba_model: markov() for `%s` requires both `init` and `trans`", s$name), call. = FALSE)
  }

  # init：長度 K 向量（共用）或 N × K 矩陣（每單位初始分配）
  init_e <- s$args$init
  if (is.call(init_e) && !identical(init_e[[1]], as.name("["))) {
    cn <- dsl_constant(init_e, ctx, paste0(s$name, "_init"))
    if (!is.null(cn)) init_e <- cn
  }
  if (!is.name(init_e)) {
    stop(sprintf("jaba_model: markov() `init` for `%s` must be a vector/matrix name or data expression", s$name), call. = FALSE)
  }
  init_d <- dsl_dims_of(as.character(init_e), ctx$dims)
  if (length(init_d) == 1L) {
    K <- as.integer(init_d[1L])
    init_ref <- call("[", init_e, call(":", 1L, K))
  } else if (length(init_d) == 2L && length(dim) == 2L && init_d[1L] == n_units) {
    K <- as.integer(init_d[2L])
    init_ref <- call("[", init_e, iv$i, call(":", 1L, K))
  } else {
    stop(sprintf("jaba_model: markov() `init` for `%s` has incompatible dimensions (%s)", s$name,
      paste(init_d, collapse = " x ")), call. = FALSE)
  }
  if (K < 2L) stop(sprintf("jaba_model: markov() for `%s` needs at least 2 states (got %d)", s$name, K), call. = FALSE)

  # trans：K × K（時間齊次）、(T - 1) × K × K（如 dirichlet(alpha, dim = c(T - 1, K))）或 K × K × (T - 1)
  trans_e <- s$args$trans
  if (is.call(trans_e) && !identical(trans_e[[1]], as.name("["))) {
    cn <- dsl_constant(trans_e, ctx, paste0(s$name, "_trans"))
    if (!is.null(cn)) trans_e <- cn
  }
  if (!is.name(trans_e)) {
    stop(sprintf("jaba_model: markov() `trans` for `%s` must be a matrix/array name or data expression", s$name), call. = FALSE)
  }
  trans_nm <- as.character(trans_e)
  trans_d <- dsl_dims_of(trans_nm, ctx$dims)
  trans_mode <- "static"
  if (length(trans_d) == 2L && trans_d[1L] == K && trans_d[2L] == K) {
    trans_mode <- "static"
  } else if (length(trans_d) == 3L && trans_d[1L] == n_time - 1L && trans_d[2L] == K && trans_d[3L] == K &&
      (n_time - 1L != K)) {
    trans_mode <- "time_first"
  } else if (length(trans_d) == 3L && trans_d[1L] == K && trans_d[2L] == K && trans_d[3L] == n_time - 1L &&
      (n_time - 1L != K)) {
    trans_mode <- "time_last"
  } else if (length(trans_d) == 3L && all(trans_d == K) && (n_time - 1L == K)) {
    # 立方體 [K, K, K] 消歧：依 ctx$simplex_vars、軸名（dim_names / dimnames）、或靜態列和為 1 的軸判定
    dn_tr <- ctx$dim_names[[trans_nm]]
    if (is.null(dn_tr) && exists(trans_nm, envir = ctx$env, inherits = FALSE)) {
      dn_tr <- names(dimnames(get(trans_nm, envir = ctx$env, inherits = FALSE)))
    }
    time_kw <- c("time", "step", "t", "wave", "occ", "period")
    z_time_nm <- if (!is.null(ctx$dim_names[[s$name]]) && length(ctx$dim_names[[s$name]]) == 2L) ctx$dim_names[[s$name]][2L] else NULL
    if (trans_nm %in% ctx$simplex_vars) {
      trans_mode <- "time_first"
    } else if (!is.null(dn_tr) && length(dn_tr) == 3L &&
               (tolower(dn_tr[1L]) %in% time_kw || (!is.null(z_time_nm) && identical(dn_tr[1L], z_time_nm))) &&
               !(tolower(dn_tr[3L]) %in% time_kw)) {
      trans_mode <- "time_first"
    } else if (!is.null(dn_tr) && length(dn_tr) == 3L &&
               (tolower(dn_tr[3L]) %in% time_kw || (!is.null(z_time_nm) && identical(dn_tr[3L], z_time_nm))) &&
               !(tolower(dn_tr[1L]) %in% time_kw)) {
      trans_mode <- "time_last"
    } else if (exists(trans_nm, envir = ctx$env, inherits = FALSE) &&
               is.numeric(val_tr <- get(trans_nm, envir = ctx$env, inherits = FALSE)) &&
               length(dim(val_tr)) == 3L) {
      ok_tf <- max(abs(apply(val_tr, c(1L, 2L), sum) - 1)) < 1e-6
      ok_tl <- max(abs(apply(val_tr, c(1L, 3L), sum) - 1)) < 1e-6
      if (ok_tf && !ok_tl) {
        trans_mode <- "time_first"
      } else if (ok_tl && !ok_tf) {
        trans_mode <- "time_last"
      } else {
        stop(sprintf("jaba_model: 3D markov() `trans` `%s` has ambiguous cube shape %d x %d x %d (T - 1 == K); name its axes via dimnames/coords (e.g. step, from, to) or declare via dirichlet(..., dim = c(T - 1, K))",
          trans_nm, K, K, K), call. = FALSE)
      }
    } else {
      trans_mode <- "time_first"
    }
  } else {
    stop(sprintf("jaba_model: markov() `trans` for `%s` must be %d x %d, %d x %d x %d, or %d x %d x %d, got %s",
      s$name, K, K, n_time - 1L, K, K, K, K, n_time - 1L, paste(trans_d, collapse = " x ")), call. = FALSE)
  }

  x <- as.name(s$name)
  i <- iv$i
  t <- iv$t
  rng <- call(":", 1L, K)
  mk_tr_prob <- function(prev) {
    if (trans_mode == "static") return(call("[", trans_e, prev, rng))
    if (trans_mode == "time_first") return(call("[", trans_e, call("-", t, 1L), prev, rng))
    call("[", trans_e, prev, rng, call("-", t, 1L))
  }
  if (length(dim) == 1L) {
    first <- call("~", call("[", x, 1L), call("dcat", prob = init_ref))
    prev <- call("[", x, call("-", t, 1L))
    step <- call("~", call("[", x, t), call("dcat", prob = mk_tr_prob(prev)))
    ctx$dims[[s$name]] <- n_time
    return(list(first, dsl_loop(step, t, n_time, from = 2L)))
  }
  # 2D 面板馬可夫鏈：z[i, 1] 與 z[i, t]
  first <- dsl_loop(call("~", call("[", x, i, 1L), call("dcat", prob = init_ref)), i, n_units)
  prev <- call("[", x, i, call("-", t, 1L))
  step <- dsl_loop(dsl_loop(call("~", call("[", x, i, t), call("dcat", prob = mk_tr_prob(prev))), t, n_time, from = 2L), i, n_units)
  ctx$dims[[s$name]] <- c(n_units, n_time)
  list(first, step)
}

# 一個分配敘述（未知數或觀測）→ IR 敘述的清單，並記下左邊的形狀
dsl_dist_stmt <- function(s, ctx, iv) {
  spec <- dsl_dist_table()[[s$dist]]
  out_type <- spec$out %||% "scalar"
  i <- iv$i
  j <- iv$j
  k <- iv$k
  x <- as.name(s$name)

  if (s$kind == "obs") {
    dim <- ctx$dims[[s$name]]
    dnames <- ctx$dim_names[[s$name]]
    if (out_type == "scalar" && !is.null(s$dim) && length(dim) == 1L) {
      dm <- dsl_eval_dim(s$dim, ctx, s$name)
      if (!identical(as.integer(dm$dims), as.integer(dim))) {
        stop(sprintf("jaba_model: `%s` has length %d in `data`, but `dim` says %s", s$name, dim, paste(dm$dims, collapse = " x ")),
          call. = FALSE)
      }
      if (!is.null(dnames) && !is.null(dm$dim_names) && !identical(dnames, dm$dim_names)) {
        stop(sprintf("jaba_model: the axis of `%s` is `%s` in `data`, but `dim` says `%s`", s$name, dnames, dm$dim_names), call. = FALSE)
      }
      dnames <- dm$dim_names %||% dnames
    }
  } else {
    dm <- dsl_eval_dim(s$dim, ctx, s$name)
    dim <- dm$dims
    dnames <- dm$dim_names
  }
  if (!is.null(dim) && (anyNA(dim) || any(dim < 1L) || length(dim) > 3L)) {
    stop(sprintf("jaba_model: dim of `%s` must be 1, 2, or 3 positive integers", s$name), call. = FALSE)
  }
  if (out_type == "corr") {
    res <- dsl_lkj(s, ctx, dim)
    if (!is.null(dnames) && length(dnames) == 1L) ctx$dim_names[[s$name]] <- paste0(dnames, c("_row", "_col"))
    return(res)
  }
  if (out_type == "markov") {
    res <- dsl_markov(s, ctx, dim, iv)
    if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
    return(res)
  }
  if (out_type == "scalar") {
    if (length(dim) %in% c(2L, 3L)) {
      if (s$kind == "obs") stop(sprintf("jaba_model: observed `%s` must be a vector for %s()", s$name, s$dist), call. = FALSE)
      idx_vars <- list(i, j, k)[seq_along(dim)]
      tmp_env <- new.env(parent = emptyenv())
      tmp_env$map <- list()
      by_axis <- function(e) dsl_broadcast_arg(e, target_name = s$name, target_dims = dim, target_dnames = dnames,
        idx_vars = idx_vars, ctx = ctx, tmp_env = tmp_env)
      s$args <- lapply(s$args, by_axis)
      for (b in c("lower", "upper")) if (!is.null(s[[b]])) {
        s[[b]] <- by_axis(s[[b]])
        dsl_check_bound(s, b, dim, ctx)
      }
      da <- dsl_dist_args(s, ctx, 1L, i)
      rhs <- do.call(substitute, list(dsl_truncate(spec$ir(da$args), s, ctx, 1L, i), tmp_env$map))
      for (nm in names(tmp_env$map)) ctx$dims[[nm]] <- NULL
      stmt <- call("~", as.call(c(list(as.name("["), x), idx_vars)), rhs)
      ctx$dims[[s$name]] <- dim
      if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
      out_stmt <- stmt
      for (ax in rev(seq_along(dim))) out_stmt <- dsl_loop(out_stmt, idx_vars[[ax]], dim[ax])
      return(list(out_stmt))
    }
    n <- dim %||% 1L
    da <- dsl_dist_args(s, ctx, n, i, target_axis = dnames[1L])
    ax <- dnames[1L]
    for (a in c(s$args[setdiff(names(s$args), c(spec$vec, spec$mat))], list(s$lower, s$upper))) {
      if (!is.null(a)) ax <- dsl_row_axis(a, ctx, n, s$name, ax)
    }
    lhs <- if (n == 1L && s$kind == "unknown") x else call("[", x, i)
    stmt <- call("~", lhs, dsl_truncate(spec$ir(da$args), s, ctx, n, i))
    ctx$dims[[s$name]] <- n
    if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
    return(list(if (n == 1L && s$kind == "unknown") stmt else dsl_loop(stmt, i, n)))
  }
  if (out_type == "vector") {
    # multi_normal(mu, sd = s, corr = R) 驗證與自動共變異矩陣組裝
    extra_stmts <- list()
    if (identical(s$dist, "multi_normal")) {
      has_cov <- !is.null(s$args$cov)
      has_prec <- !is.null(s$args$prec)
      has_sd <- !is.null(s$args$sd)
      has_corr <- !is.null(s$args$corr)
      if (xor(has_sd, has_corr)) {
        stop(sprintf("jaba_model: multi_normal() for `%s` requires both `sd =` and `corr =` together", s$name), call. = FALSE)
      }
      if ((has_cov + has_prec + (has_sd && has_corr)) != 1L) {
        stop(sprintf("jaba_model: multi_normal() for `%s` needs exactly one of cov =, prec =, or (sd = and corr =)", s$name),
          call. = FALSE)
      }
    }
    # 支援 2D 批次向量先驗（如 P ~ dirichlet(alpha, dim = c(T - 1, K)) -> 3D (T-1, K, K)）
    if (s$kind == "unknown" && length(dim) == 2L) {
      if (identical(s$dist, "dirichlet")) ctx$simplex_vars <- c(ctx$simplex_vars, s$name)
      da <- dsl_dist_args(s, ctx, 1L, i)
      K <- da$K
      if (identical(s$dist, "multi_normal") && !is.null(da$args$sd)) {
        sig_name <- dsl_new_name(ctx, paste0(s$name, "_cov"))
        sig_sym <- as.name(sig_name)
        sd_expr <- da$args$sd
        corr_expr <- da$args$corr
        cov_stmts <- list()
        for (r in seq_len(K)) {
          for (cc in seq_len(K)) {
            sd_r <- dsl_replace_range_slots(sd_expr, list(r))
            sd_c <- dsl_replace_range_slots(sd_expr, list(cc))
            cr_rc <- dsl_replace_range_slots(corr_expr, list(r, cc))
            cov_stmts <- c(cov_stmts, list(call("<-", call("[", sig_sym, r, cc), call("*", call("*", sd_r, sd_c), cr_rc))))
          }
        }
        extra_stmts <- cov_stmts
        ctx$dims[[sig_name]] <- c(K, K)
        da$args$cov <- call("[", sig_sym, call(":", 1L, K), call(":", 1L, K))
        da$args$sd <- NULL
        da$args$corr <- NULL
      }
      rng <- call(":", 1L, K)
      stmt <- call("~", call("[", x, i, j, rng), spec$ir(da$args))
      ctx$dims[[s$name]] <- c(dim[1L], dim[2L], K)
      if (!is.null(dnames)) ctx$dim_names[[s$name]] <- c(dnames, paste0(s$name, "_dim"))
      return(c(extra_stmts, list(dsl_loop(dsl_loop(stmt, j, dim[2L]), i, dim[1L]))))
    }
    n <- if (s$kind == "obs") (if (length(dim) == 2L) dim[1L] else 1L) else (dim %||% 1L)
    if (length(n) != 1L) stop(sprintf("jaba_model: dim of `%s` must be 1 or 2 positive integers", s$name), call. = FALSE)
    if (identical(s$dist, "dirichlet")) ctx$simplex_vars <- c(ctx$simplex_vars, s$name)
    da <- dsl_dist_args(s, ctx, n, i)
    K <- da$K
    if (s$kind == "obs" && utils::tail(dim, 1L) != K) {
      stop(sprintf("jaba_model: `%s` has %d columns but %s() has dimension %d", s$name, utils::tail(dim, 1L), s$dist, K),
        call. = FALSE)
    }
    if (identical(s$dist, "multi_normal") && !is.null(da$args$sd)) {
      sig_name <- dsl_new_name(ctx, paste0(s$name, "_cov"))
      sig_sym <- as.name(sig_name)
      sd_expr <- da$args$sd
      corr_expr <- da$args$corr
      i_chr <- as.character(i)
      row_varies <- (n > 1L) && (i_chr %in% c(all.vars(sd_expr), all.vars(corr_expr)))
      cov_stmts <- list()
      for (r in seq_len(K)) {
        for (cc in seq_len(K)) {
          sd_r <- dsl_replace_range_slots(sd_expr, list(r))
          sd_c <- dsl_replace_range_slots(sd_expr, list(cc))
          cr_rc <- dsl_replace_range_slots(corr_expr, list(r, cc))
          rhs_rc <- call("*", call("*", sd_r, sd_c), cr_rc)
          lhs_rc <- if (row_varies) call("[", sig_sym, i, r, cc) else call("[", sig_sym, r, cc)
          cov_stmts <- c(cov_stmts, list(call("<-", lhs_rc, rhs_rc)))
        }
      }
      if (row_varies) {
        extra_stmts <- lapply(cov_stmts, \(cs) dsl_loop(cs, i, n))
        ctx$dims[[sig_name]] <- c(n, K, K)
        da$args$cov <- call("[", sig_sym, i, call(":", 1L, K), call(":", 1L, K))
      } else {
        extra_stmts <- cov_stmts
        ctx$dims[[sig_name]] <- c(K, K)
        da$args$cov <- call("[", sig_sym, call(":", 1L, K), call(":", 1L, K))
      }
      da$args$sd <- NULL
      da$args$corr <- NULL
    }
    rng <- call(":", 1L, K)
    lhs <- if (n == 1L) call("[", x, rng) else call("[", x, i, rng)
    stmt <- call("~", lhs, spec$ir(da$args))
    ctx$dims[[s$name]] <- if (n == 1L) K else c(n, K)
    if (!is.null(dnames) && n > 1L) ctx$dim_names[[s$name]] <- c(dnames[1L], paste0(s$name, "_dim"))
    return(c(extra_stmts, list(if (n == 1L) stmt else dsl_loop(stmt, i, n))))
  }
  if (out_type == "matrix") {
    if (!is.null(s$dim) || s$kind == "obs") stop(sprintf("jaba_model: %s() gives one matrix; it takes no dim", s$dist), call. = FALSE)
    da <- dsl_dist_args(s, ctx, 1L, i)
    rng <- call(":", 1L, da$K)
    ctx$dims[[s$name]] <- c(da$K, da$K)
    return(list(call("~", call("[", x, rng, rng), spec$ir(da$args))))
  }
  # series：第一期，接著 for (t in 2:T) 依前一期
  if (s$kind == "obs" || length(dim) != 1L) {
    stop(sprintf("jaba_model: %s() needs dim = the length of the series", s$dist), call. = FALSE)
  }
  da <- dsl_dist_args(s, ctx, 1L, i)
  t <- iv$t
  first <- call("~", call("[", x, 1L), spec$ir$first(da$args))
  step <- call("~", call("[", x, t), spec$ir$step(da$args, call("[", x, call("-", t, 1L))))
  ctx$dims[[s$name]] <- dim
  if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
  Filter(Negate(is.null), list(first, dsl_loop(step, t, dim, from = 2L)))
}

# ---- 序位反應的切點是不是遞增 ----------------------------------------------------------------
# info：n（列數）、sliced（式子裡有沒有切片）、ctx、data、axis（ordered() 變數的軸）、unknown（未知變數的敘述）、determ（確定性變數的式子）

# 寫在 cutpoints 裡的式子有沒有一整個向量（切片、範圍、沒有索引的向量）
dsl_cut_is_vec <- function(e, info) {
  # 有切片時，長度等於列數的名字是每列一個數
  if (is.name(e)) {
    n <- prod(info$ctx$dims[[as.character(e)]] %||% 1L)
    return(n > 1L && !(info$sliced && n == info$n))
  }
  if (!is.call(e) || dsl_is_reducer(e)) return(FALSE)
  if (identical(e[[1]], as.name("["))) return(dsl_has_slice(e))
  if (identical(e[[1]], as.name(":")) || identical(e[[1]], as.name("c"))) return(TRUE)
  any(vapply(as.list(e)[-1], \(x) !dsl_is_empty(x) && dsl_cut_is_vec(x, info), logical(1)))
}

# 式子的正負號：1 一定是正的、-1 一定是負的、0 看不出來
dsl_cut_sign <- function(e, info) {
  if (is.numeric(e)) return(if (length(e) == 1L && !is.na(e)) sign(e) else 0)
  v <- if (is.name(e)) as.character(e) else if (is.call(e) && identical(e[[1]], as.name("["))) as.character(e[[2]])
  if (!is.null(v)) {
    if (!is.null(info$data[[v]])) {
      x <- info$data[[v]]
      if (!is.numeric(x) || length(x) == 0L) return(0)
      return(if (all(x > 0, na.rm = TRUE)) 1 else if (all(x < 0, na.rm = TRUE)) -1 else 0)
    }
    if (!is.null(info$determ[[v]])) return(dsl_cut_sign(info$determ[[v]], info))
    s <- info$unknown[[v]]
    if (is.null(s)) return(0)
    num <- \(x) if (is.null(x)) NA else tryCatch(range(as.numeric(eval(x, info$ctx$env))), error = \(err) NA)
    if (s$dist %in% c("half_normal", "half_flat", "lognormal", "exponential", "gamma", "inv_gamma", "beta", "beta_proportion",
      "weibull", "pc_sd", "pc_prec")) return(1)
    lo <- c(num(s$lower), if (identical(s$dist, "uniform")) num(s$args$lower))
    hi <- c(num(s$upper), if (identical(s$dist, "uniform")) num(s$args$upper))
    return(if (isTRUE(any(lo >= 0, na.rm = TRUE))) 1 else if (isTRUE(any(hi <= 0, na.rm = TRUE))) -1 else 0)
  }
  if (!is.call(e) || !is.name(e[[1]])) return(0)
  f <- as.character(e[[1]])
  a <- as.list(e)[-1]
  sgn <- \(x) dsl_cut_sign(x, info)
  same <- \(xs) {
    k <- unique(vapply(xs, sgn, numeric(1)))
    if (length(k) == 1L) k else 0
  }
  if (f == "(") return(sgn(a[[1]]))
  if (f %in% c("exp", "ilogit", "plogis", "phi", "pnorm", "cosh", "sqrt", "abs")) return(1)
  if (f == "-" && length(a) == 1L) return(-sgn(a[[1]]))
  if (f == "-") return(if (sgn(a[[1]]) * sgn(a[[2]]) == -1) sgn(a[[1]]) else 0)
  if (f %in% c("*", "/")) return(sgn(a[[1]]) * sgn(a[[2]]))
  if (f == "^") return(if (sgn(a[[1]]) == 1 || is.numeric(a[[2]]) && a[[2]] %% 2 == 0) 1 else 0)
  if (f == "ifelse") return(same(a[2:3]))
  if (f %in% c("+", "min", "max", "pmin", "pmax", "sum", "prod", "mean") && !any(nzchar(names(a) %||% ""))) {
    k <- same(a)
    return(if (f == "prod" && k < 0) 0 else k)
  }
  0
}

# 切點式子的方向："const"（每列一個數）、"inc"（嚴格遞增）、"dec"，或 list(why, e) 說明看不出來的原因
dsl_cut_dir <- function(e, info) {
  if (!dsl_cut_is_vec(e, info)) return("const")
  bad <- \(why, e, ...) list(why = why, e = e, ...)
  go <- \(x) dsl_cut_dir(x, info)
  turn <- c(const = "const", inc = "dec", dec = "inc")
  if (is.name(e) || identical(e[[1]], as.name("["))) {
    v <- as.character(if (is.name(e)) e else e[[2]])
    idx <- if (is.name(e)) list(quote(expr = )) else as.list(e)[-(1:2)]
    along <- which(vapply(idx, \(x) dsl_is_empty(x) || dsl_is_range(x), logical(1)))
    if (length(along) != 1L) return(bad("shape", e))
    # 範圍 1:3 遞增、3:1 遞減
    way <- 1
    if (!dsl_is_empty(idx[[along]])) {
      r <- tryCatch(eval(idx[[along]], info$ctx$env), error = \(err) NULL)
      if (length(r) > 1L) way <- sign(r[2] - r[1])
    }
    if (!is.null(info$data[[v]])) {
      x <- info$data[[v]]
      M <- if (is.null(dim(x))) matrix(x, 1) else {
        o <- c(setdiff(seq_along(dim(x)), along), along)
        matrix(aperm(x, o), ncol = dim(x)[along])
      }
      d <- if (ncol(M) > 1L) M[, -1, drop = FALSE] - M[, -ncol(M), drop = FALSE] else matrix(1)
      return(if (all(way * d > 0, na.rm = TRUE)) "inc" else if (all(way * d < 0, na.rm = TRUE)) "dec" else bad("data", e, var = v))
    }
    ax <- info$axis[[v]]
    if (is.null(ax)) return(bad("free", e, var = v))
    if (along != ax) return(bad("axis", e, var = v, along = along, axis = ax))
    return(if (way > 0) "inc" else "dec")
  }
  f <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
  a <- as.list(e)[-1]
  if (f == "(") return(go(a[[1]]))
  if (f == "-" && length(a) == 1L) {
    d <- go(a[[1]])
    return(if (is.list(d)) d else turn[[d]])
  }
  if (f %in% c("exp", "log1p", "expm1", "ilogit", "plogis", "phi", "pnorm", "atan", "tanh", "sinh", "asinh") && length(a) == 1L ||
    f %in% c("log", "sqrt", "logit", "qlogis", "probit", "qnorm") && length(a) == 1L && dsl_cut_sign(a[[1]], info) == 1) {
    return(go(a[[1]]))
  }
  if (f %in% c("+", "-")) {
    d <- lapply(a, go)
    miss <- Filter(is.list, d)
    if (length(miss) > 0L) return(miss[[1]])
    if (f == "-") d[[2]] <- turn[[d[[2]]]]
    d <- setdiff(unlist(d), "const")
    return(if (length(d) == 1L) d else bad("other", e))
  }
  if (f == "*" || f == "/") {
    vec <- vapply(a, dsl_cut_is_vec, logical(1), info = info)
    if (all(vec) || f == "/" && vec[2]) return(bad("other", e))
    d <- go(a[[which(vec)]])
    if (is.list(d)) return(d)
    k <- dsl_cut_sign(a[[which(!vec)]], info)
    if (k == 0) return(bad("sign", a[[which(!vec)]]))
    return(if (k > 0) d else turn[[d]])
  }
  if (f == "ifelse" && length(a) == 3L && !dsl_cut_is_vec(a[[1]], info)) {
    d <- lapply(a[2:3], go)
    miss <- Filter(is.list, d)
    if (length(miss) > 0L) return(miss[[1]])
    if (identical(d[[1]], d[[2]])) return(d[[1]])
  }
  bad("other", e)
}

# 切點看不出來是遞增的就停，說明是哪一部分、要改成什麼
dsl_check_cuts <- function(cp, dist, info) {
  d <- dsl_cut_dir(cp, info)
  # 一個切點（兩個類別）不必遞增；長度不對的在翻譯時檢查
  if (identical(d, "inc") || identical(d, "const")) return(invisible())
  txt <- deparse1(cp)
  hint <- ". To skip this check, use strict = FALSE in dsl_translate() or cond_model(), or options(jaba.ir.strict = FALSE)"
  why <- if (is.list(d)) d$why else "dec"
  unknown <- if (is.list(d) && !is.null(d$var)) !is.null(info$unknown[[d$var]]) else FALSE
  msg <- if (why == "free" && unknown) {
    sprintf("cutpoints `%s` in %s() must be constrained with `|> ordered()`: write `%s ~ %s(...) |> ordered()`",
      txt, dist, d$var, info$unknown[[d$var]]$dist)
  } else if (why == "axis") {
    sprintf("cutpoints `%s` in %s() slices axis %d, but `%s` is ordered along axis %d", txt, dist, d$along, d$var, d$axis)
  } else if (why == "sign") {
    v <- intersect(all.vars(d$e), c(names(info$unknown), names(info$data)))
    v <- if (length(v) > 0L) v[1] else deparse1(d$e)
    sprintf(paste0("cutpoints `%s` in %s() increase only if `%s` is positive, and it can be negative. ",
      if (is.null(info$unknown[[v]])) "Give `%s` positive values" else
        "Give `%s` a prior on positive values, like lognormal() or half_normal(), or lower = 0"), txt, dist, deparse1(d$e), v)
  } else if (why == "data") {
    sprintf("cutpoints `%s` in %s() must increase, but the values of `%s` in `data` do not increase", txt, dist, d$var)
  } else if (why == "dec") {
    sprintf("cutpoints `%s` in %s() decrease from the first to the last; they must increase. Change the sign", txt, dist)
  } else {
    sprintf(paste0("cannot see that cutpoints `%s` in %s() increase%s. Write them as one ordered() variable, plus or minus ",
      "one value per row, or times one positive value per row"), txt, dist,
      if (is.list(d) && !identical(d$e, cp)) sprintf(" (because of `%s`)", deparse1(d$e)) else "")
  }
  stop("jaba_model (strict): ", msg, hint, call. = FALSE)
}

# 解析有序軸（數字或具名維度字串；3D 必顯式指定 axis =）
dsl_resolve_ordered_axis <- function(ord_spec, dims, dnames, name, ctx) {
  nd <- length(dims)
  raw <- ord_spec$axis
  if (is.null(raw)) {
    if (nd == 1L) {
      ax <- 1L
    } else if (nd == 2L) {
      ax <- 2L
    } else {
      stop(sprintf("jaba_model: ordered() on %dD `%s` requires explicit `axis =` (e.g. `|> ordered(axis = 2)`)",
        nd, name), call. = FALSE)
    }
  } else {
    val <- dsl_eval(raw, ctx, paste0("ordered(axis =) of `", name, "`"))
    if (is.character(val) && length(val) == 1L) {
      if (is.null(dnames) || !val %in% dnames) {
        stop(sprintf("jaba_model: ordered(axis = \"%s\") for `%s` does not match its named axes (%s)",
          val, name, if (is.null(dnames)) "none" else paste(dnames, collapse = ", ")), call. = FALSE)
      }
      ax <- match(val, dnames)
    } else if (is.numeric(val) && length(val) == 1L && !is.na(val) && val == floor(val)) {
      ax <- as.integer(val)
    } else {
      stop(sprintf("jaba_model: ordered(axis =) for `%s` must be an integer axis or axis name", name), call. = FALSE)
    }
  }
  if (ax < 1L || ax > nd) {
    stop(sprintf("jaba_model: ordered(axis = %d) is out of range for %dD `%s`", ax, nd, name), call. = FALSE)
  }
  if (dims[ax] < 2L) {
    stop(sprintf("jaba_model: ordered(axis = %d) for `%s` needs length >= 2 (got %d)", ax, name, dims[ax]), call. = FALSE)
  }
  ax
}

# tie() 降階：產生單一自由參數 <name>_free[1:M]（每個拘束群只計一次先驗）+ 決定性映射 <name>[...] <- ...
# 可與 fix() 與 ordered() 任意組合，支援 1D / 2D / 3D 純量分配參數
dsl_tie_stmt <- function(s, ctx, iv) {
  spec <- dsl_dist_table()[[s$dist]]
  if (!is.null(spec$out)) {
    stop(sprintf("jaba_model: tie() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
  }
  if (s$kind != "unknown") {
    stop(sprintf("jaba_model: `%s` is in `data`, so tie() does not apply", s$name), call. = FALSE)
  }
  dm <- dsl_eval_dim(s$dim, ctx, s$name)
  dims <- dm$dims %||% 1L
  dnames <- dm$dim_names
  if (anyNA(dims) || any(dims < 1L) || length(dims) > 3L) {
    stop(sprintf("jaba_model: dim of `%s` must be 1, 2, or 3 positive integers", s$name), call. = FALSE)
  }
  n_el <- prod(dims)

  tie_raw <- dsl_eval(s$tie, ctx, paste0("tie() of `", s$name, "`"))
  if (!is.null(dim(tie_raw)) && !identical(as.integer(dim(tie_raw)), as.integer(dims))) {
    stop(sprintf("jaba_model: tie() for `%s` has dimensions %s, expected %s",
      s$name, paste(dim(tie_raw), collapse = " x "), paste(dims, collapse = " x ")), call. = FALSE)
  }
  if (length(tie_raw) == 1L) tie_raw <- rep(tie_raw, n_el)
  if (length(tie_raw) != n_el) {
    stop(sprintf("jaba_model: tie() for `%s` needs %d labels (got %d)", s$name, n_el, length(tie_raw)), call. = FALSE)
  }
  tie_vec <- as.vector(tie_raw)

  fix_vec <- rep(NA_real_, n_el)
  has_fix <- !is.null(s$fix)
  if (has_fix) {
    fvals <- dsl_eval(s$fix, ctx, paste0("fix() of `", s$name, "`"))
    if (!is.null(dim(fvals)) && !identical(as.integer(dim(fvals)), as.integer(dims))) {
      stop(sprintf("jaba_model: fix() for `%s` has dimensions %s, expected %s",
        s$name, paste(dim(fvals), collapse = " x "), paste(dims, collapse = " x ")), call. = FALSE)
    }
    if (length(fvals) == 1L) fvals <- rep(fvals, n_el)
    if (length(fvals) != n_el) {
      stop(sprintf("jaba_model: fix() for `%s` needs %d values (NA for the ones to estimate)", s$name, n_el), call. = FALSE)
    }
    fix_vec <- as.numeric(as.vector(fvals))
  }
  is_fixed <- !is.na(fix_vec)

  # 檢查：同一非 NA 標籤不可同時套在固定槽位與自由槽位
  if (has_fix && any(is_fixed) && any(!is_fixed)) {
    fix_lbls <- unique(as.character(tie_vec[is_fixed & !is.na(tie_vec)]))
    free_lbls <- unique(as.character(tie_vec[!is_fixed & !is.na(tie_vec)]))
    clash <- intersect(fix_lbls, free_lbls)
    if (length(clash) > 0L) {
      stop(sprintf("jaba_model: tie() label `%s` on `%s` mixes fixed and free elements; keep fixed slots separate",
        clash[1L], s$name), call. = FALSE)
    }
  }

  # 依首次出現順序配置唯一自由參數索引 1..M
  free_idx <- rep(NA_integer_, n_el)
  keys <- character(0)
  for (pos in seq_len(n_el)) {
    if (is_fixed[pos]) next
    lbl <- tie_vec[pos]
    key <- if (is.na(lbl)) paste0("F:", pos) else paste0("T:", as.character(lbl))
    m <- match(key, keys)
    if (is.na(m)) {
      keys <- c(keys, key)
      m <- length(keys)
    }
    free_idx[pos] <- m
  }
  M <- length(keys)
  if (M == 0L) {
    stop(sprintf("jaba_model: tie() + fix() on `%s` leaves zero free parameters", s$name), call. = FALSE)
  }

  # 先驗參數與截斷界須為純量（同一自由參數共用單一先驗）
  for (anm in names(s$args)) {
    r <- dsl_rows(s$args[[anm]], ctx$dims)
    if (r != 1L) {
      stop(sprintf("jaba_model: prior argument `%s` of tied parameter `%s` must be scalar (length 1)", anm, s$name),
        call. = FALSE)
    }
  }
  for (bnm in c("lower", "upper")) {
    if (!is.null(s[[bnm]]) && dsl_rows(s[[bnm]], ctx$dims) != 1L) {
      stop(sprintf("jaba_model: `%s` bound of tied parameter `%s` must be scalar (length 1)", bnm, s$name),
        call. = FALSE)
    }
  }

  free_name <- dsl_new_name(ctx, paste0(s$name, "_free"))
  s_free <- s
  s_free$name <- free_name
  da <- dsl_dist_args(s_free, ctx, M, iv$i)
  free_sym <- as.name(free_name)
  prior_lhs <- if (M == 1L) free_sym else call("[", free_sym, iv$i)
  prior_stmt <- call("~", prior_lhs, dsl_truncate(spec$ir(da$args), s_free, ctx, M, iv$i))
  prior_code <- if (M == 1L) prior_stmt else dsl_loop(prior_stmt, iv$i, M)
  dsl_check_fix(s$name, fix_vec, dims, prior_stmt, s$dist, ctx)
  ctx$dims[[free_name]] <- M

  # 驗證 ordered() + tie() 的嚴格遞增區塊對應到 free_name
  ord_entry <- NULL
  if (!is.null(s$ordered)) {
    ax <- dsl_resolve_ordered_axis(s$ordered, dims, dnames, s$name, ctx)
    raw_blks <- ordered_blocks(dims, axis = ax)
    mapped_blks <- list()
    seen_keys <- character()
    used_elems <- integer()
    for (blk in raw_blks) {
      if (all(is_fixed[blk])) {
        if (any(diff(fix_vec[blk]) <= 0)) {
          stop(sprintf("jaba_model: fixed ordered() anchor slice on `%s` must be strictly ascending", s$name),
            call. = FALSE)
        }
        next
      }
      if (any(is_fixed[blk])) {
        stop(sprintf("jaba_model: `%s` cannot partially fix an ordered() slice; fix the whole slice or none of it", s$name),
          call. = FALSE)
      }
      fids <- free_idx[blk]
      if (anyDuplicated(fids)) {
        stop(sprintf("jaba_model: tie() on `%s` equates elements within the same ordered() slice", s$name), call. = FALSE)
      }
      bkey <- paste(fids, collapse = ",")
      if (!bkey %in% seen_keys) {
        if (any(fids %in% used_elems)) {
          stop(sprintf("jaba_model: tie() on `%s` partially overlaps two ordered() slices", s$name), call. = FALSE)
        }
        seen_keys <- c(seen_keys, bkey)
        used_elems <- c(used_elems, fids)
        mapped_blks[[length(mapped_blks) + 1L]] <- as.integer(fids)
      }
    }
    ord_entry <- list(free_var = free_name, axis = ax, blocks = mapped_blks, source = s$name)
  }

  # 決定性重建 <name>：無固定值時單一維度迴圈；有固定值時拆成固定與自由兩筆靜態索引宣告（O(1) decls）
  x <- as.name(s$name)
  det_stmts <- list()
  if (!any(is_fixed)) {
    idx_name <- dsl_new_name(ctx, paste0(s$name, "_tie_idx"))
    idx_arr <- if (length(dims) == 1L) as.integer(free_idx) else array(as.integer(free_idx), dim = dims)
    ctx$constants[[idx_name]] <- idx_arr
    ctx$dims[[idx_name]] <- dims
    idx_vars <- list(iv$i, iv$j, iv$k)[seq_along(dims)]
    lhs_el <- as.call(c(list(as.name("["), x), idx_vars))
    rhs_el <- if (M == 1L) free_sym else call("[", free_sym, as.call(c(list(as.name("["), as.name(idx_name)), idx_vars)))
    st <- call("<-", lhs_el, rhs_el)
    for (ax in rev(seq_along(dims))) st <- dsl_loop(st, idx_vars[[ax]], dims[ax])
    det_stmts <- list(st)
  } else {
    coords_mat <- if (length(dims) == 1L) matrix(seq_len(n_el), ncol = 1L) else arrayInd(seq_len(n_el), dims)
    mk_pos_lhs <- function(pos_vec, prefix, loop_v) {
      if (length(pos_vec) == 1L) {
        subs <- lapply(seq_along(dims), \(a) as.integer(coords_mat[pos_vec, a]))
        return(as.call(c(list(as.name("["), x), subs)))
      }
      subs <- lapply(seq_along(dims), \(a) {
        cn <- dsl_new_name(ctx, paste0(s$name, "_", prefix, "_a", a))
        ctx$constants[[cn]] <- as.integer(coords_mat[pos_vec, a])
        ctx$dims[[cn]] <- length(pos_vec)
        call("[", as.name(cn), loop_v)
      })
      as.call(c(list(as.name("["), x), subs))
    }
    fix_pos <- which(is_fixed)
    free_pos <- which(!is_fixed)
    # 固定槽位
    if (length(fix_pos) == 1L) {
      det_stmts <- c(det_stmts, list(call("<-", mk_pos_lhs(fix_pos, "fix", iv$i), fix_vec[fix_pos])))
    } else {
      fv_name <- dsl_new_name(ctx, paste0(s$name, "_fix_val"))
      ctx$constants[[fv_name]] <- fix_vec[fix_pos]
      ctx$dims[[fv_name]] <- length(fix_pos)
      st_f <- call("<-", mk_pos_lhs(fix_pos, "fix", iv$i), call("[", as.name(fv_name), iv$i))
      det_stmts <- c(det_stmts, list(dsl_loop(st_f, iv$i, length(fix_pos))))
    }
    # 自由槽位
    if (length(free_pos) == 1L) {
      rhs_u <- if (M == 1L) free_sym else call("[", free_sym, as.integer(free_idx[free_pos]))
      det_stmts <- c(det_stmts, list(call("<-", mk_pos_lhs(free_pos, "free", iv$i), rhs_u)))
    } else {
      fm_name <- dsl_new_name(ctx, paste0(s$name, "_free_map"))
      ctx$constants[[fm_name]] <- as.integer(free_idx[free_pos])
      ctx$dims[[fm_name]] <- length(free_pos)
      rhs_u <- if (M == 1L) free_sym else call("[", free_sym, call("[", as.name(fm_name), iv$i))
      st_u <- call("<-", mk_pos_lhs(free_pos, "free", iv$i), rhs_u)
      det_stmts <- c(det_stmts, list(dsl_loop(st_u, iv$i, length(free_pos))))
    }
  }

  ctx$dims[[s$name]] <- dims
  if (!is.null(dnames)) ctx$dim_names[[s$name]] <- dnames
  map_arr <- if (length(dims) == 1L) factor(free_idx) else array(free_idx, dim = dims)
  fix_arr <- if (!has_fix) NULL else if (length(dims) == 1L) fix_vec else array(fix_vec, dim = dims)

  list(
    code = c(list(prior_code), det_stmts),
    free_var = free_name,
    n_free = M,
    map = map_arr,
    fixed = fix_arr,
    ordered_entry = ord_entry
  )
}

dsl_new_name <- function(ctx, v) {
  while (v %in% ctx$taken) v <- paste0(v, "_")
  ctx$taken <- c(ctx$taken, v)
  v
}

# lkj_corr(eta, dim = K)：用典型偏相關（CPC）建構下三角 Cholesky L 與 R = L L'
dsl_lkj <- function(s, ctx, dim) {
  if (s$kind == "obs") stop(sprintf("jaba_model: lkj_corr() is for a parameter; `%s` is in `data`", s$name), call. = FALSE)
  if (length(dim) != 1L || dim < 2L) stop(sprintf("jaba_model: lkj_corr() needs dim = K (K >= 2) for `%s`", s$name), call. = FALSE)
  K <- as.integer(dim)
  eta <- dsl_eval(s$args$eta %||% 1, ctx, paste0("eta of `", s$name, "`"))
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
      } else if (r == 1L) {
        1
      } else if (c == r) {
        call("sqrt", call("-", 1, sumsq(r, r - 1L)))
      } else {
        z <- call("-", call("*", 2, call("[", u, which(pairs[, 1] == r & pairs[, 2] == c))), 1)
        if (c == 1L) z else call("*", z, call("sqrt", call("-", 1, sumsq(r, c - 1L))))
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
dsl_censor <- function(s, ctx, iv, y) {
  if (!is.null(dsl_dist_table()[[s$dist]]$out) || !is.null(dim(y))) {
    stop(sprintf("jaba_model: censor() is for univariate distributions and vector data (`%s`)", s$name), call. = FALSE)
  }
  if (anyNA(y)) stop(sprintf("jaba_model: censor(): `%s` has missing values; drop those rows (long format)", s$name), call. = FALSE)
  n <- length(y)
  lim <- function(b, inf) {
    if (is.null(b)) return(rep(inf, n))
    v <- dsl_eval(b, ctx, paste0("censor() limit of `", s$name, "`"))
    if (!is.numeric(v) || !length(v) %in% c(1L, n)) {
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

# 檢查並正規化 coords 引數
dsl_validate_coords <- function(coords) {
  if (is.null(coords)) return(NULL)
  if (!is.list(coords) || length(coords) == 0L) {
    stop("jaba_model: `coords` must be a non-empty named list of coordinate vectors (e.g. list(person = 1:N, item = 1:J))",
      call. = FALSE)
  }
  nm <- names(coords) %||% rep("", length(coords))
  if (any(nm == "") || anyDuplicated(nm)) {
    stop("jaba_model: every entry of `coords` must have a unique non-empty name", call. = FALSE)
  }
  for (cn in nm) {
    v <- coords[[cn]]
    if (length(v) < 1L) {
      stop(sprintf("jaba_model: coords$%s must have length >= 1", cn), call. = FALSE)
    }
    if (anyNA(v)) {
      stop(sprintf("jaba_model: coords$%s must not contain NA values", cn), call. = FALSE)
    }
    if (anyDuplicated(v)) {
      stop(sprintf("jaba_model: coords$%s must have unique coordinate labels", cn), call. = FALSE)
    }
    if (is.numeric(v) && length(v) == 1L && !is.na(v) && v > 1) {
      stop(sprintf("jaba_model: coords$%s has length 1 (value %s); pass coordinate labels such as 1:%s or seq_len(%s)",
        cn, as.character(v), as.character(v), as.character(v)), call. = FALSE)
    }
  }
  coords
}

#' Translate the embedded DSL syntax to IR statements
#'
#' @param model A `jaba_dsl` object from [jaba_model()].
#' @param data Named list of data and constants.
#' @param coords Optional named list of coordinate vectors (PyMC-style), e.g.
#'   `list(person = 1:100, item = paste0("I", 1:10))`.
#' @param inference Optional named list overriding latent-variable inference
#'   strategies without editing the model blueprint (see [dsl_set_inference()]).
#' @param strict Logical; default `getOption("jaba.ir.strict", TRUE)`. When
#'   `TRUE`, enforces one-obvious-way DSL rules: explicit `observed = TRUE`,
#'   closed lexical scope (`data` + `coords` only), canonical R link functions
#'   (`plogis`/`pnorm`/`qlogis`/`qnorm`), `|> ordered()` on free cutpoints of
#'   `ordered_logistic()`/`ordered_probit()`, and no `integrate()` or bare
#'   `mixture()`/`loglik()`. Set `strict = FALSE` for legacy compatibility.
#' @return A list containing `code`, `latent`, `constants`, `sr_adaptive`,
#'   `sr_grid`, `vi`, `fix`, `map`, `tie`, `ordered`, `cut`, `coords`,
#'   `dim_names`, and `data`.
#' @export
dsl_translate <- function(model, data, coords = NULL, inference = NULL,
                          strict = getOption("jaba.ir.strict", TRUE)) {
  if (!inherits(model, "jaba_dsl")) {
    stop("jaba_model: dsl_translate() requires a `jaba_dsl` object from jaba_model()", call. = FALSE)
  }
  coords <- dsl_validate_coords(coords)
  body <- model$expr
  if (!is.call(body) || !identical(body[[1]], as.name("{"))) stop("jaba_model: write the model as a { ... } block", call. = FALSE)
  if (length(body) < 2L) stop("jaba_model: the model has no statements", call. = FALSE)

  stmts <- lapply(as.list(body)[-1], dsl_statement, strict = strict)
  ll_idx <- 0L
  for (si in seq_along(stmts)) {
    if (isTRUE(stmts[[si]]$standalone_ll)) {
      ll_idx <- ll_idx + 1L
      stmts[[si]]$name <- paste0(".jaba_ll_", ll_idx)
    }
  }
  defined <- vapply(stmts, `[[`, character(1), "name")
  dup <- unique(defined[duplicated(defined)])
  if (length(dup) > 0L) stop("jaba_model: defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)

  # 合併 model$inference 與呼叫端 inference 覆寫，並檢查變數名存在於隨機宣告中
  eff_inf <- model$inference %||% list()
  if (!is.null(inference)) {
    if (!is.list(inference)) stop("jaba_model: `inference` must be a named list", call. = FALSE)
    inm <- names(inference) %||% rep("", length(inference))
    if (length(inference) > 0L && (any(inm == "") || anyDuplicated(inm))) {
      stop("jaba_model: `inference` entries must have unique variable names", call. = FALSE)
    }
    for (v in inm) eff_inf[[v]] <- dsl_parse_inference_spec(inference[[v]], v)
  }
  if (length(eff_inf) > 0L) {
    stoch_nms <- defined[vapply(stmts, \(s) s$kind == "stoch" && !isTRUE(s$standalone_ll), logical(1))]
    bad_inf <- setdiff(names(eff_inf), stoch_nms)
    if (length(bad_inf) > 0L) {
      stop(sprintf("jaba_model: `inference` names unknown or non-stochastic variable(s): %s",
        paste(bad_inf, collapse = ", ")), call. = FALSE)
    }
    for (si in seq_along(stmts)) {
      nm <- stmts[[si]]$name
      if (nm %in% names(eff_inf)) {
        ov <- eff_inf[[nm]]
        if (isTRUE(ov$clear)) {
          stmts[[si]]$method <- NULL
        } else {
          if (!is.null(stmts[[si]]$fix) || !is.null(stmts[[si]]$tie) || !is.null(stmts[[si]]$ordered) ||
              !is.null(stmts[[si]]$cut) || !is.null(stmts[[si]]$censor)) {
            stop(sprintf("jaba_model: cannot apply inference strategy `%s` to `%s` with fix/tie/ordered/cut/censor",
              ov$name, nm), call. = FALSE)
          }
          stmts[[si]]$method <- ov
        }
      }
    }
  }

  stmts <- dsl_order(stmts)
  defined <- vapply(stmts, `[[`, character(1), "name")

  # 迴圈變數：不和任何名稱重複（支援 3D：i, j, k 與序列 t）
  taken <- c(all.names(body), names(data))
  free <- Filter(\(v) !v %in% taken, c("i", "j", "k", "t", "l", paste0("i", 1:100)))
  iv <- list(i = as.name(free[1]), j = as.name(free[2]), k = as.name(free[3]), t = as.name(free[4]))

  ctx <- new.env(parent = emptyenv())
  ctx$strict <- isTRUE(strict)
  ctx$coords <- coords
  ctx$orig_data <- data
  ctx$mapped_coord_of <- list()
  ctx$axis_labels <- list()
  ctx$overrides <- list()
  ctx$dims <- lapply(data, \(x) as.integer(dim(x) %||% length(x)))
  ctx$dim_names <- list()
  for (dv in names(data)) {
    dn <- names(dimnames(data[[dv]]))
    if (!is.null(dn) && all(nzchar(dn))) {
      ctx$dim_names[[dv]] <- dn
    } else if (!is.null(attr(data[[dv]], "dim_names", exact = TRUE))) {
      ctx$dim_names[[dv]] <- attr(data[[dv]], "dim_names", exact = TRUE)
    }
  }
  # 封閉詞法作用域（strict = TRUE 只讀 data 與 baseenv；strict = FALSE 維持舊式 model$env）
  ctx$env <- list2env(data, parent = if (isTRUE(strict)) baseenv() else model$env)
  ctx$fun_env <- model$env
  ctx$stoch_names <- defined
  ctx$determ_names <- defined[vapply(stmts, \(s) identical(s$kind, "determ"), logical(1))]
  ctx$row_axis <- list()
  ctx$cont_roots <- list()
  ctx$data_names <- names(data)
  ctx$simplex_vars <- character()
  ctx$taken <- c(taken, unlist(lapply(iv, as.character)))
  ctx$constants <- list()

  out <- list()
  latent <- list()
  opts <- list()
  fixes <- list()
  maps <- list()
  ties <- list()
  ordered_out <- list()
  unknown_stmts <- list()
  determ_values <- list()
  ordered_axis_map <- list()
  stoch_unknown_declared <- character()
  cut_vars <- character()
  cut_args_list <- list()
  cut_alias <- list()
  cut_from <- NULL
  overrides <- list()

  for (s in stmts) {
    if (s$kind == "stoch") {
      if (isTRUE(s$standalone_ll)) {
        # 多結果或單結果 mixture() / loglik() 的 observed 檢查
        if (length(s$lhs_vars) > 0L) {
          miss_lhs <- setdiff(s$lhs_vars, names(data))
          if (length(miss_lhs) > 0L) {
            stop(sprintf("jaba_model: observed target(s) %s not found in `data`",
              paste(miss_lhs, collapse = ", ")), call. = FALSE)
          }
          if (isTRUE(strict) && !isTRUE(s$observed)) {
            stop(sprintf(
              "jaba_model (strict): observed %s statement for `%s` must include `observed = TRUE` (or use strict = FALSE in dsl_translate() or cond_model())",
              if (!is.null(s$mixture)) "mixture()" else "loglik()", paste(s$lhs_vars, collapse = ", ")
            ), call. = FALSE)
          }
          if (isFALSE(s$observed)) {
            stop(sprintf("jaba_model: `%s` is in `data` but marked `observed = FALSE`",
              paste(s$lhs_vars, collapse = ", ")), call. = FALSE)
          }
        }
        s$kind <- "obs"
      } else {
        in_data <- !is.null(data[[s$name]])
        if (isTRUE(s$observed)) {
          if (!in_data) {
            stop(sprintf("jaba_model: `%s` is marked `observed = TRUE` but is not in `data`", s$name), call. = FALSE)
          }
        } else if (isFALSE(s$observed)) {
          if (in_data) {
            stop(sprintf("jaba_model: `%s` is marked `observed = FALSE` but is present in `data`", s$name), call. = FALSE)
          }
        } else if (isTRUE(strict) && in_data) {
          part_latent <- anyNA(data[[s$name]]) && !is.null(s$method)
          if (!part_latent) {
            stop(sprintf(
              "jaba_model (strict): `%s` is in `data`; mark observed statements explicitly with `observed = TRUE` (or use strict = FALSE in dsl_translate() or cond_model())",
              s$name
            ), call. = FALSE)
          }
        }
        s$kind <- if (in_data) "obs" else "unknown"
      }
    }

    if (!is.null(s$value)) s$value <- dsl_matmul(s$value, ctx)
    if (!is.null(s$args)) s$args <- lapply(s$args, dsl_matmul, ctx = ctx)
    if (!is.null(s$mixture)) {
      s$mixture$weight <- dsl_matmul(s$mixture$weight, ctx)
      s$mixture$comps <- lapply(s$mixture$comps, dsl_matmul, ctx = ctx)
    }

    s <- dsl_check_stmt(s, ctx)
    # 連續的未知數，與由它算出來的量（取整數的檢查用）
    if (s$kind == "determ") {
      roots <- unique(unlist(ctx$cont_roots[intersect(all.vars(s$value), names(ctx$cont_roots))]))
      if (length(roots) > 0L) ctx$cont_roots[[s$name]] <- roots
    } else if (!isTRUE(s$standalone_ll) && (s$kind == "unknown" || !is.null(s$method)) && !isTRUE(s$dist %in% dsl_discrete)) {
      ctx$cont_roots[[s$name]] <- s$name
    }

    # 任意 K 成分 mixture() 降階為 log_mix（2 成分純量權重）或 log_mix_k（K >= 2 向量權重）
    if (!is.null(s$mixture)) {
      comp_lps <- s$mixture$comps
      K_mix <- length(comp_lps)
      n_ll <- dsl_common(vapply(comp_lps, dsl_rows, integer(1), dims = ctx$dims), comp_lps[[1L]])
      comp_idx <- lapply(comp_lps, dsl_index, dims = ctx$dims, n = n_ll, i = iv$i)
      w_expr <- s$mixture$weight
      is_const_vec_k <- FALSE
      if (is.call(w_expr) && !identical(w_expr[[1]], as.name("[")) && !dsl_has_empty(w_expr)) {
        cn_w <- dsl_constant(w_expr, ctx, paste0(s$name, "_w"))
        if (!is.null(cn_w)) {
          w_expr <- cn_w
          wd_c <- ctx$dims[[as.character(cn_w)]]
          if (length(wd_c) == 1L && wd_c == K_mix) is_const_vec_k <- TRUE
        }
      }

      # 判斷權重是純量/逐列機率 p（僅 K == 2 且非單純形向量）或是長度 K 的單純形向量 w[1:K] / w[i, 1:K]
      use_scalar_2 <- FALSE
      if (K_mix == 2L && !is_const_vec_k && !dsl_has_empty(w_expr)) {
        w_is_vec_k <- dsl_has_slice(w_expr)
        if (is.name(w_expr)) {
          wnm <- as.character(w_expr)
          wd <- ctx$dims[[wnm]]
          if (wnm %in% ctx$simplex_vars) w_is_vec_k <- TRUE
          if (!w_is_vec_k && length(wd) == 1L && wd == 2L && n_ll == 2L) {
            stop(sprintf(paste0("jaba_model: the mixture() weight `%s` has length 2, which is both the number of rows and ",
              "the number of components; write %s[1:2] for one weight per component, or %s[row] with `row = 1:2` in `data` for one per row"),
            wnm, wnm, wnm), call. = FALSE)
          }
          if (!is.null(wd) && length(wd) == 1L && wd == 2L && n_ll != 2L) w_is_vec_k <- TRUE
        }
        if (!w_is_vec_k) {
          w_rows <- tryCatch(dsl_rows(w_expr, ctx$dims), error = function(e) NA_integer_)
          if (!is.na(w_rows) && (w_rows == 1L || w_rows == n_ll)) use_scalar_2 <- TRUE
        }
      }
      if (use_scalar_2) {
        w_idx <- dsl_index(w_expr, ctx$dims, n_ll, iv$i)
        ll_call <- call("log_mix", w_idx, comp_idx[[1L]], comp_idx[[2L]])
      } else {
        rw <- dsl_vec_arg(w_expr, ctx, n_ll, iv$i, paste0(s$name, "_w"))
        if (rw$K != K_mix) {
          stop(sprintf("jaba_model: mixture() weight has length %d, but %d components were provided", rw$K, K_mix),
            call. = FALSE)
        }
        ll_call <- as.call(c(list(as.name("log_mix_k"), rw$expr), comp_idx))
      }
      # 處理 mixture() 觀測結果中的遺漏值 NA：將遺漏列的 .jaba_ll_k 標為 NA（ir$row_obs = FALSE），
      # 並於該變數未被其他敘述引用時將 NA 位置以 0 安全填補，避免 check_missing 誤報未建模
      ll_obs_vec <- numeric(n_ll)
      if (length(s$lhs_vars) > 0L) {
        row_na_mat <- lapply(s$lhs_vars, \(lv) {
          dv <- data[[lv]]
          if (is.null(dim(dv)) || length(dim(dv)) == 1L) {
            if (length(dv) == n_ll) is.na(dv) else rep(FALSE, n_ll)
          } else {
            if (nrow(dv) == n_ll) apply(is.na(dv), 1L, any) else rep(FALSE, n_ll)
          }
        })
        if (length(row_na_mat) > 1L) {
          na_sum <- Reduce(`+`, lapply(row_na_mat, as.integer))
          if (any(na_sum > 0L & na_sum < length(row_na_mat))) {
            stop(sprintf("jaba_model: multi-outcome mixture() target c(%s) has partly missing rows; all outcomes on a row must be jointly observed or jointly missing",
              paste(s$lhs_vars, collapse = ", ")), call. = FALSE)
          }
        }
        na_rows_ll <- Reduce(`|`, row_na_mat)
        if (any(na_rows_ll)) {
          ll_obs_vec[na_rows_ll] <- NA_real_
          other_refs <- unique(unlist(lapply(stmts, \(st) {
            if (identical(st$name, s$name)) return(character())
            c(all.vars(st$value), unlist(lapply(st$args, all.vars)),
              if (!is.null(st$mixture)) c(all.vars(st$mixture$weight), unlist(lapply(st$mixture$comps, all.vars))))
          })))
          for (lv in setdiff(s$lhs_vars, other_refs)) {
            dv_clean <- data[[lv]]
            dv_clean[is.na(dv_clean)] <- 0
            overrides[[lv]] <- dv_clean
          }
        }
      }
      overrides[[s$name]] <- ll_obs_vec
      ctx$dims[[s$name]] <- as.integer(n_ll)
      stmt_ll <- call("~", call("[", as.name(s$name), iv$i), call("dloglik", ll = ll_call))
      out <- c(out, list(dsl_loop(stmt_ll, iv$i, n_ll)))
      next
    }

    if (identical(s$dist, "loglik")) {
      if (isTRUE(s$standalone_ll)) {
        if (length(s$lhs_vars) > 0L) {
          ll_vars <- all.vars(s$args$ll)
          unused_lhs <- setdiff(s$lhs_vars, ll_vars)
          if (length(unused_lhs) > 0L) {
            stop(sprintf("jaba_model: LHS variable(s) %s are not used in loglik() expression",
              paste(unused_lhs, collapse = ", ")), call. = FALSE)
          }
        }
        n_ll <- dsl_rows(s$args$ll, ctx$dims)
        ll_obs_vec <- numeric(n_ll)
        if (length(s$lhs_vars) > 0L) {
          row_na_mat <- lapply(s$lhs_vars, \(lv) {
            dv <- data[[lv]]
            if (is.null(dim(dv)) || length(dim(dv)) == 1L) {
              if (length(dv) == n_ll) is.na(dv) else rep(FALSE, n_ll)
            } else {
              if (nrow(dv) == n_ll) apply(is.na(dv), 1L, any) else rep(FALSE, n_ll)
            }
          })
          na_rows_ll <- Reduce(`|`, row_na_mat)
          if (any(na_rows_ll)) {
            ll_obs_vec[na_rows_ll] <- NA_real_
            other_refs <- unique(unlist(lapply(stmts, \(st) {
              if (identical(st$name, s$name)) return(character())
              c(all.vars(st$value), unlist(lapply(st$args, all.vars)),
                if (!is.null(st$mixture)) c(all.vars(st$mixture$weight), unlist(lapply(st$mixture$comps, all.vars))))
            })))
            for (lv in setdiff(s$lhs_vars, other_refs)) {
              dv_clean <- data[[lv]]
              dv_clean[is.na(dv_clean)] <- 0
              overrides[[lv]] <- dv_clean
            }
          }
        }
        overrides[[s$name]] <- ll_obs_vec
        ctx$dims[[s$name]] <- as.integer(n_ll)
        s$kind <- "obs"
      } else {
        if (s$kind != "obs") stop(sprintf("jaba_model: loglik() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
        cn <- paste0(s$name, "_value")
        while (cn %in% ctx$taken) cn <- paste0(cn, "_")
        ctx$taken <- c(ctx$taken, cn)
        dv_val <- data[[s$name]]
        if (anyNA(dv_val)) {
          dv_clean <- dv_val
          dv_clean[is.na(dv_clean)] <- 0
          ctx$constants[[cn]] <- dv_clean
        } else {
          ctx$constants[[cn]] <- dv_val
        }
        ctx$dims[[cn]] <- ctx$dims[[s$name]]
        s$args$ll <- do.call(substitute, list(s$args$ll, stats::setNames(list(as.name(cn)), s$name)))
      }
    }

    if (!is.null(s$fix) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so fix() does not apply", s$name), call. = FALSE)
    }
    if (!is.null(s$tie) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so tie() does not apply", s$name), call. = FALSE)
    }
    if (!is.null(s$ordered) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so ordered() does not apply", s$name), call. = FALSE)
    }
    if (!is.null(s$cut) && s$kind != "unknown") {
      stop(sprintf("jaba_model: `%s` is in `data`, so cut() does not apply", s$name), call. = FALSE)
    }
    if (s$kind == "obs" && !is.null(s$method) && !anyNA(data[[s$name]])) {
      stop(sprintf(paste0("jaba_model: `%s` is in `data` (observed), so it cannot be integrated out; ",
        "give NA for the elements to integrate"), s$name), call. = FALSE)
    }
    if (s$kind == "determ" && !is.null(data[[s$name]])) {
      stop(sprintf("jaba_model: `%s` is in `data`; observed variables are written `%s ~ dist(..., observed = TRUE)`",
        s$name, s$name), call. = FALSE)
    }

    # strict 模式檢查：ordered_logistic / ordered_probit 的切點要看得出來是遞增的（dsl_check_cuts()）
    if (isTRUE(strict) && s$kind %in% c("obs", "unknown") && s$dist %in% c("ordered_logistic", "ordered_probit") &&
      length(intersect(all.vars(s$args$cutpoints), c(stoch_unknown_declared, names(determ_values)))) > 0L) {
      dsl_check_cuts(s$args$cutpoints, s$dist, list(n = length(data[[s$name]]), sliced = dsl_has_slice(s$args$cutpoints),
        ctx = ctx, data = data, axis = ordered_axis_map, unknown = unknown_stmts, determ = determ_values))
    }

    # 記錄未知隨機變數與 ordered 宣告
    if (s$kind == "unknown") {
      stoch_unknown_declared <- c(stoch_unknown_declared, s$name)
      unknown_stmts[[s$name]] <- s
    }

    active_par_name <- s$name
    if (s$kind == "determ") {
      determ_values[[s$name]] <- s$value
      n <- dsl_rows(s$value, ctx$dims)
      ctx$dims[[s$name]] <- n
      ctx$row_axis[[s$name]] <- dsl_row_axis(s$value, ctx, n, s$name)
      lhs <- if (n == 1L) as.name(s$name) else call("[", as.name(s$name), iv$i)
      stmt <- call("<-", lhs, dsl_index(s$value, ctx$dims, n, iv$i))
      out <- c(out, list(if (n == 1L) stmt else dsl_loop(stmt, iv$i, n)))
    } else if (!is.null(s$tie)) {
      ts <- dsl_tie_stmt(s, ctx, iv)
      out <- c(out, ts$code)
      ties[[s$name]] <- list(free_var = ts$free_var, map = ts$map, n_free = ts$n_free, fixed = ts$fixed)
      if (!is.null(ts$ordered_entry)) {
        ordered_out[[ts$free_var]] <- ts$ordered_entry
        ordered_axis_map[[s$name]] <- ts$ordered_entry$axis
      }
      active_par_name <- ts$free_var
    } else {
      code_s <- dsl_dist_stmt(s, ctx, iv)
      out <- c(out, code_s)
    }

    if (!is.null(s$censor)) {
      if (s$kind != "obs") stop(sprintf("jaba_model: censor() is for observed data; give `%s` in `data`", s$name), call. = FALSE)
      cs <- dsl_censor(s, ctx, iv, data[[s$name]])
      out <- c(out, cs$code)
      overrides <- c(overrides, cs$data)
    }
    if (!is.null(s$ordered) && is.null(s$tie)) {
      if (!is.null(dsl_dist_table()[[s$dist]]$out)) {
        stop(sprintf("jaba_model: ordered() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
      }
      ax <- dsl_resolve_ordered_axis(s$ordered, ctx$dims[[s$name]], ctx$dim_names[[s$name]], s$name, ctx)
      ordered_out[[s$name]] <- list(axis = ax)
      ordered_axis_map[[s$name]] <- ax
    }
    if (!is.null(s$fix) && is.null(s$tie)) {
      if (!is.null(dsl_dist_table()[[s$dist]]$out)) {
        stop(sprintf("jaba_model: fix() is available for univariate distributions, not %s()", s$dist), call. = FALSE)
      }
      vals <- dsl_eval(s$fix, ctx, paste0("fix() of `", s$name, "`"))
      dims_v <- ctx$dims[[s$name]]
      if (!is.null(dim(vals)) && !identical(as.integer(dim(vals)), as.integer(dims_v))) {
        stop(sprintf("jaba_model: fix() for `%s` has dimensions %s, expected %s",
          s$name, paste(dim(vals), collapse = " x "), paste(dims_v, collapse = " x ")), call. = FALSE)
      }
      n_el <- prod(dims_v)
      if (length(vals) == 1L) vals <- rep(vals, n_el)
      if (length(vals) != n_el) {
        stop(sprintf("jaba_model: fix() for `%s` needs %d values (NA for the ones to estimate)", s$name, n_el), call. = FALSE)
      }
      dsl_check_fix(s$name, vals, dims_v, code_s[[1L]], s$dist, ctx)
      if (length(dims_v) >= 2L) vals <- array(vals, dim = dims_v)
      free_mask <- is.na(vals)
      fixes[[s$name]] <- vals
      maps[[s$name]] <- factor(ifelse(free_mask, cumsum(free_mask), NA))
    }
    if (!is.null(s$cut)) {
      cut_vars <- c(cut_vars, active_par_name)
      if (!identical(active_par_name, s$name)) cut_alias[[s$name]] <- active_par_name
      ca <- list()
      for (cnm in names(s$cut)) {
        if (cnm == "from") {
          if (!is.null(cut_from) && !identical(cut_from, s$cut$from)) {
            stop("jaba_model: write `cut(from = ...)` once (all cut() parameters share the same `from`)", call. = FALSE)
          }
          cut_from <- s$cut$from
        } else {
          val <- dsl_eval(s$cut[[cnm]], ctx, paste0("cut(", cnm, " =) of `", s$name, "`"))
          if (cnm == "se" && (!is.character(val) || length(val) != 1L || !val %in% dsl_cut_se_choices)) {
            stop(sprintf("jaba_model: cut(se =) must be one of %s",
              paste0("\"", dsl_cut_se_choices, "\"", collapse = ", ")), call. = FALSE)
          }
          ca[[cnm]] <- val
        }
      }
      cut_args_list[[active_par_name]] <- ca
    }
    if (!is.null(s$method)) {
      m <- s$method
      latent[[dsl_methods[[m$name]]$latent]] <- c(latent[[dsl_methods[[m$name]]$latent]], s$name)
      opts[[m$name]][[s$name]] <- if (isTRUE(m$evaluated)) {
        m$args
      } else {
        lapply(m$args, dsl_eval, ctx = ctx, label = paste0(m$name, "() of `", s$name, "`"))
      }
    }
  }

  # 未知數不在 data 裡，模式裡也沒有東西用到它：多半是忘了給資料
  used <- unique(unlist(lapply(stmts, \(s) {
    c(all.vars(s$value), unlist(lapply(s$args, all.vars)), all.vars(s$lower), all.vars(s$upper),
      if (!is.null(s$mixture)) c(all.vars(s$mixture$weight), unlist(lapply(s$mixture$comps, all.vars))))
  })))
  unused <- vapply(stmts, \(s) s$kind == "stoch" && !isTRUE(s$standalone_ll) && is.null(data[[s$name]]) && !s$name %in% used, logical(1))
  if (any(unused)) {
    v <- defined[unused][1]
    stop(sprintf("jaba_model: `%s ~ ...` is not in `data` and nothing in the model uses it; if it is observed, give `%s` in `data` with `observed = TRUE`",
      v, v), call. = FALSE)
  }

  # 逐變數推論規則表（rules[[var]] = list(rule = ..., ...)），允許 quadrature 不同點數與 vi() 混搭
  rules_out <- list()
  for (m_nm in names(opts)) {
    for (v_nm in names(opts[[m_nm]])) {
      rules_out[[v_nm]] <- c(list(rule = m_nm), opts[[m_nm]][[v_nm]])
    }
  }
  sr_adaptive <- if (!is.null(opts$quadrature)) {
    pts <- lapply(opts$quadrature, `[[`, "points")
    non_null <- Filter(Negate(is.null), pts)
    if (length(non_null) == 0L) {
      NULL
    } else if (length(unique(non_null)) == 1L && length(non_null) == length(pts)) {
      non_null[[1L]]
    } else if (length(unique(non_null)) == 1L) {
      non_null[[1L]]
    } else {
      vapply(pts, \(p) if (is.null(p)) NA_integer_ else as.integer(p), integer(1))
    }
  }
  sr_grid <- if (!is.null(opts$grid)) {
    nodes <- lapply(opts$grid, \(a) a$nodes)
    if (any(vapply(nodes, is.null, logical(1)))) nodes <- NULL
    nodes
  }
  vi <- NULL
  if (!is.null(opts$vi)) {
    u_vi <- unique(opts$vi)
    if (length(u_vi) == 1L) {
      a <- u_vi[[1L]]
      vi <- list(vi_method = a$method, q = a$q, S = a$S)
      vi <- vi[!vapply(vi, is.null, logical(1))]
    } else {
      vi <- lapply(opts$vi, \(a) {
        x <- list(vi_method = a$method, q = a$q, S = a$S)
        x[!vapply(x, is.null, logical(1))]
      })
    }
  }

  cut_out <- NULL
  if (length(cut_vars) > 0L) {
    # 合併共用 cut() 選項（如有衝突立即報錯）
    merged_cut <- list()
    for (cv in cut_vars) {
      ca <- cut_args_list[[cv]]
      for (kn in names(ca)) {
        if (!is.null(merged_cut[[kn]]) && !identical(merged_cut[[kn]], ca[[kn]])) {
          stop(sprintf("jaba_model: cut(%s =) must match across all cut() variables", kn), call. = FALSE)
        }
        merged_cut[[kn]] <- ca[[kn]]
      }
    }
    cut_out <- list(vars = cut_vars, args = merged_cut, from = cut_from, alias = cut_alias)
  }

  list(
    code = as.call(c(list(as.name("{")), out)),
    latent = if (length(latent) > 0L) latent,
    rules = if (length(rules_out) > 0L) rules_out,
    constants = ctx$constants,
    sr_adaptive = sr_adaptive,
    sr_grid = sr_grid,
    vi = vi,
    fix = fixes,
    map = maps,
    tie = ties,
    ordered = ordered_out,
    cut = cut_out,
    coords = coords,
    dim_names = ctx$dim_names,
    labels = dsl_axis_labels(ctx),
    data = utils::modifyList(ctx$overrides, overrides)
  )
}
