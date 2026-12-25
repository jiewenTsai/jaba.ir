# jaba_to_stan()／jaba_to_pymc()（2026-12-21 由 jaba2ppl 原型併入；交接 HANDOFF_jaba2ppl_to_jaba_ir.md 第 5 節 A 層，
# 加上有 jaba-golden 時的 golden 回歸與有 stanc／Python 時的語法檢查）

small_irt <- function() {
  set.seed(11)
  list(N = 20L, J = 3L, person = rep(1:20, 3), item = rep(1:3, each = 20), y = rbinom(60, 1, 0.5))
}

test_that("syntax without a full-Bayes translation stops with a message", {
  dat <- small_irt()
  st <- function(m, d = dat) jaba_to_stan(m, d)
  py <- function(m, d = dat) jaba_to_pymc(m, d)
  m_cut <- jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1) |> cut()
    y ~ bernoulli(logit = a + b, observed = TRUE)
  })
  expect_error(st(m_cut), "`\\|> cut\\(\\)` on `b` is a two-step cut-posterior estimator")
  expect_error(py(m_cut), "`\\|> cut\\(\\)` on `b` is a two-step cut-posterior estimator")
  # markov() 一定要配 |> enumerate()，Stan／PyMC 才能把它加總掉
  expect_error(st(jaba_model({
    z ~ markov(init = p0, trans = P, dim = c(N, 3))
    y ~ bernoulli(logit = z[person, 1], observed = TRUE)
  }), c(dat, list(p0 = c(0.5, 0.5), P = diag(2)))), "requires `\\|> enumerate\\(\\)`")
  expect_error(st(jaba_model({
    p ~ beta(1, 1)
    al ~ bernoulli(p, dim = c(N, 7)) |> enumerate()
    y ~ bernoulli(logit = al[person, 1], observed = TRUE)
  })), "K = 7 \\(> 6")
})

test_that("syntax added in the 2026-12-21 prototype update translates in both languages", {
  dat <- small_irt()
  both <- function(m, d = dat) {
    st <- jaba_to_stan(m, d); py <- jaba_to_pymc(m, d)
    expect_true(nzchar(st$code) && nzchar(py$code))
    expect_false(any(vapply(st$data, anyNA, logical(1))))
    expect_false(any(vapply(py$data, anyNA, logical(1))))
    invisible(list(st = st, py = py))
  }
  r <- both(jaba_model({
    a ~ normal(0, 1, dim = J) |> tie(c(1, 1, 2))
    y ~ bernoulli(logit = a[item], observed = TRUE)
  }))
  expect_match(r$st$code, "a_free", fixed = TRUE)
  both(jaba_model({
    w ~ beta(1, 1)
    m1 ~ normal(0, 1)
    m2 ~ normal(0, 1)
    x ~ mixture(w, normal(m1, 1), normal(m2, 1), observed = TRUE)
  }), list(x = rnorm(10)))
  r <- both(jaba_model({
    S ~ wishart(4, I2)
    eta ~ multi_normal(zero, cov = S, dim = N) |> laplace()
    y ~ normal(eta[person, 1], 1, observed = TRUE)
  }), c(dat, list(I2 = diag(2), zero = c(0, 0))))
  expect_match(r$st$code, "wishart(", fixed = TRUE)
  both(jaba_model({
    w1 ~ dirichlet(rep(1, 2))
    w2 ~ dirichlet(rep(1, 2))
    a1 ~ normal(0, 2, dim = 2)
    a2 ~ normal(0, 2, dim = 2)
    c1 ~ categorical(w1, dim = N) |> enumerate()
    c2 ~ categorical(w2, dim = N) |> enumerate()
    y ~ bernoulli(logit = a1[c1[person]] + a2[c2[person]], observed = TRUE)
  }))
  # 1D bernoulli 的 enumerate 要寫成 dim = c(N, K)；兩個一起用時原型報的是 NA 比較錯誤，這裡要是清楚的訊息
  expect_error(jaba_to_stan(jaba_model({
    p ~ beta(1, 1)
    z1 ~ bernoulli(p, dim = N) |> enumerate()
    z2 ~ bernoulli(p, dim = N) |> enumerate()
    y ~ bernoulli(logit = z1[person] + z2[person], observed = TRUE)
  }), dat), "expects 2D dim")
})

test_that("a small model translates: supports, non-centering, keywords, abs, powers, 0-based indices", {
  dat <- small_irt()
  m <- jaba_model({
    lambda ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, s, dim = N) |> quadrature()
    y ~ bernoulli(logit = lambda[item] * abs(theta[person]) - pow(b[item], 2), observed = TRUE)
  })
  st <- jaba_to_stan(m, dat)
  expect_named(st, c("code", "data"))
  expect_match(st$code, "vector<lower=0>[J] lambda;", fixed = TRUE)
  expect_match(st$code, "real<lower=0> s;", fixed = TRUE)
  expect_match(st$code, "vector[N] theta = 0.0 + s * z_theta;", fixed = TRUE)
  expect_match(st$code, "z_theta ~ std_normal();", fixed = TRUE)
  expect_match(st$code, "abs(theta[person])", fixed = TRUE)
  expect_false(grepl("fabs(", st$code, fixed = TRUE))
  expect_match(st$code, "b[item] .^ 2.0", fixed = TRUE)
  expect_identical(st$data$n_y, 60L)
  # 中心化
  expect_false(grepl("z_theta", jaba_to_stan(m, dat, noncentered = FALSE)$code, fixed = TRUE))

  py <- jaba_to_pymc(m, dat, data_file = "irt.json")
  expect_match(py$code, 'with open("irt.json") as f:', fixed = TRUE)
  # Python 保留字：變數 lambda_，PyMC 名稱仍是 "lambda"
  expect_match(py$code, 'lambda_ = pm.LogNormal("lambda"', fixed = TRUE)
  expect_match(py$code, 'person_idx = data["person"].astype("int64") - 1', fixed = TRUE)
  expect_match(py$code, "pm.math.abs(theta[person_idx])", fixed = TRUE)
  expect_match(py$code, "b[item_idx] ** 2.0", fixed = TRUE)
})

test_that("strict follows jaba.ir.strict, and write_pymc_data drops NA columns", {
  dat <- small_irt()
  m_old <- structure(list(expr = quote({
    a ~ normal(0, 1)
    y ~ bernoulli(p = inv_logit(a), observed = TRUE)
  })), class = "jaba_dsl")
  expect_error(jaba_to_stan(m_old, dat), "plogis")
  old <- options(jaba.ir.strict = FALSE)
  on.exit(options(old), add = TRUE)
  expect_match(jaba_to_stan(m_old, dat)$code, "y ~ bernoulli")
  options(old)

  skip_if_not_installed("jsonlite")
  f <- tempfile(fileext = ".json")
  expect_identical(write_pymc_data(list(a = 1:3, m = matrix(1:4, 2), mask = c(1, NA)), f), f)
  back <- jsonlite::read_json(f, simplifyVector = TRUE)
  expect_named(back, c("a", "m"))
  expect_equal(back$m, matrix(1:4, 2))
})

test_that("the six reference models translate to Stan and PyMC", {
  cs <- j2p_cases()
  for (nm in names(cs)) {
    st <- jaba_to_stan(cs[[nm]]$model, cs[[nm]]$data)
    py <- jaba_to_pymc(cs[[nm]]$model, cs[[nm]]$data)
    expect_true(nzchar(st$code) && grepl("model {", st$code, fixed = TRUE), info = nm)
    expect_true(grepl("with pm.Model() as model:", py$code, fixed = TRUE), info = nm)
    expect_false(any(vapply(st$data, anyNA, logical(1))), info = nm)
  }
  # 旗艦型 c：相關矩陣的 lkj_corr 先驗要在
  expect_match(jaba_to_stan(cs$t2_flagc$model, cs$t2_flagc$data)$code, "lkj_corr", fixed = TRUE)
  # GRM：矩陣切點逐列
  expect_match(jaba_to_stan(cs$t3_grm$model, cs$t3_grm$data)$code, "ordered_logistic", fixed = TRUE)
})

# 截斷的機率含未知數時不是常數。手算的密度見 test-logjoint.R；這裡看程式有沒有寫 T[ , ]
test_that("bounds with unknown parameters keep their normalizing constant", {
  dat <- list(J = 4L, g = rep(1:4, 2), y = c(1, 2, 1.5, 0.3, 2, 1, 1, 0.8), lo = c(0.1, 0.2, 0.1, 0), low = 0.5)
  tr <- \(e, f) f(eval(call("jaba_model", e)), dat)$code
  has <- \(x, ...) for (p in c(...)) expect_match(x, p, fixed = TRUE)
  e <- quote({
    s ~ half_normal(1)
    u ~ normal(0.5, s, dim = J, lower = lo)
    y ~ normal(u[g], 1, observed = TRUE)
  })
  st <- tr(e, jaba_to_stan)
  has(st, "vector<lower=lo>[J] u;", "vector[J] each_u = lo;", "for (i in 1:J) u[i] ~ normal(0.5, s) T[each_u[i], ];")
  has(tr(e, jaba_to_pymc), "pm.Truncated(\"u\", pm.Normal.dist(mu=0.5, sigma=s), lower=data_lo, upper=None, shape=J)")
  # 沒有未知數：常數，不寫
  e[[3]] <- quote(u ~ normal(0.5, 1, dim = J, lower = lo))
  expect_false(grepl(" T[", tr(e, jaba_to_stan), fixed = TRUE))
  # 積分管線不能因為非中心化而丟掉界限
  e[[3]] <- quote(u ~ normal(0, s, dim = J, lower = 0) |> laplace())
  has(tr(e, jaba_to_stan), "vector<lower=0>[J] u;", "T[0.0, ]")
  has(tr(e, jaba_to_pymc), "pm.Truncated(\"u\"")
  # 觀測變數的截斷
  e[[4]] <- quote(y ~ normal(u[g], s, lower = 0, upper = 9, observed = TRUE))
  has(tr(e, jaba_to_stan), "vector[n_y] each_y = u[g];", "for (i in 1:n_y) y[i] ~ normal(each_y[i], s) T[0.0, 9.0];")
  has(tr(e, jaba_to_pymc), "pm.Truncated(\"y\", pm.Normal.dist(mu=u[g_idx], sigma=s), lower=0, upper=9, observed=data_y)")
  # 純量，界限是資料裡的小數（以前宣告成整數）和 R 的次方
  e[[4]] <- quote(y ~ normal(u[g], 1, observed = TRUE))
  e[[3]] <- quote({
    u ~ normal(0, 1, dim = J)
    k ~ normal(0, s, lower = low, upper = 2^3)
  })
  e <- as.call(c(as.list(e)[1:2], as.list(e[[3]])[-1], e[[4]]))
  has(tr(e, jaba_to_stan), "real low;", "k ~ normal(0.0, s) T[low, 2.0 ^ 3.0];")
  has(tr(e, jaba_to_pymc), "upper=2.0 ** 3.0)")
  # gamma 的 lower = 0 不是截斷
  e[[4]] <- quote(k ~ gamma(2, s, lower = 0))
  has(tr(e, jaba_to_stan), "real<lower=0> k;", "k ~ gamma(2.0, s);")
  # 沒有寫法的組合停
  e[[4]] <- quote(k ~ normal(0, s, dim = 3, lower = 0) |> ordered())
  for (f in list(jaba_to_stan, jaba_to_pymc)) expect_error(tr(e, f), "ordered() with `lower` or `upper`", fixed = TRUE)
  e[[4]] <- quote(k ~ normal(0, s, dim = c(3, 2)) |> ordered(axis = 1))
  for (f in list(jaba_to_stan, jaba_to_pymc)) expect_error(tr(e, f), "ordered(axis = 1)", fixed = TRUE)
  e[[4]] <- quote(k ~ half_normal(s, dim = 3) |> ordered())
  has(tr(e, jaba_to_stan), "positive_ordered[")
  e[[4]] <- quote(k ~ normal(0, s))
  e[[5]] <- quote(y ~ normal(u[g], s, lower = 0, observed = TRUE) |> censor(upper = 2))
  for (f in list(jaba_to_stan, jaba_to_pymc)) expect_error(tr(e, f), "together with censor()", fixed = TRUE)
  e <- quote({
    s ~ half_normal(1)
    p ~ dirichlet(rep(1, 2))
    mu ~ normal(0, 1, dim = 2)
    z ~ categorical(p, dim = J) |> enumerate()
    y ~ normal(mu[z[g]], s, lower = 0, observed = TRUE)
  })
  for (f in list(jaba_to_stan, jaba_to_pymc)) expect_error(tr(e, f), "reads an enumerated variable", fixed = TRUE)
})

test_that("Stan stops for a discrete parameter", {
  dat <- list(J = 4L, y = rnorm(4), z0 = c(1, NA, 0, NA), z1 = c(1, 0, 0, 1))
  st <- \(rhs) jaba_to_stan(eval(substitute(jaba_model({
    p ~ beta(1, 1)
    z ~ R
    y ~ normal(z, 1, observed = TRUE)
  }), list(R = rhs))), dat)
  expect_error(st(quote(bernoulli(p, dim = J))), "Stan has no discrete parameters: `z ~ bernoulli()`", fixed = TRUE)
  expect_error(st(quote(bernoulli(p, dim = J) |> fix(z0))), "Stan has no discrete parameters", fixed = TRUE)
  expect_error(st(quote(bernoulli(p, dim = J) |> fix(z1, as_data = TRUE))), "Stan has no discrete parameters", fixed = TRUE)
  expect_match(st(quote(bernoulli(p, dim = J) |> fix(z1)))$code, "vector[J] z = z_fix_val;", fixed = TRUE)
})

# ---- jaba-golden（有原始 golden 資料時） ----
golden_dir <- function() {
  d <- Sys.getenv("JABA_GOLDEN_DIR")
  if (nzchar(d) && dir.exists(file.path(d, "cases"))) d else ""
}
golden_case <- function(id) {
  cs <- readRDS(file.path(golden_dir(), "cases", paste0(id, ".rds")))
  a <- cs$args
  dat <- a$data
  if (is.null(dat) && length(a) >= 2L && is.list(a[[2]])) dat <- a[[2]]
  m <- a[[1]]
  if (!inherits(m, "jaba_dsl")) m <- structure(list(expr = m), class = "jaba_dsl")
  list(model = m, data = dat %||% list())
}

test_that("golden regressions: sizes, fix(), censoring, enumerate indexing, pow() in prod()", {
  skip_if(golden_dir() == "", "jaba-golden not found (set JABA_GOLDEN_DIR)")
  tr <- function(id, f) { g <- golden_case(id); f(g$model, g$data, strict = FALSE) }
  # g236：資料已有 n_ind，Stan data {} 只宣告一次
  s236 <- tr("g236", jaba_to_stan)$code
  expect_identical(lengths(regmatches(s236, gregexpr("int<lower=0> n_ind;", s236, fixed = TRUE))), 1L)
  # g008：|> fix() 展開成 *_fix_val 與 *_free_idx，回傳的 data 沒有 NA
  for (f in list(jaba_to_stan, jaba_to_pymc)) {
    r <- tr("g008", f)
    expect_true(all(c("lambda_fix_val", "lambda_free_idx") %in% names(r$data)))
    expect_false(any(vapply(r$data, anyNA, logical(1))))
  }
  # g327：設限的 PyMC 觀測值夾在 [lower, upper] 裡
  expect_match(tr("g327", jaba_to_pymc)$code, "pm.Censored(", fixed = TRUE)
  # g038：enumerate 的類別在索引位置 0 起算、算術位置 1 起算（2 * cls[person] - 3）
  p038 <- tr("g038", jaba_to_pymc)$code
  expect_match(p038, "2.0 * (_c_cls + 1) - 3.0", fixed = TRUE)
  # g331：Stan 用 abs()；g347（DINA）：prod(a^b) 能轉
  expect_false(grepl("fabs(", tr("g331", jaba_to_stan)$code, fixed = TRUE))
  expect_true(nzchar(tr("g347", jaba_to_stan)$code))
})

test_that("generated Stan passes stanc and generated Python parses (when available)", {
  stanc <- Sys.getenv("JABA_STANC", "")
  if (!nzchar(stanc)) {
    cp <- Sys.glob(file.path(Sys.getenv("HOME"), ".cmdstan", "cmdstan-*", "bin", "stanc"))
    stanc <- if (length(cp)) cp[length(cp)] else ""
  }
  py <- Sys.which("python3")
  skip_if(!nzchar(stanc) && !nzchar(py), "neither stanc nor python3 found")
  cs <- j2p_cases()
  # fix()、界限、矩陣的每種敘述都在
  for (count in c(FALSE, TRUE)) {
    cs[[paste0("fix_bounds_", count)]] <- list(model = eval(substitute(jaba_model({
      s ~ half_normal(1, dim = K)
      k ~ half_normal(1)
      b ~ normal(0, k, dim = I, lower = lo, upper = 3)
      b_free ~ normal(0, k, dim = I, lower = lo) |> fix(fv, as_data = count)
      L ~ normal(b, s, dim = c(I, K), lower = -4) |> fix(Lf, as_data = count)
      M ~ normal(b, s, dim = c(I, K), lower = -4)
      Q ~ normal(0, k, dim = c(I, K)) |> fix(Lf, as_data = count) |> tie(Lt)
      y ~ normal(L[i, j] + M[i, j] + Q[i, j] + b_free[i], k, lower = 0, observed = TRUE)
    }), list(count = count))), data = list(I = 3L, K = 2L, i = rep(1:3, 2), j = rep(1:2, each = 3), y = 1:6 / 2, lo = c(-1, 0, -2),
      fv = c(1, NA, 0), Lf = matrix(c(1, NA, NA, 0, NA, NA), 3), Lt = matrix(c(NA, "a", "a", NA, "b", NA), 3)))
  }
  td <- tempfile("codegen")
  dir.create(td)
  for (nm in names(cs)) {
    if (nzchar(stanc)) {
      f <- file.path(td, paste0(nm, ".stan"))
      writeLines(jaba_to_stan(cs[[nm]]$model, cs[[nm]]$data)$code, f)
      out <- suppressWarnings(system2(stanc, c("--info", f), stdout = TRUE, stderr = TRUE))
      expect_null(attr(out, "status"), info = paste(nm, paste(out, collapse = "\n")))
    }
    if (nzchar(py)) {
      # forward slashes: in a Python string the backslashes of a Windows path are escapes
      f <- file.path(normalizePath(td, winslash = "/"), paste0(nm, ".py"))
      writeLines(jaba_to_pymc(cs[[nm]]$model, cs[[nm]]$data)$code, f)
      out <- suppressWarnings(system2(py, c("-c", shQuote(sprintf("import ast; ast.parse(open('%s').read())", f))),
        stdout = TRUE, stderr = TRUE))
      expect_null(attr(out, "status"), info = paste(nm, paste(out, collapse = "\n")))
    }
  }
})
