# 消去樹的標籤要和連通塊（ir_unit_labels()）一致；共用子式的兩個缺陷
plan_of <- function(m, d) {
  tr <- dsl_translate(m, d)
  ir <- ir_compile(tr$code, c(utils::modifyList(d, tr$data), tr$constants))
  list(ir = ir, gp = ir_graph_plan(ir, rules = tr$rules))
}
kind_of <- function(m, d) plan_of(m, d)$gp$elim_tree$kind
# 逐對走圖的連通塊（不用套件的函數）：回傳每個潛在元素的塊
blocks_by_hand <- function(ir, v) {
  n <- length(ir$row_decl)
  adj <- matrix(FALSE, n, n)
  lat <- seq_len(n) %in% ir$def[[v]]
  # 往下只穿過潛在列與決定性列
  adj[cbind(ir$edges$from, ir$edges$to)] <- TRUE
  carries <- lat
  for (s in seq_len(n)) carries <- carries | (!ir$row_stoch & (colSums(adj[carries, , drop = FALSE]) > 0))
  adj[!carries, ] <- FALSE
  adj <- adj | t(adj)
  diag(adj) <- TRUE
  for (s in 1:12) adj <- (adj %*% adj) > 0
  unique(adj)[, ir$def[[v]], drop = FALSE]
}

test_that("independent_1d needs one block per element", {
  set.seed(1)
  p1 <- c(1L, 2L, 3L, 4L)
  p2 <- c(2L, 3L, 4L, 5L)
  d <- list(p1 = p1, p2 = p2, item = c(1L, 1L, 2L, 2L), y = c(0L, 1L, 1L, 0L), z = rnorm(5))
  rasch <- jaba_model({
    b ~ normal(0, 1, dim = 2)
    theta ~ normal(0, 1, dim = 5) |> quadrature(points = 5)
    y ~ bernoulli(logit = theta[p1] - b[item], observed = TRUE)
  })
  dyad <- jaba_model({
    b0 ~ normal(0, 1)
    theta ~ normal(0, 1, dim = 5) |> quadrature(points = 5)
    y ~ bernoulli(logit = b0 + theta[p1] - theta[p2], observed = TRUE)
  })
  chain <- jaba_model({
    rho ~ uniform(-1, 1)
    x ~ ar1(rho, 1, dim = 5) |> quadrature(points = 5)
    z ~ normal(x, 1, observed = TRUE)
  })
  # 經過決定性節點、經過總和也一樣
  via <- jaba_model({
    b0 ~ normal(0, 1)
    theta ~ normal(0, 1, dim = 5) |> quadrature(points = 5)
    gap <- theta[p1] - theta[p2]
    y ~ bernoulli(logit = b0 + gap, observed = TRUE)
  })
  all_of <- jaba_model({
    theta ~ normal(0, 1, dim = 5) |> quadrature(points = 5)
    y ~ bernoulli(logit = sum(theta), observed = TRUE)
  })
  expect_identical(kind_of(rasch, d), "independent_1d")
  for (m in list(dyad, chain, via, all_of)) expect_identical(kind_of(m, d), "connected")
  for (m in list(rasch, dyad, via, all_of, chain)) {
    pl <- plan_of(m, d)
    v <- pl$gp$elim_tree$vars
    hand <- nrow(blocks_by_hand(pl$ir, v)[rowSums(blocks_by_hand(pl$ir, v)) > 0, , drop = FALSE])
    expect_identical(ir_unit_labels(pl$ir, v)$n_unit, hand)
    expect_identical(length(unique(jaba.ir:::ir_latent_blocks(pl$ir, v))), hand)
    expect_identical(pl$gp$elim_tree$kind == "independent_1d", hand == 5L)
  }
  # 分段定義的決定性節點：宣告層看不出來，改算連通塊
  code <- function(k2) bquote({
    for (i in 1:4) th[i] ~ dnorm(0, 1)
    e[1] <- th[1]
    e[2] <- th[2] + .(k2)
    for (k in 3:4) e[k] <- th[k]
    for (r in 1:8) y[r] ~ dnorm(e[p[r]], 1)
  })
  k <- function(code) ir_graph_plan(ir_compile(code, list(p = rep(1:4, 2), y = numeric(8))), rules = list(th = "quadrature"))$elim_tree$kind
  expect_identical(k(code(0)), "independent_1d")
  expect_identical(k(code(quote(th[1]))), "connected")
})

test_that("nested_tree needs every row on one root-to-leaf path", {
  d <- list(y = rnorm(8), cls = rep(1:4, 2), tch = c(1:4, 1:4), sc = c(1L, 1L, 2L, 2L), st = c(1L, 1L, 2L, 2L), sx = c(1L, 2L, 1L, 2L))
  mk <- function(school_of_teacher, lik) eval(substitute(jaba_model({
    u ~ normal(0, 1, dim = 2) |> quadrature(points = 3)
    v ~ normal(u[sc], 1, dim = 4) |> quadrature(points = 3)
    w ~ normal(u[S], 1, dim = 4) |> quadrature(points = 3)
    y ~ normal(L, 1, observed = TRUE)
  }), list(S = as.name(school_of_teacher), L = str2lang(lik))))
  # v 與 w 是兄弟，被同一列讀到：不是樹。教師交叉時兩個學校也接起來
  expect_false(kind_of(mk("st", "v[cls] * w[tch]"), d) %in% c("nested_tree", "connected"))
  expect_identical(kind_of(mk("sx", "v[cls] + w[tch]"), d), "connected")
  # 一列讀到葉和它自己的上層：是樹；讀到別人的上層：不是
  tree <- function(s) eval(substitute(jaba_model({
    u ~ normal(0, 1, dim = 2) |> quadrature(points = 3)
    v ~ normal(u[sc], 1, dim = 4) |> quadrature(points = 3)
    y ~ normal(v[cls] + u[S], 1, observed = TRUE)
  }), list(S = s)))
  expect_identical(kind_of(tree(quote(sc[cls])), d), "nested_tree")
  expect_identical(kind_of(tree(quote(sx[cls])), d), "connected")
  pl <- plan_of(tree(quote(sc[cls])), d)
  expect_identical(pl$gp$elim_tree$n_units, ir_unit_labels(pl$ir, c("u", "v"))$n_unit)
})

test_that("ir_cse() keeps expressions on different grids apart", {
  code <- quote({
    for (i in 1:3) a[i] ~ dnorm(0, 1)
    for (i in 1:3) y[i] ~ dnorm(exp(a[p[i]]) * 3, 1)
    for (i in 1:5) z[i] ~ dnorm(exp(a[p[i]]) * 3, 1)
    for (i in 1:5) w[i] ~ dnorm(3 * exp(a[p[i]]) + 1, 1)
  })
  ir <- ir_compile(code, list(p = c(1L, 2L, 3L, 1L, 2L), y = rnorm(3), z = rnorm(5), w = rnorm(5)))
  cse <- ir_cse(ir)
  expect_length(cse, 1L)
  expect_identical(cse[[1]]$decls, 3:4)
  expect_identical(cse[[1]]$count, 2L)
})

test_that("long expressions do not stop the plan", {
  d <- c(stats::setNames(lapply(1:400, \(k) rnorm(3)), paste0("covariate_number_", 1:400)), list(y = rnorm(3)))
  long <- str2lang(paste0("b * (", paste(names(d)[1:400], collapse = " + "), ")"))
  m <- eval(substitute(jaba_model({
    b ~ normal(0, 1)
    y ~ normal(L, 1, observed = TRUE)
  }), list(L = long)))
  expect_s3_class(plan_of(m, d)$gp, "jaba_ir_graph_plan")
  st <- c("b ~ normal(0, 1)", "e0 <- b * x", sprintf("e%d <- sin(e%d) * e%d", 1:16, 0:15, 0:15), "y ~ normal(e16, 1, observed = TRUE)")
  deep <- eval(parse(text = paste0("jaba_model({", paste(st, collapse = "\n"), "})")))
  expect_s3_class(plan_of(deep, list(x = 1:3 / 3, y = rnorm(3)))$gp, "jaba_ir_graph_plan")
})

test_that("the printed plan separates what engines use from what is detected", {
  d <- list(p = rep(1:4, 3), q = rep(1:3, each = 4), y = rep(0:1, 6), t = rep(1:8, length.out = 12))
  out <- capture.output(print(plan_of(jaba_model({
    b ~ normal(0, 1, dim = 3)
    s ~ half_normal(1)
    theta ~ normal(0, s, dim = 4) |> quadrature(points = 5)
    y ~ bernoulli(logit = theta[p] - b[q], observed = TRUE)
  }), d)$gp))
  use <- which(out == "Engines use:")
  det <- which(out == "Detected, not used in the computation:")
  expect_true(use < det)
  expect_true(grep("independent_1d", out) > det && grep("quadrature: theta", out) < det && grep("repeated", out) > det)
})
