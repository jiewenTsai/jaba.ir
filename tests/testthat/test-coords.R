# 軸的標籤：因子的水準與 coords（後端用它命名參數元素）
test_that("dsl_translate() reports the labels of each axis: factor levels or coords", {
  d <- list(y = rnorm(6), g = factor(c("b", "a", "c", "a", "b", "c")), G = 3L)
  tr <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = G)
    y ~ normal(mu[g], 1, observed = TRUE)
  }), d)
  expect_identical(tr$labels$mu, list(c("a", "b", "c")))
  # 整數索引：沒有標籤
  tr2 <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = G)
    y ~ normal(mu[g], 1, observed = TRUE)
  }), list(y = d$y, g = as.integer(d$g), G = 3L))
  expect_null(tr2$labels$mu)
  # coords：沒有被因子索引的軸也有標籤
  tr3 <- dsl_translate(jaba_model({
    mu ~ normal(0, 5, dim = "school")
    y ~ normal(mu[g], 1, observed = TRUE)
  }), list(y = d$y, g = as.integer(d$g)), coords = list(school = c("north", "mid", "south")))
  expect_identical(tr3$labels$mu, list(c("north", "mid", "south")))
})

test_that("a model prints its statements", {
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    eta <- b[item]
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  out <- capture.output(print(m))
  expect_match(out[1], "jaba model: 3 statements \\(2 with `~`, 1 deterministic\\)")
  expect_true(any(grepl("y ~ bernoulli(logit = eta, observed = TRUE)", out, fixed = TRUE)))
  capture.output(r <- print(m))
  expect_identical(r, m)
})
