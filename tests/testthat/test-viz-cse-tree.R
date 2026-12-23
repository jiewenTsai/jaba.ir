test_that("variational() pipe and dsl_set_inference work identically to vi()", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m_var <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(points = 7)
    u ~ normal(0, 1, dim = 2) |> variational(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  m_vi <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(points = 7)
    u ~ normal(0, 1, dim = 2) |> vi(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  tr_var <- dsl_translate(m_var, dat)
  tr_vi <- dsl_translate(m_vi, dat)
  expect_identical(tr_var$rules, tr_vi$rules)
  expect_identical(tr_var$vi, tr_vi$vi)

  m_lat <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(points = 7)
    u ~ normal(0, 1, dim = 2) |> latent()
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  m_over <- dsl_set_inference(m_lat, u = list("variational", S = 16))
  expect_identical(dsl_translate(m_over, dat)$rules, tr_vi$rules)
})

test_that("ir_cse detects repeated subexpressions across and within declarations", {
  dat <- list(
    y1 = c(1.0, 2.0, 3.0, 4.0),
    y2 = c(0.5, 1.5, 2.5, 3.5),
    x = c(1, 2, 3, 4)
  )
  m <- jaba_model({
    a ~ normal(0, 2)
    b ~ normal(0, 2)
    y1 ~ normal(a + b * x, 1, observed = TRUE)
    y2 ~ normal(b * x + a, 1, observed = TRUE)
  })
  tr <- dsl_translate(m, dat)
  ir <- ir_compile(tr$code, dat)
  gp <- ir_graph_plan(ir)
  expect_true(length(gp$cse) >= 1L)
  expect_true(any(vapply(gp$cse, \(r) r$count >= 2L && length(r$decls) >= 2L, logical(1))))
})

test_that("ir_graph_plan detects 3-level nested_tree and multi-specific bifactor", {
  # 3-level nested hierarchy: school -> class -> student
  dat3 <- list(
    y = rnorm(8),
    student = c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L),
    cls_of = c(1L, 1L, 2L, 2L),
    sch_of = c(1L, 1L)
  )
  m3 <- jaba_model({
    sch ~ normal(0, 1, dim = 1) |> laplace()
    cls ~ normal(sch[sch_of], 1, dim = 2) |> laplace()
    stu ~ normal(cls[cls_of], 1, dim = 4) |> quadrature(points = 5)
    y ~ normal(stu[student], 1, observed = TRUE)
  })
  tr3 <- dsl_translate(m3, dat3)
  ir3 <- ir_compile(tr3$code, dat3)
  gp3 <- ir_graph_plan(ir3, rules = tr3$rules)
  expect_identical(gp3$elim_tree$kind, "nested_tree")
  expect_identical(gp3$elim_tree$n_levels, 3L)
  expect_identical(gp3$elim_tree$order, c("stu", "cls", "sch"))

  # Multi-specific bifactor: g + s1 + s2
  datb <- list(
    y1 = c(0L, 1L, 1L, 0L),
    y2 = c(1L, 0L, 0L, 1L),
    p = c(1L, 1L, 2L, 2L)
  )
  mb <- jaba_model({
    g ~ normal(0, 1, dim = 2) |> quadrature(points = 5)
    s1 ~ normal(0, 1, dim = 2) |> quadrature(points = 5)
    s2 ~ normal(0, 1, dim = 2) |> quadrature(points = 5)
    b1 ~ normal(0, 2)
    b2 ~ normal(0, 2)
    y1 ~ bernoulli(logit = g[p] + s1[p] + b1, observed = TRUE)
    y2 ~ bernoulli(logit = g[p] + s2[p] + b2, observed = TRUE)
  })
  trb <- dsl_translate(mb, datb)
  irb <- ir_compile(trb$code, datb)
  gpb <- ir_graph_plan(irb, rules = trb$rules)
  expect_identical(gpb$elim_tree$kind, "bifactor_multi")
  expect_identical(gpb$elim_tree$gen, "g")
  expect_setequal(gpb$elim_tree$specs, c("s1", "s2"))
})

test_that("ir_mermaid, ir_dot, and ir_plot render all views cleanly", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(points = 7)
    b ~ normal(0, 2, dim = 2) |> laplace()
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  tr <- dsl_translate(m, dat)
  ir <- ir_compile(tr$code, dat)
  gp <- ir_graph_plan(ir, rules = tr$rules)

  mm <- ir_mermaid(gp, view = "moral")
  expect_true(grepl("^flowchart TD", mm))
  expect_true(grepl("n_theta", mm) && grepl("n_b", mm) && grepl("n_y", mm))

  dt <- ir_dot(gp, view = "plan", rankdir = "LR")
  expect_true(grepl("digraph jaba_ir", dt))
  expect_true(grepl("rankdir=LR", dt))

  tf <- tempfile(fileext = ".png")
  on.exit(unlink(tf), add = TRUE)
  grDevices::png(tf, width = 640, height = 480)
  on.exit(grDevices::dev.off(), add = TRUE)
  res <- plot(gp, view = "moral")
  expect_true(is.list(res) && nrow(res$nodes) >= 4L)
})
