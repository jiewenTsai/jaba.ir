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

test_that("the graph plan draws without the IR and does not carry it", {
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
  # 計畫只帶畫圖用的小表：jaba.cond 把 IR 瘦身以後，計畫不能讓整份 IR 留在記憶體裡
  expect_null(gp$ir)
  expect_identical(gp$decl_order, ir$order)
  expect_identical(gp$var_dims$theta, ir$vars$theta$dims)

  gd <- ir_graph_data(gp, view = "moral")
  expect_s3_class(gd, "jaba_graph_data")
  expect_setequal(gd$nodes$id, c("theta", "b", "eta", "y"))
  expect_identical(gd$nodes$role[match(c("theta", "b", "eta", "y"), gd$nodes$id)], c("quadrature", "laplace", "determ", "obs"))
  # theta 與 b 只在 y 的宣告裡碰面（經過 eta）：道德圖有這一條，DAG 沒有
  moral <- gd$edges[gd$edges$kind == "moral", ]
  expect_identical(nrow(moral), 1L)
  expect_setequal(c(moral$from, moral$to), c("theta", "b"))
  expect_false(any(ir_graph_data(gp, view = "dag")$edges$kind == "moral"))
  # 不畫決定性節點時，邊穿過 eta
  gd0 <- ir_graph_data(gp, view = "dag", show_determ = FALSE)
  expect_false("eta" %in% gd0$nodes$id)
  expect_setequal(gd0$edges$from[gd0$edges$to == "y"], c("theta", "b"))
  # 直接給 IR 也可以
  expect_identical(ir_graph_data(ir, view = "dag")$nodes$id, ir_graph_data(gp, view = "dag")$nodes$id)
})

test_that("graph data from another package is drawn as given: own roles, colours and edge labels", {
  gd <- structure(list(
    nodes = data.frame(id = c("f 1", "v"), label = c("y ~\nbern", "a [5]\nsum out"), role = c("factor", "sum out"),
      shape = c("box", "ellipse"), fill = c("#E2E8F0", "#FEFCBF"), border = c("#1A202C", "#B7791F")),
    edges = data.frame(from = c("f 1", "f 1"), to = c("v", "v"), kind = c("changed", "dropped"), label = c("normal, changed", "")),
    view = "messages", title = "messages"), class = "jaba_graph_data")
  expect_identical(ir_graph_data(gd), gd)
  mm <- ir_mermaid(gd)
  expect_match(mm, "n_f_1 ==>|normal, changed| n_v", fixed = TRUE)
  expect_match(mm, "n_f_1 -.-> n_v", fixed = TRUE)
  expect_match(mm, "classDef sum_out fill:#FEFCBF,stroke:#B7791F", fixed = TRUE)
  dt <- ir_dot(gd)
  expect_match(dt, "label=\"normal, changed\", penwidth=2", fixed = TRUE)
  expect_match(dt, "fillcolor=\"#FEFCBF\", color=\"#B7791F\"", fixed = TRUE)
  tf <- tempfile(fileext = ".png")
  grDevices::png(tf, width = 640, height = 480)
  res <- tryCatch(ir_plot(gd), finally = grDevices::dev.off())
  unlink(tf)
  expect_identical(res$title, "messages")
})
