test_that("variational() pipe and dsl_set_inference work identically to vi()", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m_var <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> variational(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item]) |> manifest()
  })
  m_vi <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> vi(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item]) |> manifest()
  })
  tr_var <- dsl_translate(m_var, dat)
  tr_vi <- dsl_translate(m_vi, dat)
  expect_identical(tr_var$rules, tr_vi$rules)

  m_lat <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> latent()
    y ~ bernoulli(logit = theta[person] + u[item]) |> manifest()
  })
  m_over <- dsl_set_inference(m_lat, u = list("variational", S = 16))
  expect_identical(dsl_translate(m_over, dat)$rules, tr_vi$rules)
})

test_that("ir_mermaid() and ir_dot() write the picture of plot(), with readable text on every colour", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  g <- jaba_graph(jaba_model({
    theta ~ normal(0, 1, dim = 3) |> latent()
    b ~ normal(0, 2, dim = 2)
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  }), dat)
  mm <- ir_mermaid(g)
  expect_match(mm, "^flowchart TD")
  expect_match(mm, "n_theta([\"theta<br/>normal(0, 1)<br/>3 values", fixed = TRUE)
  expect_match(mm, "n_eta --> n_y", fixed = TRUE)
  expect_match(mm, "classDef observed fill:#1F2937,stroke:#1F2937,color:#FFFFFF", fixed = TRUE)
  expect_match(mm, "classDef computed .*stroke-dasharray")
  expect_match(ir_mermaid(g, show_determ = FALSE), "n_theta --> n_y", fixed = TRUE)
  dt <- ir_dot(g, rankdir = "LR")
  expect_match(dt, "rankdir=LR", fixed = TRUE)
  expect_match(dt, "n_theta [label=\"theta\", xlabel=\"normal(0, 1)\\l3 values", fixed = TRUE)
  # The tables can be changed and drawn again
  gd <- ir_graph_data(g)
  gd$nodes$fill[gd$nodes$id == "b"] <- "#FEFCBF"
  expect_match(ir_dot(gd), "fillcolor=\"#FEFCBF\"", fixed = TRUE)
  expect_error(ir_graph_data(ir_compile(quote({b ~ dnorm(0, 1)}))), "graph of jaba_graph()", fixed = TRUE)
  # A graph with one node has no edges
  one <- jaba_graph(jaba_model({y ~ normal(0, 1) |> manifest()}), list(y = c(0.3, -1)))
  expect_identical(nrow(ir_graph_data(one)$edges), 0L)
  expect_no_match(ir_mermaid(one), "-->", fixed = TRUE)
})

test_that("plot() draws a graph with the statements and the treatments that print() shows", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  g <- jaba_graph(jaba_model({
    tau ~ half_normal(2)
    b ~ normal(0, tau, dim = 2)
    theta ~ normal(0, 1, dim = 3) |> latent()
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  }), dat) |> integrate_out(b)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pic <- plot(g)
  label <- stats::setNames(pic$nodes$label, pic$nodes$id)
  expect_identical(label[["b"]], "b\nnormal(0, tau)\n2 values, by item, integrated out")
  expect_identical(label[["tau"]], "tau\nhalf_normal(2)\n1 value")
  expect_identical(label[["y"]], "y\nbernoulli(logit = eta)\n6 values, observed")
  expect_setequal(paste(pic$edges$from, pic$edges$to), c("tau b", "theta eta", "b eta", "eta y"))
  short <- plot(g, show_determ = FALSE)
  expect_setequal(paste(short$edges$from, short$edges$to), c("tau b", "theta y", "b y"))
  expect_match(ir_dot(g), "n_tau -> n_b", fixed = TRUE)
})

test_that("plot(fit) draws the graph, and leaves the other pictures to the engine", {
  g <- jaba_graph(jaba_model({
    b ~ normal(0, 1, dim = 2)
    y ~ normal(b[i], 1) |> manifest()
  }), list(y = c(1, 2, 3), i = c(1L, 2L, 2L)))
  fit <- structure(list(), class = c("jaba_graph_fit", "with_plot"), jaba_graph = g, jaba_method = list(name = "own"))
  registerS3method("plot", "with_plot", function(x, type = "coef", ...) paste("engine", type), envir = asNamespace("jaba.graph"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_setequal(plot(fit)$nodes$id, c("b", "y"))
  expect_identical(plot(fit, "trace"), "engine trace")
  expect_identical(plot(fit, type = "coef"), "engine coef")
  class(fit)[2L] <- "without_plot"
  expect_error(plot(fit, "coef"), "use confint(fit)", fixed = TRUE)
})
