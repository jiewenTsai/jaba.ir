# The labels of connected blocks (ir_unit_labels()) agree with walking the graph pair by pair
compiled <- function(m, d) {
  tr <- dsl_translate(m, d)
  ir_compile(tr$code, c(utils::modifyList(d, tr$data), tr$constants))
}
# Connected blocks by walking the graph pair by pair (without functions of the package): returns the block of each latent
# element
blocks_by_hand <- function(ir, v) {
  n <- length(ir$row_decl)
  adj <- matrix(FALSE, n, n)
  lat <- seq_len(n) %in% ir$def[[v]]
  # Downward, pass only through latent rows and deterministic rows
  adj[cbind(ir$edges$from, ir$edges$to)] <- TRUE
  carries <- lat
  for (s in seq_len(n)) carries <- carries | (!ir$row_stoch & (colSums(adj[carries, , drop = FALSE]) > 0))
  adj[!carries, ] <- FALSE
  adj <- adj | t(adj)
  diag(adj) <- TRUE
  for (s in 1:12) adj <- (adj %*% adj) > 0
  unique(adj)[, ir$def[[v]], drop = FALSE]
}

test_that("the labels are the connected blocks of the latent elements", {
  set.seed(1)
  p1 <- c(1L, 2L, 3L, 4L)
  p2 <- c(2L, 3L, 4L, 5L)
  d <- list(p1 = p1, p2 = p2, item = c(1L, 1L, 2L, 2L), y = c(0L, 1L, 1L, 0L), z = rnorm(5))
  rasch <- jaba_model({
    b ~ normal(0, 1, dim = 2)
    theta ~ normal(0, 1, dim = 5) |> quadrature(n_points = 5)
    y ~ bernoulli(logit = theta[p1] - b[item]) |> manifest()
  })
  dyad <- jaba_model({
    b0 ~ normal(0, 1)
    theta ~ normal(0, 1, dim = 5) |> quadrature(n_points = 5)
    y ~ bernoulli(logit = b0 + theta[p1] - theta[p2]) |> manifest()
  })
  chain <- jaba_model({
    rho ~ uniform(-1, 1)
    x ~ ar1(rho, 1, dim = 5) |> quadrature(n_points = 5)
    z ~ normal(x, 1) |> manifest()
  })
  # The same through a deterministic node and through a sum
  via <- jaba_model({
    b0 ~ normal(0, 1)
    theta ~ normal(0, 1, dim = 5) |> quadrature(n_points = 5)
    gap <- theta[p1] - theta[p2]
    y ~ bernoulli(logit = b0 + gap) |> manifest()
  })
  all_of <- jaba_model({
    theta ~ normal(0, 1, dim = 5) |> quadrature(n_points = 5)
    y ~ bernoulli(logit = sum(theta)) |> manifest()
  })
  n_blocks <- function(ir, v) {
    hand <- nrow(blocks_by_hand(ir, v)[rowSums(blocks_by_hand(ir, v)) > 0, , drop = FALSE])
    expect_identical(ir_unit_labels(ir, v)$n_unit, hand)
    hand
  }
  expect_identical(n_blocks(compiled(rasch, d), "theta"), 5L)
  for (m in list(dyad, via, all_of)) expect_lt(n_blocks(compiled(m, d), "theta"), 5L)
  expect_identical(n_blocks(compiled(chain, d), "x"), 1L)
  # A deterministic node defined piecewise: it cannot be seen at the level of declarations, every row must be looked at
  code <- function(k2) bquote({
    for (i in 1:4) th[i] ~ dnorm(0, 1)
    e[1] <- th[1]
    e[2] <- th[2] + .(k2)
    for (k in 3:4) e[k] <- th[k]
    for (r in 1:8) y[r] ~ dnorm(e[p[r]], 1)
  })
  k <- function(code) n_blocks(ir_compile(code, list(p = rep(1:4, 2), y = numeric(8))), "th")
  expect_identical(k(code(0)), 4L)
  expect_identical(k(code(quote(th[1]))), 3L)
})

test_that("a model with long or deep expressions can be drawn", {
  d <- c(stats::setNames(lapply(1:400, \(k) rnorm(3)), paste0("covariate_number_", 1:400)), list(y = rnorm(3)))
  long <- str2lang(paste0("b * (", paste(names(d)[1:400], collapse = " + "), ")"))
  m <- eval(substitute(jaba_model({
    b ~ normal(0, 1)
    y ~ normal(L, 1) |> manifest()
  }), list(L = long)))
  expect_setequal(ir_graph_data(jaba_graph(m, d))$nodes$id, c("b", "y"))
  st <- c("b ~ normal(0, 1)", "e0 <- b * x", sprintf("e%d <- sin(e%d) * e%d", 1:16, 0:15, 0:15), "y ~ normal(e16, 1) |> manifest()")
  deep <- jaba_graph(eval(parse(text = paste0("jaba_model({", paste(st, collapse = "\n"), "})"))), list(x = 1:3 / 3, y = rnorm(3)))
  gd <- ir_graph_data(deep, show_determ = FALSE)
  expect_identical(c(gd$edges$from, gd$edges$to), c("b", "y"))
})

test_that("all engines get one set of names: the order of the model, and labels of the data", {
  d <- list(y = rep(0:1, 6), item = factor(rep(c("read", "add"), 6), levels = c("read", "add")), person = rep(1:6, each = 2), N = 6)
  g <- jaba_graph(jaba_model({
    s ~ half_normal(1)
    L ~ normal(0, 1, dim = c(2, 3))
    b ~ normal(0, s, dim = 2)
    theta ~ normal(0, 1, dim = c(N, 3)) |> latent()
    y ~ bernoulli(logit = L[item, 1] * theta[person, 1] - b[item]) |> manifest()
  }), d)
  got <- graph_name_elements(g, c("b[1]", "b[2]", sprintf("L[%d, %d]", rep(1:2, 3), rep(1:3, each = 2)), "s"))
  expect_identical(got$name, c("s", "L[read,1]", "L[add,1]", "L[read,2]", "L[add,2]", "L[read,3]", "L[add,3]", "b[read]", "b[add]"))
  expect_identical(got$at, c(9L, 3:8, 1:2))
})
