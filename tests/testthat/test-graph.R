# The two trees of a graph, its table, and the unknowns whose treatment is not declared yet

full <- function(N = 20, J = 6, ...) {
  g <- expand.grid(person = seq_len(N), item = seq_len(J))
  c(list(N = N, J = J, y = rep(0:1, length.out = N * J)), g, list(...))
}
rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("the short tree shows every statement as written", {
  g <- jaba_graph(rasch, full())
  expect_equal(graph_tree(g, width = 100), c(
    "y ~ bernoulli(logit = theta[person] - b[item])  [120 values, observed]",
    "\u251c\u2500 theta ~ normal(0, 1)  [20 values, by person, integrated out]",
    "\u2514\u2500 b ~ normal(0, 3)  [6 values, by item]"))
  expect_output(expect_invisible(print(g)), "integrated out", fixed = TRUE)
})

test_that("the long tree has one branch per operation", {
  tree <- graph_tree(jaba_graph(rasch, full()), operations = TRUE)
  expect_true(all(c("y ~ bernoulli  [120 values, observed]", "\u2514\u2500 logit = -", "   \u251c\u2500 theta[person]") %in% tree))
  expect_true(any(grepl("theta ~ normal  [20 values, by person, integrated out]", tree, fixed = TRUE)))
})

test_that("one tree per observed variable, and a node is written out once", {
  m <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    b ~ normal(0, 1, dim = J)
    al <- exp(b)
    y ~ bernoulli(logit = theta[person] - al[item], observed = TRUE)
    v ~ normal(theta[person], 1, observed = TRUE)
  })
  tree <- graph_tree(jaba_graph(m, full(v = rep(0, 120))), width = 100)
  expect_equal(sum(!grepl("^[ \u2502\u251c\u2514]", tree)), 2L)
  expect_equal(sum(grepl("theta ~", tree, fixed = TRUE)), 1L)
  expect_true("\u2514\u2500 theta  (see above)" %in% tree)
  expect_true("   \u2514\u2500 b ~ normal(0, 1)  [6 values, by item]" %in% tree)
})

test_that("a variable used as an index is a branch, and long formulas are not cut", {
  m <- jaba_model({
    w ~ dirichlet(c(1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    b ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item, z[person]], observed = TRUE)
  })
  g <- jaba_graph(m, full())
  expect_true(any(grepl("z ~ categorical(w)", graph_tree(g), fixed = TRUE)))
  narrow <- graph_tree(g, width = 40)
  expect_true(all(nchar(narrow) <= 60))
  expect_match(gsub("[ \u2502]+", " ", paste(narrow, collapse = " ")), "theta[person] - b[item, z[person]]", fixed = TRUE)
  d <- as.data.frame(g)
  expect_equal(d$index[d$node == "y"], "person, item")
  expect_equal(d$reads[d$node == "y"], "theta, b, z")
  expect_equal(d$values[d$node == "b"], 12L)
  expect_equal(d$node[d$treatment == "integrated out"], c("z", "theta"))
})

test_that("missing answers are counted, mistakes stop", {
  d <- full()
  d$y <- as.numeric(d$y)
  d$y[1:3] <- NA
  m <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    y ~ normal(theta[person], 1, observed = TRUE)
  })
  expect_match(graph_tree(jaba_graph(m, d))[1L], "[120 values, 117 observed]", fixed = TRUE)
  typo <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    y ~ normal(theta[persn], 1, observed = TRUE)
  })
  expect_error(jaba_graph(typo, d), "persn")
  expect_error(jaba_graph(1, d), "jaba_model")
  expect_error(jaba_graph(m, list(1)), "names")
})

# Which unknowns to list: only look at the structure and the names of the index columns
listed <- function(model, data, done = character()) graph_undeclared(jaba_graph(model, data), done)$node

test_that("nothing declared yet: every variable that is read by an index column", {
  expect_equal(listed(rasch, full()), c("b", "theta"))
  expect_equal(listed(rasch, full(), "theta"), character())
  reg <- jaba_model({
    beta ~ normal(0, 5, dim = 2)
    s ~ half_normal(1)
    y ~ normal(beta[1] + beta[2] * x, s, observed = TRUE)
  })
  expect_equal(listed(reg, list(y = rnorm(5), x = 1:5)), character())
})

test_that("an unknown scale counts, inside or outside the prior", {
  d <- full(rater = rep(1:5, length.out = 120), R = 5)
  inside <- jaba_model({
    b ~ normal(0, 2, dim = J)
    sr ~ half_normal(1)
    r ~ normal(0, sr, dim = R)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item] - r[rater], observed = TRUE)
  })
  outside <- jaba_model({
    b ~ normal(0, 2, dim = J)
    sr ~ half_normal(1)
    r ~ normal(0, 1, dim = R)
    rr <- sr * r
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item] - rr[rater], observed = TRUE)
  })
  with_slope <- jaba_model({
    a ~ lognormal(0, .5, dim = J)
    b ~ normal(0, 2, dim = J)
    sr ~ half_normal(1)
    r ~ normal(0, 1, dim = R)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - sr * r[rater]) - b[item], observed = TRUE)
  })
  for (m in list(inside, outside, with_slope)) expect_equal(listed(m, d, "theta"), "r")
  # The 1PL with one parameter: a is the unit of theta, not the scale of b
  one <- jaba_model({
    a ~ lognormal(0, .5)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a * (theta[person] - b[item]), observed = TRUE)
  })
  expect_equal(listed(one, d, "theta"), character())
})

test_that("variables of the same person, and discrete ones", {
  d <- full(testlet = rep(1:2, each = 60), K = 2)
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    u ~ normal(0, 1, dim = c(N, K))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] + u[person, testlet] - b[item], observed = TRUE)
  })
  expect_equal(listed(m, d, "theta"), "u")
  expect_equal(listed(m, d, c("theta", "u")), character())
  mix <- jaba_model({
    w ~ dirichlet(c(1, 1))
    z ~ categorical(w, dim = N)
    b ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item, z[person]], observed = TRUE)
  })
  expect_equal(listed(mix, d, "theta"), "z")
  expect_equal(listed(mix, d, "z"), "theta")
  # A variable one level up that is read as a whole by the prior of each person also belongs to that person
  higher <- jaba_model({
    cut ~ normal(0, 1, dim = K)
    g ~ normal(0, 1, dim = N)
    al ~ normal(g, 1, dim = N)
    y ~ bernoulli(logit = al[person] - cut[testlet], observed = TRUE)
  })
  expect_equal(listed(higher, d, "al"), "g")
})

test_that("plates, factors and groups come from the index columns", {
  d <- full(r1 = rep(1:3, 40), r2 = rep(c(2, 3, 1), 40), R = 3, time = rep(0:1, 60))
  set.seed(1)
  shuffle <- sample(120)
  for (v in c("y", "person", "item", "r1", "r2", "time")) d[[v]] <- d[[v]][shuffle]
  m <- jaba_model({
    a ~ lognormal(0, .5, dim = J)
    b ~ normal(0, 2, dim = J)
    r ~ normal(0, 1, dim = R)
    g1 ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N)
    eta <- a[item] * theta[person] - b[item]
    y ~ bernoulli(logit = eta - (r[r1] + r[r2]) / 2 + g1 * time, observed = TRUE)
  })
  g <- jaba_graph(m, d)
  expect_equal(ir_groups(6L, c(1, 3, 6), c(2, 4, 3)), c(1L, 1L, 3L, 3L, 5L, 3L))
})

