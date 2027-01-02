gdata <- function(N = 30, J = 4) c(list(N = N, J = J, y = rep(0:1, length.out = N * J)), as.list(expand.grid(person = seq_len(N), item = seq_len(J))), list(rater = rep(1:3, length.out = N * J), R = 3))
rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
raters <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sr ~ half_normal(1)
  r ~ normal(0, sr, dim = R)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item] - r[rater]) |> manifest()
})
levels <- jaba_model({
  mb ~ normal(0, 3)
  b ~ normal(mb, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
ecm <- function(objective = "map", integral = NULL) graph_method("ecm", objective, integral)
says <- function(e) tryCatch({ e; "" }, error = conditionMessage)
# A stand-in for the engine: returns the model after the checks
registerS3method("fit_graph", "jaba_method_ecm", function(method, g) graph_marked_model(g, method$integral), envir = asNamespace("jaba.graph"))
registerS3method("fit_graph", "jaba_method_gibbs", function(method, g) graph_marked_model(g, method$integral), envir = asNamespace("jaba.graph"))

test_that("an action gives a new graph and leaves the old one as it was", {
  g <- jaba_graph(rasch, gdata())
  m <- g |> integrate_out(theta)
  expect_length(g$actions, 0L)
  expect_length(m$actions, 1L)
  expect_match(paste(capture.output(print(m)), collapse = "\n"), "theta ~ normal(0, 1)  [30 values, by person, integrated out]", fixed = TRUE)
  expect_false(any(grepl("integrated out", capture.output(print(g)))))
  d <- as.data.frame(m |> profile_out(b))
  expect_identical(d$treatment[match(c("b", "theta", "y"), d$node)], c("maximised", "integrated out", ""))
  expect_match(paste(capture.output(print(g |> cut_from(theta, y))), collapse = "\n"), "drawn without y", fixed = TRUE)
})

test_that("an action stops for a name it cannot use", {
  g <- jaba_graph(rasch, gdata())
  expect_error(integrate_out(g, thta), "no variable `thta`; it has b, theta", fixed = TRUE)
  expect_error(integrate_out(g, y), "`y` is observed", fixed = TRUE)
  expect_error(integrate_out(g, "theta"), "without quotes", fixed = TRUE)
  expect_error(integrate_out(g), "without quotes", fixed = TRUE)
  expect_error(g |> integrate_out(theta) |> profile_out(theta), "`theta` is already integrated out", fixed = TRUE)
  marked <- jaba_graph(jaba_model({
    theta ~ normal(0, 1, dim = 3) |> latent()
    y ~ normal(theta[i], 1) |> manifest()
  }), list(y = 1:3, i = 1:3))
  expect_error(marked |> integrate_out(theta),
    "`theta` is already integrated out by `|> latent()` in the model. Leave integrate_out(theta) out.", fixed = TRUE)
  expect_error(g |> cut_from(theta, b), "`b` is not an observed variable", fixed = TRUE)
  expect_error(g |> cut_from(theta), "write the variables and then the outcome", fixed = TRUE)
  expect_equal(vapply((g |> cut_from(theta, b, y))$actions, `[[`, "", "from"), c("y", "y"))
  expect_error(g |> profile_out(b) |> integrate_out(theta), "Run: g |> integrate_out(theta) |> profile_out(b)", fixed = TRUE)
})

test_that("fit() stops when the graph does not say how to treat a variable, and the printed lines run", {
  g <- jaba_graph(rasch, gdata())
  msg <- says(fit(g, ecm()))
  expect_match(msg, "does not say how to treat `b` (index item) and `theta` (index person)", fixed = TRUE)
  run <- sub(" *Run: ", "", grep("Run:", strsplit(msg, "\n")[[1]], value = TRUE))
  expect_length(run, 3L)
  for (code in run) expect_no_error(eval(parse(text = code)))
  g <- jaba_graph(raters, gdata()) |> integrate_out(theta)
  expect_match(says(fit(g, ecm())), "how to treat `r` (index rater)", fixed = TRUE)
  expect_no_match(says(fit(g, ecm())), "profile_out")
  expect_match(says(fit(g |> profile_out(r), ecm())), "`r` cannot be maximised together with its SD `sr`", fixed = TRUE)
  # For sampling, the treatment need not be stated
  expect_no_error(fit(jaba_graph(raters, gdata()), graph_method("gibbs")))
})

test_that("objective = \"ml\" stops when a maximised variable has no finite value", {
  g <- jaba_graph(rasch, gdata())
  expect_no_error(fit(g |> integrate_out(theta), ecm("ml")))
  expect_message(fit(g |> profile_out(b, theta), ecm()), "Maximised: `b` (index item), `theta` (index person)", fixed = TRUE)
  msg <- says(fit(g |> profile_out(b, theta), ecm("ml")))
  expect_match(msg, "`b` loses its distribution", fixed = TRUE)
  expect_match(msg, "integrate_out(theta), ecm(objective = \"ml\")", fixed = TRUE)
  h <- jaba_graph(levels, gdata()) |> integrate_out(theta)
  expect_match(says(fit(h |> profile_out(b), ecm("ml"))), "`mb` is no longer in the target, because `b` was maximised", fixed = TRUE)
  expect_no_error(fit(h |> integrate_out(b), ecm("ml")))
  expect_no_error(fit(h |> profile_out(b), ecm()))
})

test_that("each method says which actions it cannot use", {
  g <- jaba_graph(rasch, gdata())
  expect_match(says(fit(g |> profile_out(theta), graph_method("gibbs"))), "gibbs() cannot follow profile_out(theta)", fixed = TRUE)
  expect_match(says(fit(g |> cut_from(theta, y), ecm())), "only gibbs() can leave `y` out of the step for `theta`", fixed = TRUE)
  expect_match(says(fit(g |> integrate_out(theta), graph_method("nuts"))), "nuts() must also draw `theta`", fixed = TRUE)
  expect_error(fit(g, ecm(), 3), "the settings go inside the method", fixed = TRUE)
  expect_error(fit(g), "give a method", fixed = TRUE)
})

test_that("a variable that no data read is a prediction", {
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
    ynew ~ normal(theta, 1, dim = N)
  })
  expect_match(says(fit(jaba_graph(m, gdata()) |> integrate_out(theta), ecm())), "`ynew` is a prediction", fixed = TRUE)
})

test_that("the integration methods reach the model", {
  g <- jaba_graph(rasch, gdata()) |> integrate_out(theta)
  expect_identical(fit(g, ecm(integral = quadrature(21)))$inference$theta[c("name", "args")], list(name = "quadrature", args = list(n_points = 21L)))
  expect_identical(fit(g, ecm(integral = list(theta = laplace())))$inference$theta$name, "laplace")
  expect_error(fit(g, ecm(integral = list(b = laplace()))), "`integral` names `b`, which is not integrated out", fixed = TRUE)
  expect_error(quadrature(2.5), "one whole number", fixed = TRUE)
  # In the model grid() has no number, because no engine reads it there
  expect_error(jaba_graph(jaba_model({
    theta ~ normal(0, 1, dim = N) |> grid(n_points = 3)
    y ~ bernoulli(logit = theta[person]) |> manifest()
  }), gdata()), "grid() takes no arguments", fixed = TRUE)
  expect_identical(format(quadrature(41)), "quadrature(41)")
  expect_identical(format(laplace()), "laplace()")
})

test_that("NUTS needs discrete variables to be summed", {
  m <- jaba_model({
    p ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(c(.5, .5), dim = N)
    y ~ bernoulli(p[item, z[person]]) |> manifest()
  })
  g <- jaba_graph(m, gdata())
  expect_match(says(fit(g, graph_method("nuts"))), "nuts() cannot draw `z`, because it is discrete.\n  Run: fit(g |> integrate_out(z), nuts())", fixed = TRUE)
})

test_that("a method without a number of nodes leaves it to the engine", {
  expect_identical(unname(jaba.graph:::graph_mark(quadrature())), list("quadrature"))
  expect_identical(unname(jaba.graph:::graph_mark(grid())), list("grid"))
  expect_identical(jaba.graph:::graph_mark(quadrature(21)), list("quadrature", n_points = 21L))
  expect_identical(unname(jaba.graph:::graph_mark(grid(3))), list("grid"))
})

test_that("a model without latent variables is fitted by the line that the message prints", {
  m <- jaba_model({
    a ~ normal(0, 5, dim = TT)
    c ~ normal(0, 1, dim = TT)
    s ~ half_normal(2, dim = TT)
    y ~ normal(a[t] + c[t] * (x - a[t]), s[t]) |> manifest()
  })
  g <- jaba_graph(m, list(y = rnorm(40), x = rnorm(40), t = rep(1:4, 10), TT = 4))
  msg <- says(fit(g, ecm("ml")))
  run <- sub(" *Run: ", "", grep("profile_out", strsplit(msg, "\n")[[1]], value = TRUE))
  expect_length(run, 1L)
  expect_no_error(suppressMessages(eval(parse(text = run))))
  expect_identical(graph_scale_of(g, "a"), character())
  # A result that no line reads says nothing about the treatment
  m <- jaba_model({
    l ~ normal(1, 1, dim = J)
    s ~ half_normal(1, dim = J)
    sl ~ half_normal(1)
    theta ~ normal(0, sl, dim = N) |> latent()
    rel <- l^2 * sl^2 / (l^2 * sl^2 + s^2)
    y ~ normal(l[item] * theta[person], s[item]) |> manifest()
  })
  g <- jaba_graph(m, list(y = rnorm(20), person = rep(1:10, 2), item = rep(1:2, each = 10), N = 10, J = 2))
  expect_false("s" %in% graph_undeclared(g)$node)
})
