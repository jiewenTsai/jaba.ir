# The report on the chains of a sampler, starting values from a fit, and the stops of loo() and waic()

skip_if_not_installed("posterior")
chain <- rep(1:4, each = 500)
ar <- function(rho, n = 500) as.numeric(stats::filter(rnorm(n, 0, sqrt(1 - rho^2)), rho, "recursive", init = rnorm(1)))
columns <- function(...) cbind(...)

cd <- list(N = 30, J = 4, y = rep(0:1, length.out = 120), person = rep(1:30, 4), item = rep(1:4, each = 30))
cm <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
cg <- jaba_graph(cm, cd)
fake <- function(g, name, ...) graph_fit_result(structure(list(...), class = "chain_fit"), g, graph_method(name))
registerS3method("fit_values", "chain_fit", \(f, n = 1) lapply(seq_len(n), \(i) list(b = rnorm(4), theta = rep(0, 30))), envir = asNamespace("jaba.graph"))
registerS3method("summary", "chain_fit", \(object, pars = NULL, ...) {
  par <- c(sprintf("b[%d]", 1:4), sprintf("theta[%d]", 1:30))
  if (!is.null(pars)) par <- grep(pars, par, value = TRUE)
  fit_table(data.frame(par = par, estimate = 0, sd = 1, lower = -2, upper = 2), header = "A header")
}, envir = asNamespace("base"))

test_that("chains in two places: the message names the chains and a line that runs", {
  set.seed(1)
  x <- columns(a = rnorm(2000), `lam[5]` = rnorm(2000, c(1.12, 1.12, 1.12, -3.74)[chain], 0.05), k = 1)
  r <- chains_report(x, chain, "gibbs", cg)
  expect_identical(r$element, "lam[5]")
  expect_identical(r$places$place, c(1L, 1L, 1L, 2L))
  expect_match(r$text, "`lam[5]` is about 1.12 in chains 1, 2, 3 and -3.74 in chain 4. More draws do not help", fixed = TRUE)
  # the graph does not say what belongs to the persons: both ways are given; with a mark there is one
  expect_match(r$text, "f <- fit(g |> integrate_out(b), ecm()) or f <- fit(g |> integrate_out(theta), ecm()); fit(g, gibbs(init = f))", fixed = TRUE)
  marked <- jaba_graph(jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), cd)
  expect_match(chains_report(x, chain, "gibbs", marked)$text, "from a maximum: f <- fit(g, ecm()); fit(g, gibbs(init = f))", fixed = TRUE)
  expect_no_match(r$text, "longer|near a fit")
  # three places
  x[, 2] <- rnorm(2000, c(1, 5, 1, 9)[chain], 0.05)
  r <- chains_report(x, chain, "nuts", cg, near = TRUE)
  expect_match(r$text, "in chains 1, 3; .* in chain 2 and .* in chain 4.*none of them")
  # R-hat has just shown other solutions, so the line about a start near a fit is left out
  expect_no_match(r$text, "near a fit")
})

test_that("a continuous element that did not move has not found a place; a class can stand still", {
  set.seed(1)
  x <- columns(`b[1]` = c(rep(0, 500), rep(1, 500), rnorm(1000, 2, 0.1)))
  r <- chains_report(x, chain, "gibbs", cg)
  expect_null(r$places)
  expect_identical(r$element, "b[1]")
  expect_match(r$text, "`b[1]` did not move in chains 1, 2: every draw there has the same value", fixed = TRUE)
  expect_match(r$text, "f$accept", fixed = TRUE)
  expect_no_match(r$text, "different places|from a maximum")
  classes <- jaba_graph(jaba_model({
    p ~ beta(1, 1, dim = 2)
    z ~ categorical(c(0.5, 0.5), dim = 30)
    y ~ bernoulli(p = p[z[person]]) |> manifest()
  }), cd)
  r <- chains_report(columns(`z[1]` = rep(c(1, 1, 1, 2), each = 500)), chain, "gibbs", classes)
  expect_identical(r$places$place, c(1L, 1L, 1L, 2L))
})

test_that("slow chains get the advice to run longer, and good chains none", {
  set.seed(1)
  slow <- columns(a = unlist(lapply(1:4, \(i) ar(0.999))))
  r <- chains_report(slow, chain, "nuts", cg)
  expect_null(r$places)
  expect_match(r$text, "nuts(): the chains do not agree: R-hat of `a` is", fixed = TRUE)
  expect_match(r$text, "longer `warmup` and more `draws`", fixed = TRUE)
  # an empty gap, and chains that still move: no place has been found yet
  moves <- columns(a = rnorm(2000, c(0, 0, 0, 20)[chain] + 5 * rep(seq(0, 1, length.out = 500), 4)))
  expect_null(chains_report(moves, chain, "nuts", cg)$places)
  expect_null(chains_report(columns(a = c(1, 1.1, 5, 5.1)), c(1, 1, 2, 2), "nuts", cg, rhat = 3)$places)
  same <- columns(a = rnorm(2000), k = 1)
  expect_null(chains_report(same, chain, "gibbs", cg))
  expect_null(chains_report(same[, "k", drop = FALSE], chain, "gibbs", cg))
  expect_match(chains_report(slow, chain, "nuts", cg, near = TRUE)$text, "more `draws`.*The chains started near a fit")
  expect_match(chains_report(same, chain, "gibbs", cg, near = TRUE)$text, "^gibbs\\(\\): The chains started near a fit")
  # one chain
  expect_null(chains_report(same, NULL, "gibbs", cg))
  one <- chains_report(columns(a = 1:500 / 100 + rnorm(500)), NULL, "gibbs", cg)
  expect_match(one$text, "the two halves of the chain do not agree")
  expect_null(one$places)
})

test_that("start_from_fit(): one list for each chain, without what was integrated out, and only for the same model and data", {
  f <- fake(cg |> integrate_out(theta), "ecm")
  set.seed(9)
  before <- .Random.seed
  a <- start_from_fit(f, cg, 3, seed = 1)
  expect_identical(.Random.seed, before)
  expect_identical(a, start_from_fit(f, cg, 3, seed = 1))
  expect_length(a, 3L)
  expect_identical(unique(lapply(a, names)), list("b"))
  expect_named(start_from_fit(fake(cg, "gibbs"), cg, 1)[[1L]], c("b", "theta"))
  other <- jaba_graph(cm, replace(cd, "y", list(1 - cd$y)))
  expect_error(start_from_fit(f, other, 2), "cannot be used as `init`: its data are different (`y`)", fixed = TRUE)
  m2 <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  expect_error(start_from_fit(f, jaba_graph(m2, cd), 2), "it is from another model", fixed = TRUE)
})

test_that("summary() lists what coef() lists, and names the rest", {
  s <- summary(fake(cg |> integrate_out(theta), "nuts"))
  expect_identical(s$par, sprintf("b[%d]", 1:4))
  expect_s3_class(s, "jaba_fit_table")
  expect_output(print(s), "A header.*`theta` \\(30 values\\) is not listed: predict\\(f, type = \"theta\"\\), or summary\\(f, pars = \"theta\"\\)")
  expect_identical(nrow(summary(fake(cg |> integrate_out(theta), "nuts"), pars = "theta")), 30L)
  # after a sampler the engine is asked for the listed columns only
  asked <- NULL
  registerS3method("summary", "asked_fit", \(object, pars = NULL, ...) {
    asked <<- pars
    data.frame(par = pars)
  }, envir = asNamespace("base"))
  f <- graph_fit_result(structure(list(draws = matrix(0, 2, 2, dimnames = list(NULL, c("b[1]", "theta[1]")))), class = "asked_fit"),
    cg |> integrate_out(theta), graph_method("nuts"))
  expect_match(attr(summary(f), "note"), "`theta` (1 value)", fixed = TRUE)
  expect_identical(asked, "b[1]")
  # a parameter with many elements is a parameter
  expect_identical(nrow(summary(fake(cg, "nuts"))), 34L)
  expect_null(attr(summary(fake(cg, "nuts")), "note"))
})

test_that("loo() and waic() need draws of the posterior, and jaba.rcpp", {
  skip_if_not_installed("loo")
  g <- cg |> integrate_out(theta)
  expect_error(loo::loo(fake(g, "variational")),
    "loo() and waic() are not available after variational().\n  Run: loo::loo(fit(g |> integrate_out(theta), gibbs()))", fixed = TRUE)
  expect_error(loo::waic(fake(g, "ecm")), "Run: loo::waic(fit(g |> integrate_out(theta), gibbs()))", fixed = TRUE)
  local_mocked_bindings(requireNamespace = function(...) FALSE, .package = "base")
  expect_error(need_draws(fake(g, "nuts"), "loo()"), "loo() after nuts() needs the package jaba.rcpp, which is not installed", fixed = TRUE)
})

test_that("no function of the package is defined in two files", {
  # The file that is loaded later would replace the other without a word. An installed package has no R/ folder
  files <- list.files(test_path("..", "..", "R"), "[.]R$", full.names = TRUE)
  skip_if(length(files) == 0L, "the sources are not here")
  names <- unlist(lapply(files, \(f) {
    e <- Filter(\(x) is.call(x) && identical(x[[1L]], as.name("<-")) && is.name(x[[2L]]), as.list(parse(f, keep.source = FALSE)))
    unique(vapply(e, \(x) as.character(x[[2L]]), ""))
  }))
  expect_identical(names[duplicated(names)], character())
})
