# A stand-in for the engine: returns fixed numbers; only the rules are checked
rd <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120)), as.list(expand.grid(person = 1:30, item = 1:4)))
rm1 <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
})
rm2 <- jaba_model({
  a ~ lognormal(0, .5, dim = J)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * theta[person] - b[item]) |> manifest()
})
res <- function(g, name, ...) graph_fit_result(structure(list(), class = "fake_fit"), g, graph_method(name, ...))
registerS3method("vcov", "fake_fit", function(object, ...) diag(2))
registerS3method("logLik", "fake_fit", function(object, ...) structure(-60, df = length(graph_with(attr(object, "jaba_graph"), "integrate_out")) + length(attr(object, "jaba_graph")$nodes), class = "logLik"))
says <- function(e) tryCatch({ suppressMessages(e); "" }, error = conditionMessage)
g <- jaba_graph(rm1, rd)
m <- g |> integrate_out(theta)

test_that("a fit with everything in place gives its results", {
  f <- res(m, "ecm", "ml")
  expect_identical(logLik(f), structure(-60, df = 4L, class = "logLik", nobs = 30L))
  expect_identical(vcov(f), diag(2))
  expect_identical(suppressMessages(AIC(f)), 128)
  expect_message(b <- BIC(f), "BIC uses n = 30 (person)", fixed = TRUE)
  expect_equal(b, 120 + 4 * log(30))
  expect_error(anova(f), "two or more fits", fixed = TRUE)
  expect_message(AIC(res(m, "ecm", "map")), "does not include the priors")
  expect_identical(vcov(res(g, "gibbs")), diag(2))
})

test_that("no likelihood without a maximum, or after a cut", {
  expect_match(says(logLik(res(g, "gibbs"))), "logLik() needs a maximum, and gibbs() does not give one", fixed = TRUE)
  expect_match(says(logLik(res(m, "gibbs"))), "Run: logLik(fit(g |> integrate_out(theta), ecm(objective = \"ml\")))", fixed = TRUE)
  expect_match(says(AIC(res(g |> cut_from(theta, y), "gibbs"))), "`theta` was drawn without `y`", fixed = TRUE)
  expect_match(says(anova(res(m, "ecm", "map"))), "Run: anova(fit(g |> integrate_out(theta), ecm(objective = \"ml\")))", fixed = TRUE)
})

test_that("no likelihood and no standard errors when values of single persons were maximised", {
  j <- res(g |> profile_out(theta, b), "ecm", "map")
  for (f in list(logLik, AIC, BIC, vcov)) expect_match(says(f(j)), "`b` (index item) and `theta` (index person) were both maximised", fixed = TRUE)
  # b integrated out, a maximised: the same column, and the graph cannot tell them apart
  h <- res(jaba_graph(rm2, rd) |> integrate_out(theta, b), "ecm", "ml")
  expect_match(says(vcov(h)), "cannot tell whether `a` has enough data per value: `b` has the same index", fixed = TRUE)
  expect_match(says(vcov(h)), "Run: vcov(fit(g, gibbs()))", fixed = TRUE)
  expect_match(says(logLik(h)), "integrate_out(theta), ecm(objective = \"ml\")", fixed = TRUE)
})

test_that("fits with different targets or data are not compared", {
  f <- res(m, "ecm", "ml")
  m2 <- jaba_graph(rm2, rd) |> integrate_out(theta)
  f2 <- res(m2, "ecm", "ml")
  expect_identical(suppressMessages(AIC(f, f2)), data.frame(df = c(4, 5), AIC = c(128, 130), row.names = c("f", "f2")))
  expect_equal(anova(f, f2)$Chisq, c(NA, 0))
  expect_match(says(AIC(f, res(m2, "ecm", "map"))), "objective = \"ml\" and the other \"map\"", fixed = TRUE)
  expect_match(says(AIC(f, res(g |> integrate_out(b), "ecm", "ml"))), "was maximised in one fit and integrated out in the other", fixed = TRUE)
  held <- jaba_graph(jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(b0)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  }), c(rd, list(b0 = c(0, NA, NA, NA))))
  expect_match(says(AIC(f, res(held |> condition_out(theta), "ecm", "ml"))), "`theta` is conditioned out in only one", fixed = TRUE)
  expect_match(says(AIC(f, res(m2, "ecm", "ml", laplace()))), "The Laplace error changes AIC.", fixed = TRUE)
  d2 <- rd
  d2$y <- rev(rd$y)
  expect_match(says(AIC(f, res(jaba_graph(rm1, d2) |> integrate_out(theta), "ecm", "ml"))), "use different data", fixed = TRUE)
  # Index columns: changing the numbering is allowed, changing the persons is not
  same <- \(d) says(check_comparison(f, res(jaba_graph(rm1, d) |> integrate_out(theta), "ecm", "ml"), "AIC()"))
  d2 <- rd
  d2$person <- max(rd$person) + 1 - rd$person
  expect_no_error(check_comparison(f, res(jaba_graph(rm1, d2) |> integrate_out(theta), "ecm", "ml"), "AIC()"))
  d2$person <- rev(sort(rd$person))
  expect_match(same(d2), "`person` is not the same in both", fixed = TRUE)
})
