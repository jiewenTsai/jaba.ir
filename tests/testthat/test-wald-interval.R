test_that("wald_interval() stays in the range, and an element with sd 0 keeps its value", {
  z <- stats::qnorm(0.975)
  lim <- rbind(c(-Inf, Inf), c(0, Inf), c(0, 1), c(-Inf, 2), c(0, Inf), c(-1, 1), c(0, 1))
  x <- c(0.5, 0.2, 0.9, 1.5, 0, 1, 0)
  se <- c(0.1, 0.3, 0.2, 0.4, 0, 0, 0)
  ci <- wald_interval(x, se, lim)
  expect_equal(ci[1, ], 0.5 + c(-1, 1) * z * 0.1)
  expect_equal(ci[2, ], 0.2 * exp(c(-1, 1) * z * 0.3 / 0.2))
  expect_equal(ci[3, ], plogis(qlogis(0.9) + c(-1, 1) * z * 0.2 / 0.09))
  expect_equal(ci[4, ], 2 - 0.5 * exp(c(1, -1) * z * 0.4 / 0.5))
  expect_identical(ci[5:7, ], cbind(x[5:7], x[5:7]))  # held at the end of the range
  expect_lt(diff(wald_interval(0.5, 0.1, lim[1, , drop = FALSE], level = 0.5)[1, ]), 2 * z * 0.1)
})

test_that("fit_scores() without quotes says what to write", {
  f <- structure(list(graph = list(nodes = list(theta = 1))), class = "jaba_graph_fit")
  local_mocked_bindings(graph_of = function(f) f$graph, .package = "jaba.graph")
  theta <- rnorm(3)
  for (v in list(theta, "thta", c("theta", "b"))) expect_error(fit_scores(f, v), "in quotes, such as \"theta\"", fixed = TRUE)
  expect_error(fit_scores(f), "in quotes")
  expect_null(fit_scores(f, "theta"))
})
