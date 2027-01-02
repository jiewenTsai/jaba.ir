# fit_table(): the table that summary() of a fit gives in every engine

test_that("a fit table starts with par, estimate, sd, lower, upper, and prints its header above the rows", {
  x <- data.frame(par = sprintf("b[%d]", 1:3), estimate = c(0.2, -1, 0.5), sd = 0.1, lower = c(0, -1.2, 0.3), upper = c(0.4, -0.8, 0.7),
    rhat = 1)
  s <- fit_table(x, header = c("Summary of a fit", "  second line"))
  expect_s3_class(s, c("jaba_fit_table", "data.frame"), exact = TRUE)
  expect_identical(names(s)[1:5], c("par", "estimate", "sd", "lower", "upper"))
  expect_equal(s$estimate, x$estimate)
  out <- capture.output(print(s))
  expect_identical(out[1:2], c("Summary of a fit", "  second line"))
  expect_length(out, 6L)
  expect_output(print(s, n = 1), "... 2 more rows, print\\(x, n = Inf\\) shows them")
  # another order or another name stops, with the five names
  expect_error(fit_table(x[c(1, 3, 2, 4, 5)]), "the first five columns must be par, estimate, sd, lower, upper")
  expect_error(fit_table(data.frame(par = "a", mean = 1, sd = 1, lower = 0, upper = 2)), "the first five columns must be")
  # the first five columns of two tables bind
  both <- rbind(s[1:5], fit_table(x[1:5])[1:2, ])
  expect_equal(dim(both), c(5L, 5L))
  expect_identical(names(both), names(s)[1:5])
})
