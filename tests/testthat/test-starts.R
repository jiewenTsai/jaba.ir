test_that("starts_text() counts the starts at the highest value", {
  s <- data.frame(value = c(-10, -12, -10.001, -9, NA), converged = c(TRUE, TRUE, TRUE, FALSE, FALSE), kept = c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(starts_text(s), "the highest value was reached by 2 of 5 starts; 2 did not converge, and ended higher")
  expect_null(starts_text(s[1, ]))
  expect_null(starts_text(NULL))
  expect_silent(starts_report(s))
  s$value[3] <- -11
  expect_message(starts_report(s), "Only 1 of 5 starts")
})
