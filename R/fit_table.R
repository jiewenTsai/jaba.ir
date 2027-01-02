# The table that summary() of a fit gives. Every engine starts it with the same five columns.

fit_table_names <- c("par", "estimate", "sd", "lower", "upper")

#' The table of a fit
#'
#' `summary()` of a fit gives a data frame with one row per parameter. In every
#' engine (`ecm()`, `gibbs()`, `variational()`, `nuts()`) the first five columns
#' are `par`, `estimate`, `sd`, `lower` and `upper`: the name, the value that
#' `coef()` gives, the standard error or posterior standard deviation, and the
#' limits of the interval. After them come the columns of the engine. So the
#' tables of two fits can be put next to each other:
#' `rbind(summary(f1)[1:5], summary(f2)[1:5])`.
#'
#' When the index columns of the data have labels, as those of [jaba_data()] do, the table also has the column `label`: the item
#' or the person that `a[1]` stands for. It prints next to `par`, and is the last column of the data frame.
#'
#' `fit_table()` is for the authors of an engine: it checks the five columns and
#' gives the data frame the class that prints the header lines above the table.
#'
#' @param x A data frame whose first five columns are `par`, `estimate`, `sd`,
#'   `lower` and `upper`. For `print()`: a table from `summary()`.
#' @param header Lines to print above the table, for example the method and
#'   the log-likelihood.
#' @param digits Significant digits.
#' @param n Largest number of rows to print; `Inf` for all.
#' @param ... Not used.
#' @return A data frame of class `jaba_fit_table`; `print()` gives `x`, invisibly.
#' @examples
#' fit_table(data.frame(par = c("b[1]", "b[2]"), estimate = c(0.2, -1), sd = 0.1,
#'   lower = c(0, -1.2), upper = c(0.4, -0.8)), header = "An example")
#' @export
fit_table <- function(x, header = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!identical(utils::head(names(x), 5L), fit_table_names)) {
    stop(sprintf("fit_table(): the first five columns must be %s, in this order", paste(fit_table_names, collapse = ", ")), call. = FALSE)
  }
  rownames(x) <- NULL
  structure(x, class = c("jaba_fit_table", "data.frame"), header = header)
}

#' @rdname fit_table
#' @export
print.jaba_fit_table <- function(x, digits = 4L, n = Inf, ...) {
  if (!is.null(attr(x, "header"))) cat(attr(x, "header"), sep = "\n")
  shown <- seq_len(min(nrow(x), n))
  print.data.frame(x[shown, label_second(names(x)), drop = FALSE], digits = digits, row.names = FALSE)
  if (nrow(x) > length(shown)) cat(sprintf("... %d more rows, print(x, n = Inf) shows them\n", nrow(x) - length(shown)))
  if (!is.null(attr(x, "note"))) cat(attr(x, "note"), sep = "\n")
  invisible(x)
}

# The column of labels prints next to the names
label_second <- function(columns) order(columns != "par", columns != "label")
