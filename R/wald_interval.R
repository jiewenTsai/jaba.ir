#' Wald intervals that stay in the range of each element
#'
#' For the packages of the engines: the interval of an estimate at one point, from its standard error. An element with one bound
#' gets it on the log scale, one with two bounds on the logit scale, and the limits are transformed back.
#'
#' @param x Estimates.
#' @param se Their standard errors. An element with 0, such as a fixed one, keeps its value.
#' @param limits A matrix with the lower and the upper end of the range of each element; `-Inf` and `Inf` for none.
#' @param level Level of the intervals.
#' @return A matrix with one row per element: lower and upper limit.
#' @keywords internal
#' @export
wald_interval <- function(x, se, limits, level = 0.95) {
  x <- as.numeric(x)
  se <- as.numeric(se)
  z <- stats::qnorm(0.5 + level / 2)
  lo <- limits[, 1]
  hi <- limits[, 2]
  side <- function(sign) {
    out <- x + sign * z * se
    k <- which(is.finite(lo) & !is.finite(hi))
    out[k] <- lo[k] + (x - lo)[k] * exp(sign * z * (se / (x - lo))[k])
    k <- which(!is.finite(lo) & is.finite(hi))
    out[k] <- hi[k] - (hi - x)[k] * exp(-sign * z * (se / (hi - x))[k])
    k <- which(is.finite(lo) & is.finite(hi))
    w <- hi - lo
    out[k] <- (lo + w * stats::plogis(stats::qlogis((x - lo) / w) + sign * z * se * w / ((x - lo) * (hi - x))))[k]
    k <- which(se == 0)  # at a bound the lines above divide by 0
    out[k] <- x[k]
    out
  }
  unname(cbind(side(-1), side(1)))
}
