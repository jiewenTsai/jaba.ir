\name{ir_logjoint}
\alias{ir_logjoint}
\title{Joint log density of a compiled model, row by row}
\usage{
ir_logjoint(ir, values, by = c("total", "row"))
}
\arguments{
\item{ir}{A model from \code{\link[=ir_compile]{ir_compile()}}.}

\item{values}{Named list with the values of the unknown variables, each in
the shape of the variable. Deterministic variables are computed; values
given for them are not used. Observed data come from the IR.}

\item{by}{\code{"total"} for one number, \code{"row"} for a data frame with one line
per \code{~} row.}
}
\value{
A number, or a data frame with the columns \code{node}, \code{kind} (\code{"prior"}
or \code{"lik"}), \code{dist} and \code{logdens}.
}
\description{
A slow and strict evaluation of the joint log density that a compiled model
describes. It reads the IR one row at a time, with its own table of
densities, and shares no code with the engines. Use it as the reference when
you test an engine: at the same parameter values the engine must give the
same number.
}
\details{
The density is on the natural scale of the parameters. No Jacobian of a
transformation is added, and nothing is integrated out. Every normalizing
constant is included, also the probability of the truncation interval
(\verb{lower =}, \verb{upper =}, \code{half_normal()}). \code{flat()} and \code{half_flat()} count as 0.
Values censored with \code{censor()} count as the probability of their interval.
Rows whose observed value is \code{NA} count as 0 when no other row reads that value.

The function covers the distributions of \code{dsl_dists}. It stops, with the
name of the row, when a value is missing, when an argument has the wrong
length or is not a number, and for a distribution or function that it does
not know (for example one declared in \code{options(jaba.ir.custom_dists = )},
whose density is known only to the engine).
}
\examples{
m <- jaba_model({
  b ~ normal(0, 2)
  s ~ half_normal(1)
  y ~ normal(b * x, s, observed = TRUE)
})
d <- list(x = c(-1, 0, 1), y = c(-0.8, 0.1, 1.3))
ir <- ir_compile(dsl_translate(m, d)$code, d)
ir_logjoint(ir, list(b = 1, s = 0.5))
ir_logjoint(ir, list(b = 1, s = 0.5), by = "row")
}
