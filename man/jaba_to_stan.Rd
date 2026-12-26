\name{jaba_to_stan}
\alias{jaba_to_stan}
\alias{jaba_to_pymc}
\alias{write_pymc_data}
\title{Translate a jaba model into Stan or PyMC code}
\usage{
jaba_to_stan(model, data, noncentered = TRUE, strict = getOption("jaba.ir.strict", TRUE))

jaba_to_pymc(model, data, noncentered = TRUE, data_file = "data.json",
  strict = getOption("jaba.ir.strict", TRUE))

write_pymc_data(data, path)
}
\arguments{
\item{model}{A model from \code{\link{jaba_model}()}.}
\item{data}{Named list of data and constants (dimensions, indices, observed values).}
\item{noncentered}{Logical; write latent variables marked \code{|> quadrature()}, \code{laplace()} or \code{latent()}
  with a \code{normal} or \code{multi_normal} distribution whose scale is a parameter in non-centered form
  (default \code{TRUE}; NUTS needs it on hierarchical funnels).}
\item{strict}{Logical; parse the model in strict mode, as \code{jaba_model()} does.}
\item{data_file}{Path of the JSON data file the PyMC script opens.}
\item{path}{File to write.}
}
\value{
\code{jaba_to_stan()} and \code{jaba_to_pymc()} return \code{list(code, data)}: \code{code} is one string (a Stan
program, or a Python script that builds a \code{pm.Model()} called \code{model}), and \code{data} is the data list it
reads, with integer types, the values and free positions of \code{|> fix()}, and the state table of an enumerated
Bernoulli vector added. Pass the Stan data to \code{cmdstanr}'s \code{$sample(data = )}; write the PyMC data with
\code{write_pymc_data()}, which drops columns with missing values (the raw \code{fix()} masks) and returns \code{path}
invisibly. \code{write_pymc_data()} needs the \pkg{jsonlite} package.
}
\description{
The statements are translated as written (vectorized), not from the expanded graph. Latent variables become ordinary
parameters, so Stan and PyMC sample them with the rest (full Bayes). Two vector indices \code{x[a, b]} pair up row by
row, as in the model language. In PyMC, data used as an index is shifted to start at 0, and ordinal and categorical
outcomes too. Variables under \code{|> enumerate()} (categorical, Bernoulli, or \code{markov()} for latent transition
and hidden Markov models; several independent ones allowed, at most 64 joint states) are summed out exactly per unit;
the observation level may be normal, Bernoulli or Poisson. \code{|> fix()} and \code{|> tie()} (1D or 2D),
\code{mixture()}, \code{wishart()}, \code{inv_wishart()}, \code{random_walk()} and \code{flat()} are translated.

The elements held by \code{|> fix()} are not data for the parameters of their prior; with \code{fix(as_data = TRUE)}
they are (\code{<name>_fixed} in the code). See \code{\link{jaba_model}()}. \code{fix()} or \code{tie()} stops together with
\code{ordered()} or on \code{multi_normal()}, \code{dirichlet()} and the matrix distributions.

\code{lower} and \code{upper} truncate the distribution, for parameters and for observed variables. When the probability of
the interval depends on a parameter, Stan gets it as \code{T[lower, upper]}, one element at a time, and PyMC as
\code{pm.Truncated()}. Bounds together with \code{ordered()} or \code{censor()}, and on an observed variable that reads an
enumerated one, stop. Stan has no discrete parameters, so there a discrete variable that is not summed out stops.

The programs have quantities of their own, such as \code{u_free}, \code{u_fixed} or \code{z_u} for a variable \code{u}. When
the model or the data has that name, the program uses another one (\code{u_free2}), or the function stops and asks you to
rename the variable.

\code{|> cut()} stops with a message: Stan and PyMC sample the joint posterior and have no cut posterior. So do
named dimensions, more than 64 joint states, and \code{markov()} mixed with another enumerated variable.
}
\examples{
m <- jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
})
dat <- list(N = 20L, J = 3L, person = rep(1:20, 3), item = rep(1:3, each = 20), y = rbinom(60, 1, 0.5))
cat(jaba_to_stan(m, dat)$code)
cat(jaba_to_pymc(m, dat)$code)
}
