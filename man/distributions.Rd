\name{distributions}
\alias{distributions}
\alias{latent}
\alias{nn_mlp}
\alias{nn_monotone}
\title{Distributions and modifiers of the model language}
\description{
Every distribution and modifier that \code{\link{jaba_model}()} reads: the arguments in their order, with their names, what
they mean, whether the word is for data, for parameters or for both, and which engine took it.
}
\details{
A statement is \code{name ~ word(arguments)}, with modifiers after a pipe: \code{y ~ normal(mu, sigma) |> manifest()}.
Arguments are matched by position in the order shown, or by name. An argument after a bar, such as
\code{p | logit = | probit =}, is one of several forms: write exactly one. An argument with a value, such as
\code{alpha = 0.01}, may be left out. Every word also takes \code{dim =}, the size of the variable.

\strong{The engine columns.} \code{ecm}, \code{gibbs}, \code{var} (\code{variational()}) and \code{nuts} come from small fits
run on 2027-01-02 with jaba.graph 0.8.1, jaba.rcpp 0.12.0, jaba.torch 1.0.0 and jaba.nuts 0.2.0: 60 rows of data, every method
with its default settings (\code{nuts()} with one short chain). Each cell has two answers, \emph{as data / as the prior of a
parameter}:
\itemize{
\item \code{yes}: the fit ran and gave estimates. It was not checked that the estimates are right.
\item \code{no}: the engine stopped and said that it does not take the word.
\item \code{-}: the word has no such use. \code{?}: not checked.
}
A \code{no} is the answer for the small model that was tried. The models are listed at the end.

\strong{For data, for parameters or both.} A word with \code{yes} on both sides of the bar is for both. \code{-} on the
right side marks a word for data only (an unknown class is the exception, see the notes); \code{-} on the left side a prior only.
}
\section{One value per row}{
\tabular{llllll}{
\strong{Word and arguments} \tab \strong{Meaning, link or scale} \tab \strong{ecm} \tab \strong{gibbs} \tab \strong{var} \tab \strong{nuts} \cr
\code{normal(mu, sigma)} \tab mean and standard deviation \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{lognormal(mu, sigma)} \tab mean and sd of \code{log(x)}; \code{x > 0} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{half_normal(sigma)} \tab \code{normal(0, sigma)} above 0 \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{student_t(nu, mu, sigma)} \tab degrees of freedom, location, scale \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{half_t(df, scale)} \tab Student t above 0; a prior for a standard deviation \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{half_t_var(df, scale)} \tab the same prior, written for the variance: \code{sqrt(x)} is \code{half_t(df, scale)} \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{logistic(mu, s)} \tab location and scale \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{double_exponential(mu, sigma)} \tab Laplace: density \code{exp(-abs(x - mu) / sigma) / (2 * sigma)} \tab yes / yes \tab yes / yes \tab no / no \tab yes / yes \cr
\code{asymmetric_laplace(mu, sigma, p)} \tab \code{mu} is the \code{p} quantile (quantile regression) \tab yes / yes \tab yes / yes \tab no / no \tab yes / yes \cr
\code{shash(mu, sigma, skew = 0, tail = 1)} \tab sinh-arcsinh: location, scale, skewness (0 symmetric), tails (1 normal, below 1 heavy) \tab yes / yes \tab yes / yes \tab yes / no \tab yes / yes \cr
\code{exponential(lam)} \tab rate; \code{x > 0} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{gamma(alpha, beta)} \tab shape and rate; \code{x > 0} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{inv_gamma(alpha, beta)} \tab shape and scale, as in Stan; \code{x > 0} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{weibull(shape, scale)} \tab as in R; \code{x > 0} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{pc_sd(u, alpha = 0.01)} \tab a prior for a standard deviation: exponential with \code{P(x > u) = alpha} \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{pc_prec(u, alpha = 0.01)} \tab the same prior, written for the precision \code{1 / sd^2} \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{beta(alpha, beta)} \tab two shapes; \code{0 < x < 1} \tab yes / yes \tab yes / yes \tab yes / yes \tab yes / yes \cr
\code{beta_proportion(mu, phi)} \tab mean and precision: \code{beta(mu * phi, (1 - mu) * phi)} \tab yes / yes \tab yes / yes \tab yes / no \tab yes / yes \cr
\code{uniform(lower, upper)} \tab the two ends. As data, with an unknown end \tab no / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{flat()} \tab no arguments; density 1 on all numbers. A prior only \tab - / yes \tab - / yes \tab - / yes \tab - / yes \cr
\code{half_flat()} \tab no arguments; density 1 above 0. A prior only \tab - / yes \tab - / yes \tab - / yes \tab - / yes \cr
\code{bernoulli(p | logit = | probit =)} \tab 0 or 1. \code{p} is the probability; \code{logit =} and \code{probit =} take the linear predictor \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{binomial(n, p | logit = | probit =)} \tab successes in \code{n} trials (seen with \code{p} and with \code{logit =}) \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{poisson(mu | log =)} \tab counts. \code{mu} is the mean; \code{log =} takes its logarithm \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{negative_binomial(mu | log =, phi)} \tab mean \code{mu}, variance \code{mu + mu^2 / phi}. By position: \code{mu}, \code{phi}, \code{log} \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{zero_inflated_poisson(mu | log =, zi)} \tab \code{zi} is the probability of an extra zero. By position: \code{mu}, \code{zi}, \code{log} \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{categorical(p | logit =)} \tab categories 1 to K. \code{p}: K probabilities (normalised for you); \code{logit =}: K numbers, softmax \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{ordered_logistic(eta, cutpoints, scale = NULL)} \tab categories 1 to K; \code{P(y <= k) = plogis((cutpoints[k] - eta) / scale)}; K - 1 increasing cutpoints \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{ordered_probit(eta, cutpoints, scale = NULL)} \tab the same with \code{pnorm()} \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{partial_credit(eta, steps, disc = NULL)} \tab categories 1 to K; \code{log P(y = k)} is \code{sum(disc * (eta - steps[h]))} over \code{h < k}, up to a constant; \code{disc} makes it the generalised model \tab yes / - \tab yes / - \tab yes / - \tab yes / - \cr
\code{loglik(ll)} \tab your own log density: \code{ll} is an expression, the log density of each row. Data only \tab no / - \tab no / - \tab yes / - \tab yes / - \cr
\code{mixture(w, comp1, comp2, ...)} \tab a mixture of distributions with one value per row. Seen with two components and one probability \code{w}, the weight of the first. Data only \tab no / - \tab no / - \tab yes / - \tab yes / - \cr
}
Notes.
\itemize{
\item A discrete word as an unknown: \code{bernoulli()} and \code{categorical()} are the class of a unit, with
  \code{|> latent()} or \code{|> enumerate()}; that ran in all four engines. \code{v ~ poisson(3)} as an unknown stopped in all
  four (an unknown count has no upper limit). The other discrete words as unknowns were not checked.
\item \code{var}, \code{no} for data: it stops with \dQuote{jaba.torch does not have this distribution for data}, and for
  \code{double_exponential()} and \code{asymmetric_laplace()} with \dQuote{nonsmooth distribution}.
\item \code{var} with \code{ordered_logistic(scale = )}: no, and \code{ordered_probit()} neither. Write
  \code{ordered_logistic(eta / s, cutpoints / s)}, which is the same model (seen with one scale for all rows). With \code{partial_credit(disc = )}: yes, in all four.
\item \code{categorical(logit = al)} with a vector parameter \code{al} ran in all four. \code{categorical(logit = c(0, q))}:
  ecm yes, gibbs yes, var yes, nuts no (the message says to write \code{q ~ normal(0, 2, dim = 3) |> fix(c(0, NA, NA))}).
\item \code{double_exponential()} and \code{asymmetric_laplace()} as data in \code{ecm()}: a warning that the likelihood has
  kinks and the search can stop at one.
\item \code{loglik()} gives a warning: the probability written by hand was not checked.
\item There is no \code{cauchy()} or \code{half_cauchy()}: write \code{student_t(1, location, scale)} or \code{half_t(1, scale)}.
  \code{\link{register_distribution}()} adds a word of your own.
}
}
\section{Vectors, matrices and series}{
\tabular{llllll}{
\strong{Word and arguments} \tab \strong{Meaning and use that was tried} \tab \strong{ecm} \tab \strong{gibbs} \tab \strong{var} \tab \strong{nuts} \cr
\code{dirichlet(alpha)} \tab a vector of probabilities that sum to 1. As data (rows of a matrix) / as a prior \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{multi_normal(mu, cov = )} \tab mean vector and covariance matrix. As data / as a latent variable, with an \code{inv_wishart()} prior of \code{cov} \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{multi_normal(mu, prec = )} \tab precision matrix, with a \code{wishart()} prior. As a latent variable \tab - / yes \tab - / yes \tab - / no \tab - / yes \cr
\code{multi_normal(mu, sd = , corr = )} \tab vector of standard deviations and correlation matrix, with an \code{lkj_corr()} prior. As data / as a latent variable \tab no / no \tab no / no \tab no / yes \tab yes / yes \cr
\code{inv_wishart(nu, Sigma)} \tab prior of a covariance matrix: degrees of freedom and scale matrix. One matrix: it takes no \code{dim}. For the \code{cov} of data / of a latent variable \tab yes / yes \tab yes / yes \tab no / yes \tab yes / yes \cr
\code{wishart(nu, Sigma)} \tab prior of a precision matrix. For the \code{prec} of data / of a latent variable \tab yes / yes \tab yes / yes \tab no / no \tab yes / yes \cr
\code{lkj_corr(eta = 1, dim = K)} \tab prior of a K x K correlation matrix. For the \code{corr} of data / of a latent variable \tab no / no \tab no / no \tab no / yes \tab yes / yes \cr
\code{ar1(rho, sigma, dim = T)} \tab stationary series with mean 0: first value \code{normal(0, sigma / sqrt(1 - rho^2))}, then \code{normal(rho * x[t - 1], sigma)}. With \code{|> latent()} / as parameters after \code{profile_out()} \tab no / no \tab no / no \tab no / yes \tab yes / yes \cr
\code{random_walk(sigma, init_sigma, dim = T)} \tab first value \code{normal(0, init_sigma)}, then \code{normal(x[t - 1], sigma)}. As for \code{ar1()} \tab no / no \tab no / no \tab no / yes \tab yes / yes \cr
\code{markov(init, trans, dim = c(N, T)) |> enumerate()} \tab a chain of classes for each of N units: starting probabilities and transition matrix. A latent variable only \tab - / no \tab - / no \tab - / no \tab - / yes \cr
}
Notes.
\itemize{
\item \code{multi_normal()} takes exactly one of \code{cov =}, \code{prec =}, or \code{sd =} with \code{corr =}. One row of the
  variable is one vector: \code{eta ~ multi_normal(zero, cov = Phi, dim = N)} is N rows, read as \code{eta[person, k]}.
\item \code{inv_wishart()}, \code{wishart()} and \code{lkj_corr()} give one matrix: \code{\link{jaba_graph}()} stops at a group
  dimension. For a covariance matrix per group write the variables one after the other, with numbers for each group. This runs in
  all four engines; the likelihood is the same, the prior is not an inverse Wishart:
  \preformatted{s1 ~ half_normal(2, dim = G); s2 ~ half_normal(2, dim = G); b21 ~ normal(0, 1, dim = G)
f1 ~ normal(0, s1[grp], dim = N) |> latent()
f2 ~ normal(b21[grp] * f1, s2[grp], dim = N) |> latent()
cov21 <- b21 * s1^2          # after the fit: confint(f, "cov21")}
\item \code{ar1()} and \code{random_walk()} as data (with \code{|> manifest()}): \code{nuts()} only, and without missing values. In
  \code{ecm()} the lagged form runs: \code{yn ~ normal(rho * yprev, s) |> manifest()}, with \code{yprev} in the data. \code{|> fix()} is not available for \code{ar1()}, \code{random_walk()} and \code{markov()}.
\item \code{markov(init, trans, dim = 12)}, one chain, stopped in all four engines.
\item \code{var}, \code{no} for data with \code{dirichlet()} and \code{multi_normal()}: it stops with \dQuote{jaba.torch does not have
  this distribution for data}.
}
}
\section{Modifiers}{
\tabular{llllll}{
\strong{Modifier} \tab \strong{What it does} \tab \strong{ecm} \tab \strong{gibbs} \tab \strong{var} \tab \strong{nuts} \cr
\code{|> manifest()} \tab no arguments. The variable on the left is data \tab yes \tab yes \tab yes \tab yes \cr
\code{|> latent()} \tab a latent variable with one value (or row) per unit. \code{ecm()} and \code{variational()} integrate it out; the samplers draw it \tab yes \tab yes \tab yes \tab yes \cr
\code{|> quadrature(n_points = )} \tab a latent variable, integrated by adaptive Gauss-Hermite quadrature \tab yes \tab yes \tab yes \tab yes \cr
\code{|> laplace()} \tab a latent variable, integrated by the Laplace approximation \tab yes \tab yes \tab yes \tab yes \cr
\code{|> grid()} \tab no arguments. A latent variable, integrated on the same nodes for all units \tab no \tab yes \tab yes \tab yes \cr
\code{|> enumerate()} \tab a discrete latent variable, summed over its classes \tab yes \tab yes \tab yes \tab yes \cr
\code{|> variational(method = , q = , S = )}, \code{|> vi()} \tab a latent variable with a variational distribution \tab no \tab yes \tab yes \tab yes \cr
\code{|> fix(values)} \tab holds elements at \code{values}; \code{NA} leaves an element free \tab yes \tab yes \tab yes \tab yes \cr
\code{|> fix(values, as_data = TRUE)} \tab the fixed values count as data for the unknowns of the prior \tab ? \tab yes \tab no \tab yes \cr
\code{|> tie(map)} \tab elements with the same label in \code{map} are one parameter; \code{NA} leaves an element alone \tab no \tab no \tab no \tab yes \cr
\code{|> ordered()}, \code{|> ordered(axis = k)} \tab the elements increase, along axis \code{k} of a matrix \tab yes \tab yes \tab yes \tab yes \cr
\code{|> censor(lower = , upper = )} \tab censored data: one or both limits. Goes with \code{|> manifest()}. Seen with \code{normal()} \tab yes \tab yes \tab yes \tab yes \cr
\code{lower = }, \code{upper = } inside the word \tab truncation, for \code{normal}, \code{lognormal}, \code{student_t}, \code{exponential}, \code{gamma}, \code{beta}. Seen with \code{normal(0, 5, lower = 0)} \tab yes \tab yes \tab yes \tab yes \cr
\code{lower = } and \code{upper = } together \tab seen with \code{normal(0, 5, lower = 0, upper = 3)} \tab yes \tab yes \tab yes \tab yes \cr
\code{dim = } inside the word \tab the size: a number, \code{c(J, K)} for a matrix, or names of coordinates \tab yes \tab yes \tab yes \tab yes \cr
}
Notes.
\itemize{
\item The samplers draw a latent variable whatever its integration rule says, and \code{predict(f, type = "u")} gives \code{u} after every
  engine. A random effect, a variable with one value per group and an unknown sd, is marked in the same way:
  \code{u ~ normal(0, s, dim = G) |> latent()}. \code{|> latent()} on a \code{student_t()}
  variable: ecm no, the others yes.
\item \code{ecm()} takes a grid through its own argument: write \code{|> latent()} and \code{ecm(integral = grid(21))}.
\item \code{variational()} takes \code{normal(m, s, lower = 0)}, and \code{normal(m, s, lower = a, upper = b)} with two finite numbers.
  It stops at every other bound.
\item \code{|> ordered()}: yes in all four for item parameters in a model with a latent variable.
\item \code{|> fix(values, as_data = TRUE)} under \code{ecm()}: the model that was tried stopped for another reason.
\item \code{manifest()} and \code{censor()} do not combine with \code{fix()}, \code{tie()}, \code{ordered()} or an integration
  rule. An integration rule does not combine with \code{fix()}, \code{tie()} or \code{ordered()}. \code{ordered()} with
  \code{fix()} needs \code{tie()} too.
\item What a fit does with a variable can also be said outside the model: \code{\link{integrate_out}()},
  \code{\link{profile_out}()}, \code{\link{condition_out}()}.
}
}
\section{Functions for a curve}{
These two are functions, not distributions: they stand inside an expression such as \code{logit =}.
\itemize{
\item \code{nn_mlp(x, w1, b1, w2, b2 = 0)} is \code{sum(w2 * tanh(w1 * x + b1)) + b2}, a small network with one hidden layer.
\item \code{nn_monotone(x, w1, b1, w2, b2 = 0)} is the same with \code{softplus(w1)} and \code{softplus(w2)} as weights, so it
  never falls in \code{x}.
}
\code{w1}, \code{b1} and \code{w2} are vectors of one length, the number of hidden units; for one curve per item write
\code{w1[item, ]}:

\code{y ~ bernoulli(logit = nn_monotone(theta[person], w1[item, ], b1[item, ], w2[item, ], b2[item]))}

\code{predict_curve()} of jaba.torch gives the curves with intervals.
}
\section{The models behind the table}{
As data: \code{y ~ word(...) |> manifest()} with one or two unknown arguments that have \code{normal()},
\code{half_normal()}, \code{gamma()} or \code{beta()} priors. As a prior: \code{v ~ word(numbers)} and
\code{y ~ normal(v, 1) |> manifest()}. Latent variables: six groups of ten rows, \code{u ~ word(...) |> latent()} and
\code{y ~ normal(a + u[grp], 1) |> manifest()}; for a class, a mixture of two normal distributions. A parameter that is
read through a data index, such as \code{b[ycat]}, needed \code{profile_out(b)} under \code{ecm()} and \code{variational()}.
}
\seealso{
\code{\link{jaba_model}()} for the language, \code{\link{register_distribution}()} for a word of your own,
\code{\link{integrate_out}()} for the actions on a graph.
}
\examples{
m <- jaba_model({
  b     ~ normal(0, 2, dim = J)
  k     ~ normal(0, 3, dim = c(J, 2)) |> ordered()
  theta ~ normal(0, 1, dim = N) |> latent()
  y     ~ ordered_logistic(theta[person] - b[item], k[item, ]) |> manifest()
})
}
\keyword{models}
