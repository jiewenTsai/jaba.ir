\name{jaba_model}
\alias{jaba_model}
\alias{jaba}
\alias{dsl_translate}
\alias{dsl_set_inference}
\title{Embedded Model DSL for jaba and jaba.torch}
\description{
Declarative PyMC/Stan-style embedded psychometric DSL shared by \pkg{jaba.rtmb} (RTMB) and \pkg{jaba.torch} (R torch).
}
\usage{
jaba_model(expr)
jaba(expr)
dsl_set_inference(model, ...)
dsl_translate(
  model,
  data,
  coords = NULL,
  inference = NULL,
  strict = getOption("jaba.ir.strict", TRUE)
)
}
\arguments{
\item{expr}{A braced model block \code{\{ ... \}}.}
\item{model}{A \code{jaba_dsl} object created by \code{jaba_model()}.}
\item{...}{Named inference overrides for \code{dsl_set_inference()}, e.g. \code{theta = "laplace"} or \code{theta = list("quadrature", points = 15)}.}
\item{data}{Named list or data.frame of data and constants.}
\item{coords}{Optional named list of coordinate vectors (e.g. \code{list(person = 1:N, item = paste0("I", 1:J))}).}
\item{inference}{Optional named list overriding latent-variable inference strategies without editing \code{model}.}
\item{strict}{Logical; when \code{TRUE} (default), enforces explicit \code{observed = TRUE}, closed lexical scope, canonical R link functions, \code{|> ordered()} on free cutpoints (an expression that increases, like \code{k[item, ] - theta[person]}, is accepted), and disallows legacy aliases.}
}
\section{Inference rules}{
A latent variable takes its rule from a pipe after its declaration:
\itemize{
\item \code{|> quadrature(points = )}: integrated for each unit by adaptive Gauss-Hermite quadrature.
\item \code{|> enumerate()}: a discrete latent variable, summed over its classes.
\item \code{|> laplace()}: integrated by the Laplace approximation.
\item \code{|> variational(S = )}, with the short form \code{|> vi()}: given a variational distribution.
  The two names are the same rule. What it means depends on the other latent variables: alone, or on every
  variable of a unit, it is a variational family for each unit; on a latent variable shared by the units
  (raters, random item effects) while the variable of each unit carries \code{|> quadrature()}, the backend
  uses collapsed variational inference (\pkg{jaba.torch}: the units are integrated by quadrature and the shared
  layer gets a Gaussian with a sparse precision matrix; \code{S} is the number of draws).
}
Once one latent variable carries a rule, the backends no longer assign the others automatically: each latent
variable needs its own rule.
}
\section{Bounds and fixed values}{
\code{x ~ dist(..., lower =, upper =)} sets bounds, for the distributions that can be truncated. With \code{dim = n} a
bound is one number or \code{n} numbers. For a matrix parameter it is one number, a matrix with one value for every
element, or a vector as long as one axis. The values of \code{|> fix()} must lie in the range of the prior.
}
\section{Do fixed values count as data for the prior?}{
\code{x ~ dist(...) |> fix(values)} holds the elements of \code{x} at \code{values}; \code{NA} leaves an element free.
In \code{u ~ normal(0, tau, dim = 12) |> fix(v)}, let \code{v} hold 8 elements at 0 and let \code{tau} be estimated.

\strong{Default: no.} The 8 fixed elements are constants. The statements that read them keep reading them, but their log
density under the prior is not in the model, so only the 4 free elements inform \code{tau}. This is right when the values
were chosen by you: an effect set to 0 for identification, a loading that the design sets to 0, a parameter carried over
from another calibration.

\strong{\code{fix(values, as_data = TRUE)}: yes.} The fixed values are observations of the same prior, and all 12 inform
\code{tau}. Use it when the values are known and come from the population that the prior describes. The usual case is
anchor persons: their abilities are known from an earlier test, and they were drawn from the same population as the
persons to be estimated, so \code{theta ~ normal(mu, sigma, dim = N) |> fix(known, as_data = TRUE)} lets them inform
\code{mu} and \code{sigma}. Do not use it for anchor items or persons that were selected for their values, or for zeros of a
design: many zeros would pull \code{tau} towards 0.

The rule is the same for every prior:
\itemize{
\item One value per element (\code{normal()}, \code{gamma()}, ...): the prior of a fixed element goes, with its bounds.
  Arguments and bounds with one value per element stay with their elements.
\item \code{multi_normal()}: a row that is fixed completely goes. In a row that is partly fixed the free elements have
  their own marginal distribution (their part of the mean and of the covariance matrix), not the conditional
  distribution given the fixed values. The free elements of a row must be next to each other, and the matrix must be
  given by \code{cov =} or by \code{sd =} and \code{corr =}. With \code{as_data = TRUE} a partly fixed row stops; the
  message says how to write the columns one by one.
\item \code{dirichlet()}, \code{wishart()}, \code{inv_wishart()}, \code{lkj_corr()}: a whole row or the whole matrix.
  A part of it stops, because the free elements have no prior of their own. \code{as_data = TRUE} is not available for
  \code{lkj_corr()}.
\item \code{ar1()}, \code{random_walk()}, \code{markov()}: \code{fix()} stops, because every element is the parent of the next
  one.
\item With \code{|> tie(map)} the free elements with one label are one parameter with one prior. Under
  \code{as_data = TRUE} fixed elements with one label count once, and need one value. \code{|> ordered()} takes
  \code{fix()} together with \code{tie()}, for whole slices.
\item A prior without unknown parameters, such as \code{normal(0, 2)}: the same rule. The estimates do not depend on the
  choice; the log posterior, the log marginal likelihood and an evidence value differ by a constant, the log density of
  the fixed values. Compare such numbers only between models that treat the same fixed values in the same way.
\item A variable that is fixed completely is a constant, and its prior has no part in the model unless
  \code{as_data = TRUE}. A variable whose prior reads it is integrated out as before: \code{tau ~ half_normal(1) |> fix(0.5)}
  gives \code{u ~ normal(0, tau, dim = J)} the same treatment as an estimated \code{tau}.
}
\code{jaba_to_stan()} and \code{jaba_to_pymc()} follow the same rule, or stop when a combination is not written there.
}
\section{What an expression may contain}{
An expression is evaluated row by row, so the functions in it must work on one value at a time.
\itemize{
\item Arithmetic, comparisons, \code{ifelse()} and the elementwise functions of R (\code{exp()}, \code{log()},
  \code{sqrt()}, \code{plogis()}, \code{pnorm()}, \code{lgamma()}, ...). The extra arguments of \code{pnorm()},
  \code{qnorm()}, \code{plogis()}, \code{qlogis()} (mean or location, sd or scale, \code{lower.tail}) and the base
  of \code{log()} are computed as in R. \code{log.p = TRUE} stops: write \code{log(pnorm(...))}.
\item \code{sum()}, \code{prod()}, \code{mean()}, \code{min()}, \code{max()}, \code{inprod()} and
  \code{\%*\%} inside a row. \code{max(a, b)} and \code{min(a, b)} with two arguments compare the two values of the
  row; \code{max(x)} with one argument is the largest element of \code{x}.
  An index with one value per row stays one value per row in them: \code{sum(X[row, ] * b)} is a sum for every row,
  and \code{sum(a[p])} stops. For the sum over all rows, name the vector first: \code{v <- a[p]}, then \code{sum(v)}.
\item Your own function, when it works on one value at a time. Register it before you fit, so that every engine finds it:
  \code{options(jaba.ir.custom_funs = list(softplus = function(x) log1p(exp(x))))}. It is tried on a few numbers
  first; a function that mixes rows stops.
\item \code{round()}, \code{signif()}, \code{floor()}, \code{ceiling()}, \code{trunc()}, \code{as.integer()},
  \code{\%\%} and \code{\%/\%} of data or of a discrete variable. Of a continuous unknown they stop: the result jumps,
  and its derivative is 0 between the jumps.
\item A function that needs the whole vector (\code{cumsum()}, \code{rev()}, \code{rank()}, \code{scale()},
  \code{length()}, ...) may be used on data only. It is then computed once from the complete data. On a parameter it
  stops, and so does \code{softmax()}: use \code{categorical(logit = )}.
}
A row with one value needs parameters with one value: \code{y ~ normal(b[1:3], 1)} stops. Ranges belong in
\code{sum(b[1:3])} or in the vector argument of a distribution such as \code{categorical()}.

When the number of rows equals the number of categories, a vector of that length in a vector argument can mean one
value per row or one value per category. The model then stops and asks you to index it, for example \code{u[person]}.
}
\value{
\code{jaba_model()}, \code{jaba()} (deprecated), and \code{dsl_set_inference()} return a \code{jaba_dsl} object;
\code{dsl_translate()} returns a translated list containing the IR AST, constants, data overrides, ties, ordered transforms, cut settings, coordinates, dimension names, and latent layer specifications.

Its field \code{held} has one entry for every variable with elements held by \code{fix()}:
\describe{
\item{\code{values}}{the fixed values in the shape of the variable, \code{NA} for the free elements.}
\item{\code{as_data}}{\code{TRUE} when they count as data for the parameters of the prior.}
\item{\code{n}, \code{n_fixed}}{the number of elements, and of fixed elements.}
\item{\code{unknown}}{the unknown parameters that the prior of the fixed elements reads, also those behind a deterministic
  quantity. An element that \code{fix()} holds itself is not unknown. Empty when the choice
  changes the log posterior by a constant only.}
\item{\code{free_var}}{the variable in \code{code} that holds the free elements: the variable itself, or \code{<name>_free} with
  \code{tie()}. Not there when everything is fixed.}
\item{\code{data_var}}{the observed variable in \code{code} that holds the values that count (\code{<name>_fixed}). Only with
  \code{as_data = TRUE}.}
\item{\code{note}}{one line that says what was done, for an engine to print.}
}
In \code{code} the fixed elements are constants, \code{u[u_fix_a1[i]] <- u_fix_val[i]}, and only the free elements have a
\code{~} row. \code{ir_compile()} lists the positions of the constants in \code{ir$held}. The fields \code{fix} and \code{map}
are empty lists.
}
\examples{
m <- jaba_model({
  tau ~ half_normal(1)
  u ~ normal(0, tau, dim = J) |> fix(known)
  y ~ normal(u[g], 1, observed = TRUE)
})
d <- list(J = 3, known = c(0, 0, NA), g = c(1, 2, 3, 3), y = c(0.2, -0.1, 1.3, 0.8))
tr <- dsl_translate(m, d)
tr$code
tr$held$u$note
}
