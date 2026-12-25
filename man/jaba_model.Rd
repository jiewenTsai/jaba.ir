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
\code{dsl_translate()} returns a translated list containing the IR AST, constants, data overrides, maps, ties, ordered transforms, cut settings, coordinates, dimension names, and latent layer specifications.
}
