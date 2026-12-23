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
\item{strict}{Logical; when \code{TRUE} (default), enforces explicit \code{observed = TRUE}, closed lexical scope, canonical R link functions, \code{|> ordered()} on free cutpoints, and disallows legacy aliases.}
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
\value{
\code{jaba_model()}, \code{jaba()} (deprecated), and \code{dsl_set_inference()} return a \code{jaba_dsl} object;
\code{dsl_translate()} returns a translated list containing the IR AST, constants, data overrides, maps, ties, ordered transforms, cut settings, coordinates, dimension names, and latent layer specifications.
}
