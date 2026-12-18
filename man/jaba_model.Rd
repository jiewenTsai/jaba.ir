\name{jaba_model}
\alias{jaba_model}
\alias{jaba}
\alias{dsl_translate}
\alias{dsl_set_inference}
\title{Embedded Model DSL for jaba and jaba.torch}
\description{
Declarative PyMC/Stan-style embedded psychometric DSL shared by \pkg{jaba} (RTMB) and \pkg{jaba.torch} (R torch).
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
\value{
\code{jaba_model()}, \code{jaba()} (deprecated), and \code{dsl_set_inference()} return a \code{jaba_dsl} object;
\code{dsl_translate()} returns a translated list containing the IR AST, constants, data overrides, maps, ties, ordered transforms, cut settings, coordinates, dimension names, and latent layer specifications.
}
