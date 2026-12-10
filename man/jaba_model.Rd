\name{jaba_model}
\alias{jaba_model}
\alias{jaba}
\alias{dsl_translate}
\title{Embedded Model DSL for jaba and jaba.torch}
\description{
Declarative BUGS-like embedded DSL shared by \pkg{jaba} (RTMB) and \pkg{jaba.torch} (R torch).
}
\usage{
jaba_model(expr)
jaba(expr)
dsl_translate(model, data)
}
\arguments{
\item{expr}{A braced model block \code{\{ ... \}}.}
\item{model}{A \code{jaba_dsl} object created by \code{jaba_model()}.}
\item{data}{Named list or data.frame of data and constants.}
}
\value{
\code{jaba_model()} and \code{jaba()} return a \code{jaba_dsl} object;
\code{dsl_translate()} returns a translated list containing BUGS AST, constants, data, maps, and latent layer specifications.
}
