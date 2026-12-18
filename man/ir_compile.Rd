\name{ir_compile}
\alias{ir_compile}
\alias{bugs_ir}
\alias{ir_layer}
\alias{ir_validate}
\alias{ir_to_rtmb}
\alias{transform_plan}
\alias{transform_values}
\title{Compile and Plan the jaba Intermediate Representation (IR)}
\description{
Compiles a model AST into the graph-level IR, partitions variables into estimation layers, plans unconstrained parameter transforms, and validates backend contracts.
}
\usage{
ir_compile(code, data = list(), inits = list())
bugs_ir(code, data = list(), inits = list())
ir_layer(
  ir,
  data,
  fixed = character(),
  random = character(),
  sr = character(),
  marginalize = character(),
  log_par = character(),
  pd_par = character(),
  ordered_par = list(),
  bayes = FALSE
)
transform_plan(ir, fixed, log_par, pd_par, idx, ordered_par = list())
transform_values(ir, p, values = ir$values)
ir_validate(ir)
ir_to_rtmb(model)
}
\arguments{
\item{code}{A quoted \code{\{ ... \}} AST block.}
\item{data}{Named list of data and constants.}
\item{inits}{Named list of starting values.}
\item{ir}{A compiled IR object returned by \code{ir_compile()}.}
\item{fixed, random, sr, marginalize}{Character vectors assigning unknown variables to outer/fixed, Laplace random, quadrature (\code{sr}), and discrete marginalization layers.}
\item{log_par, pd_par}{Character vectors of positive-constrained (\code{log}) and positive-definite matrix (\code{pd}) parameters in \code{fixed}.}
\item{ordered_par}{Character vector or named list specifying strictly ascending (\code{ordered}) parameters and optional axis/blocks metadata (e.g. \code{tr$ordered}).}
\item{bayes}{Logical; whether priors on \code{fixed} parameters enter the objective.}
\item{idx}{Named list of estimated linear element indices per variable.}
\item{p}{Named numeric vector of unconstrained parameter values.}
\item{values}{Optional list of current IR variable values.}
\item{model}{A built RTMB model wrapper containing \code{$ir} and \code{$obj}.}
}
\value{
An IR object containing declarations, variable table, topological order, row-level dependency graph, and (after \code{ir_layer()}) layer and transform plans.
}
