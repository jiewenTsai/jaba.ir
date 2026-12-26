\name{ir_compile}
\alias{ir_compile}
\alias{bugs_ir}
\alias{ir_layer}
\alias{ir_validate}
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
transform_values(ir, p, values = ir$values, with_jacobian = TRUE)
ir_validate(ir, layer = TRUE)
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
\item{p}{Named numeric vector of unconstrained parameter values.}
\item{values}{Optional list of current IR variable values.}
\item{with_jacobian}{Logical; \code{FALSE} leaves the log-Jacobian of the transforms out (it is returned as 0).}
\item{layer}{Logical; \code{TRUE} checks that the layers of \code{ir_layer()} are complete, and then the graph.
\code{FALSE} checks the graph only, so it also works before \code{ir_layer()}.}
}
\section{Checks}{
\code{ir_compile()} stops before any computation when
\itemize{
\item an index is \code{NA}, 0, negative, not a whole number, or larger than the variable;
\item an element depends on itself, directly or through other elements (a chain such as \code{x[t - 1]} is fine);
\item an element is defined twice, or a row reads an element that no row and no data define;
\item a row with one value gets a parameter with several values.
}
The message names the variable and the rows. \code{ir_validate()} runs the checks of the graph again on an IR that was
changed after it was compiled.
}
\value{
An IR object containing declarations, variable table, topological order, row-level dependency graph, and (after \code{ir_layer()}) layer and transform plans.
\code{held} is a named list with the positions of the elements held by \code{fix()} in every variable that has some.
\code{ir_held_parents(ir, rows)} gives the variables held by \code{fix()} that the declarations of \code{rows} read, also
through deterministic ones; \code{ir_auto_layers()} uses it so that fixing a standard deviation does not change how the
variable below it is integrated.
}
