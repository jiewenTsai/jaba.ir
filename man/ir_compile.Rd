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
}
\arguments{
\item{code}{A quoted \code{\{ ... \}} AST block.}
\item{data}{Named list of data and constants.}
\item{inits}{Named list of starting values.}
}
\value{
An IR object containing declarations, variable table, topological order, and row-level dependency graph.
}
