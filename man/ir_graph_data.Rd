\name{ir_graph_data}
\alias{ir_graph_data}
\alias{ir_mermaid}
\alias{ir_dot}
\alias{ir_plot}
\title{Draw the graph of a model: DAG, moral graph or inference plan}
\description{
Turn a compiled model into a node table and an edge table, and write them as Mermaid text, Graphviz DOT text
or a base R plot. \pkg{jaba.rtmb}, \pkg{jaba.torch}, \pkg{jaba} and \pkg{jaba.code} draw their own graphs through
these functions.
}
\usage{
ir_graph_data(x, view = c("plan", "dag", "moral"), show_determ = TRUE)
ir_mermaid(x, view = c("plan", "dag", "moral"), direction = c("TD", "LR"), show_determ = TRUE)
ir_dot(x, view = c("plan", "dag", "moral"), rankdir = c("TB", "LR"), show_determ = TRUE)
ir_plot(x, view = c("plan", "dag", "moral"), engine = c("base", "DiagrammeR", "igraph"),
        show_determ = TRUE, main = NULL, ...)
}
\arguments{
\item{x}{A compiled IR (\code{ir_compile()}), a graph plan (\code{ir_graph_plan()}), a compiled model of one of the
  backends (anything that carries a graph plan), or a \code{jaba_graph_data} object, which is drawn as it is.}
\item{view}{\code{"dag"}: one node per variable, an arrow from each variable a declaration reads to its target.
  \code{"moral"}: the DAG plus an undirected dashed edge between unknown variables that meet in one active
  stochastic declaration; this is the graph whose cliques decide what can be integrated out together.
  \code{"plan"} (default): the DAG with each node labelled and coloured by how it is handled (outer parameter,
  quadrature, enumerate, Laplace, variational).}
\item{show_determ}{Draw deterministic nodes (\code{eta <- ...}). With \code{FALSE} they are left out and their
  edges pass through them.}
\item{direction, rankdir}{Layout direction of the Mermaid flowchart or the DOT graph.}
\item{engine}{\code{"base"} draws with base graphics and needs no other package (layered layout, with the nodes of a
  layer ordered to reduce crossings). \code{"DiagrammeR"} and \code{"igraph"} are used when installed.}
\item{main}{Title of the plot. Default: the title of the graph data, or the view.}
\item{...}{Further arguments to the plotting engine.}
}
\value{
\code{ir_graph_data()} returns a list of class \code{jaba_graph_data} with \code{nodes} (a data frame with
\code{id}, \code{label}, \code{role}, \code{n_fixed} (the number of elements held by \code{fix()}; the label shows it too),
and optionally \code{shape}, \code{fill}, \code{border}), \code{edges} (a data
frame with \code{from}, \code{to}, \code{kind}, and optionally \code{label}), \code{view} and \code{title}.
\code{ir_mermaid()} and \code{ir_dot()} return one string. \code{ir_plot()} draws and returns the graph data
invisibly.
}
\details{
The drawing reads the graph plan only. A graph plan keeps the declaration order and the dimensions of the
variables (\code{decl_order}, \code{var_dims}) and does not carry the IR, so a backend can drop the large parts
of the IR after planning and still draw.

Another package can build a \code{jaba_graph_data} object of its own and have it drawn. Roles that are not among
the built-in ones (\code{outer}, \code{quadrature}, \code{variational}, \code{laplace}, \code{psi_cvi},
\code{enumerate}, \code{determ}, \code{obs}, \code{stoch}) take their colours from the \code{fill} and
\code{border} columns and their shape from \code{shape} (\code{box}, \code{rounded}, \code{ellipse},
\code{diamond}, \code{hexagon}, \code{double}). Edge kinds are \code{dag}, \code{moral} (dashed, undirected),
\code{changed} and \code{added} (thick) and \code{dropped} (dashed); an edge with a \code{label} carries it.
}
\examples{
dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L),
            item = c(1L, 2L, 1L, 2L, 1L, 2L))
m <- jaba_model({
  theta ~ normal(0, 1, dim = 3) |> quadrature(points = 7)
  b ~ normal(0, 2, dim = 2)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
tr <- dsl_translate(m, dat)
gp <- ir_graph_plan(ir_compile(tr$code, dat), rules = tr$rules)
cat(ir_mermaid(gp), "\n")
cat(ir_dot(gp, view = "moral"), "\n")
ir_plot(gp)
}
