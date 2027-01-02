\name{jaba_data}
\alias{jaba_data}
\title{Prepare psychometric test data (wide or long) for \code{jaba_graph()}}
\usage{
jaba_data(
  resp,
  time = NULL,
  log_time = NULL,
  cov = NULL,
  id = NULL,
  data = NULL,
  person = NULL,
  item = NULL,
  response_type = c("auto", "binary", "ordinal", "continuous"),
  quiet = FALSE
)
}
\arguments{
\item{resp}{Item responses: an \code{N x J} numeric/logical matrix or data frame (wide), column names in \code{data}, or a vector (long).}

\item{time}{Optional response times in seconds (converted to \code{lt = log(time)}).}

\item{log_time}{Optional log response times (mutually exclusive with \code{time}).}

\item{cov}{Optional person-level covariates (matrix, data frame, or column names in \code{data}).}

\item{id}{Optional person labels for wide data.}

\item{data}{Optional data frame holding named columns.}

\item{person, item}{Person and item identifiers for long-format input.}

\item{response_type}{Validation mode: \code{"auto"}, \code{"binary"}, \code{"ordinal"}, or \code{"continuous"}.}

\item{quiet}{Logical; suppress missing-value summary messages when \code{TRUE}.}
}
\value{
A list of class \code{jaba_data} with elements \code{y}, \code{person}, \code{item}, \code{N}, \code{J}, optional \code{lt}, \code{person_t}, \code{item_t}, \code{X}, \code{P}, named covariate vectors, and a \code{"coords"} attribute for \code{jaba_graph()}.
}
\description{
Converts a wide person-by-item response matrix/data frame or long-format vectors into the canonical long-format list expected by \code{\link{jaba_graph}} across all \code{jaba} backends (\code{jaba}, \code{jaba.torch}, \code{jaba.nuts}).
}
\details{
The responses come back person by person and without the missing ones, so their order is not that of \code{c(resp)}. A second matrix with one value for each response, such as log response times, must go through \code{jaba_data()} as well: pass it as \code{log_time}, and index it with \code{person_t} and \code{item_t}. A column made with \code{c()} and added to the list is matched to the wrong responses, and nothing can notice it.

Persons and items are numbered: in wide data by their rows and columns, in long data text ids in the order in which they
first appear (the levels of a factor are not used) and numeric ids in increasing order. The index columns keep the ids, and \code{summary()} and \code{predict()} show them in
the column \code{label} next to \code{a[1]}. To have the names in the results themselves, \code{a[Item.2]}, make the column a factor:
\code{d$item <- factor(d$item, labels = attr(d, "items"))}.
}
