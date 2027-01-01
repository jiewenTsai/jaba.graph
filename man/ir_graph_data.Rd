\name{ir_graph_data}
\alias{ir_graph_data}
\alias{ir_mermaid}
\alias{ir_dot}
\alias{ir_plot}
\title{The picture of a graph as a table, as text or as a plot}
\description{
\code{plot(g)} draws a graph. These functions give the same picture as tables, as Mermaid text, as Graphviz text, or
drawn by another engine.
}
\usage{
ir_graph_data(x, show_determ = TRUE)
ir_mermaid(x, direction = c("TD", "LR"), show_determ = TRUE)
ir_dot(x, rankdir = c("TB", "LR"), show_determ = TRUE)
ir_plot(x, engine = c("base", "DiagrammeR"), show_determ = TRUE, main = NULL, ...)
}
\arguments{
\item{x}{A graph of \code{\link{jaba_graph}()}, or the result of \code{ir_graph_data()}, for example with other colours.}
\item{show_determ}{\code{FALSE} leaves out the variables that are computed from others; their edges pass through them.}
\item{direction, rankdir}{Direction of the layout: from top to bottom or from left to right.}
\item{engine}{\code{"base"} needs no other package. \code{"DiagrammeR"} draws the Graphviz text.}
\item{main}{Title of the plot.}
\item{...}{Further arguments to \code{DiagrammeR::grViz()}.}
}
\value{
\code{ir_graph_data()} returns a list of class \code{jaba_graph_data} with \code{nodes} (a data frame with \code{id},
\code{label}, \code{note}, \code{role}, \code{dim}, \code{dist}, \code{shape}, \code{fill}, \code{border}) and \code{edges} (a data frame with
\code{from} and \code{to}). \code{ir_mermaid()} and \code{ir_dot()} return one string. \code{ir_plot()} draws and returns the graph data
invisibly.
}
\examples{
g <- jaba_graph(jaba_model({
  theta ~ normal(0, 1, dim = 3) |> latent()
  b ~ normal(0, 2, dim = 2)
  y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
}), list(y = c(0, 1, 1, 0, 1, 0), person = c(1, 1, 2, 2, 3, 3), item = c(1, 2, 1, 2, 1, 2)))
cat(ir_mermaid(g), "\n")
cat(ir_dot(g), "\n")
ir_plot(g)
}
