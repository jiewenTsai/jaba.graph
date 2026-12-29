\name{graph_gllvam_view}
\alias{graph_gllvam_view}
\alias{graph_gllvam_validate}
\alias{graph_feature_bitset}
\title{Canonical 5-slot GLLVAM view, feature bitset, and backend validation}
\usage{
graph_gllvam_view(g, allow_3pl = TRUE)

graph_feature_bitset(g, allow_3pl = TRUE)

graph_gllvam_validate(view, method = NULL)
}
\arguments{
\item{g}{A \code{jaba_graph} object returned by \code{\link{jaba_graph}}.}

\item{allow_3pl}{Logical; recognize 3PL/4PL guessing link expressions (default \code{TRUE}).}

\item{view}{A \code{jaba_gllvam_view} returned by \code{graph_gllvam_view()}.}

\item{method}{Optional \code{jaba_method} object whose declared capability budget is checked.}
}
\value{
\code{graph_gllvam_view()} returns a 5-slot \code{jaba_gllvam_view} object; \code{graph_feature_bitset()} returns structural certification flags and counts; \code{graph_gllvam_validate()} invisibly returns \code{TRUE} or stops with a diagnostic error.
}
\description{
Performs declaration-level algebraic canonicalization of a \code{jaba_graph} without row expansion, exposing the 5-slot GLLVAM structure and capability checks shared across \code{jaba.torch} and other backends.
}
