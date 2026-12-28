\name{graph_gllvam_spec}
\alias{graph_gllvam_spec}
\title{Export a certified GLLVAM \code{jaba_graph} to JSON Schema v1.0 and binary Fortran-order data}
\usage{
graph_gllvam_spec(g, out_dir = NULL, allow_3pl = TRUE)
}
\arguments{
\item{g}{A \code{jaba_graph} object returned by \code{\link{jaba_graph}}.}
\item{out_dir}{Optional directory path where \code{spec.json} and \code{data.bin} are written. When \code{NULL}, returns the in-memory specification without writing files.}
\item{allow_3pl}{Logical; whether to certify 3PL guessing link expressions.}
}
\value{
A list containing \code{spec}, \code{view}, and (when \code{out_dir} is supplied) \code{spec_path} and \code{bin_path}.
}
\description{
Produces a language-agnostic JSON Schema v1.0 specification and lossless little-endian binary
data pack (\code{order = "F"}) from \code{\link{graph_gllvam_view}} for external inference backends
such as \pkg{jaba.torch}.
}
