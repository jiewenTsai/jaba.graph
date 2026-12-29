\name{graph_symmetries}
\alias{graph_symmetries}
\alias{print.jaba_symmetries}
\alias{align_draws}
\title{Detect Posterior Symmetries and Align Multi-Chain MCMC Draws}
\usage{
graph_symmetries(g)

\method{print}{jaba_symmetries}(x, ...)

align_draws(
  g,
  draws,
  chains = 1L,
  log_post = NULL,
  max_iter = 5L,
  symmetries = NULL
)
}
\arguments{
\item{g}{A \code{jaba_graph} object created by \code{\link{jaba_graph}}.}

\item{x}{A \code{jaba_symmetries} object returned by \code{graph_symmetries()}.}

\item{...}{Not used.}

\item{draws}{Either a 2D numeric matrix (\code{total_draws x P}, with chains stacked sequentially in rows) or a 3D numeric array (\code{[iter, chain, par]}).}

\item{chains}{Number of equal-length chains stacked in \code{draws} (ignored when \code{draws} is a 3D array), or an integer vector of length \code{nrow(draws)} giving each row's chain index.}

\item{log_post}{Optional numeric vector of log-posterior values (one per draw) used to pick the reference draw; when \code{NULL}, a representative draw from chain 1 is used.}

\item{max_iter}{Maximum number of Stephens / Procrustes / sign-alignment iterations (default \code{5L}).}

\item{symmetries}{Optional precomputed \code{graph_symmetries()} result. When \code{NULL}, computed via \code{graph_symmetries(g)}.}
}
\value{
\code{graph_symmetries()} returns an object of class \code{jaba_symmetries}, a list of detected symmetry group descriptors (\code{"permute"}, \code{"procrustes"}, and \code{"sign"}).

\code{align_draws()} returns an aligned numeric matrix or 3D array with the same dimensions and \code{dimnames} as \code{draws}, carrying an \code{"alignment"} attribute with \code{n_groups}, \code{groups}, \code{n_swapped_draws}, \code{n_chain_flips}, and \code{summary}.
}
\description{
A symmetry is a rewrite of the unknown variables under which the log joint density of the graph stays the same. \code{graph_symmetries()} proposes rewrites from the statements of a \code{\link{jaba_graph}}: the labels of a discrete class and exchangeable parallel components (\code{"permute"}), an orthogonal rotation or reflection of two matrices (\code{"procrustes"}), and the sign of a factor with its loadings, paths and covariances (\code{"sign"}). It evaluates \code{\link{ir_logjoint}} before and after each one at two points, and keeps those that change nothing. When the density cannot be evaluated, no symmetry is reported. The time is that of a few evaluations, and grows with the number of rows.

\code{align_draws()} resolves detected symmetries across MCMC draws and chains using an exact Hungarian linear sum assignment solver with Stephens (2000) iterative relabeling, orthogonal Procrustes alignment, and coupled factor sign-flipping. Absent or unmonitored parameters are silently skipped.
}
\seealso{
\code{\link{jaba_graph}}
}
