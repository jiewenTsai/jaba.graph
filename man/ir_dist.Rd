\name{ir_dist}
\alias{ir_dist}
\title{The record of a distribution}
\description{
What jaba knows about a distribution, in one place, for the engine packages and for authors of new distributions.
Built-in distributions and those of \code{\link{register_distribution}()} have the same kind of record. A distribution here
is a density under its name in the compiled model: \code{normal()} and \code{half_normal()} are both \code{dnorm}, a
registered \code{gumbel()} is \code{d_gumbel}.
}
\usage{
ir_dist(dist)
}
\arguments{
\item{dist}{Name of a distribution in the compiled model, such as \code{"dnorm"}, \code{"dordlogit"} or \code{"d_gumbel"}.
  \code{names(registered_distributions())} lists the registered ones.}
}
\value{
A list. A name that is not known stops with a message. Read a field with \code{[[ ]]}.
\item{args}{Names of the arguments, in order.}
\item{support}{\code{c(lower, upper)} of \code{x}. The two ends of \code{dunif} are its arguments and are not in here.}
\item{discrete}{\code{TRUE} when \code{x} takes whole numbers only.}
\item{classes}{\code{function(a)}: the number of classes \code{K}, when \code{x} takes the values 1 to \code{K}; otherwise
  \code{NULL}. \code{a} is the list of the arguments.}
\item{location, scale}{Expressions in the arguments, or \code{NULL}: \code{x = location + scale * z}, where the distribution
  of \code{z} does not depend on the arguments in them. For example \code{quote(mean)} and \code{quote(1 / rate)}.}
\item{log}{\code{TRUE} when \code{location} and \code{scale} are those of \code{log(x)}, as for \code{dlnorm}.}
\item{vec}{The arguments that take a vector or a matrix, or \code{NULL}.}
\item{out}{What one row holds: \code{"scalar"}, \code{"vector"} or \code{"matrix"}.}
\item{rand}{\code{function(n, a)}: \code{n} draws. For a distribution with \code{vec} it gives one row, and \code{n} is 1.}
\item{mean}{\code{function(n, a)}: the mean, or \code{NULL} when it is not known.}
\item{prob}{\code{function(a)}: the probabilities of the classes 1 to \code{K}, or \code{NULL}.}
\item{bugs}{How BUGS code writes the arguments, when that differs from \code{args}.}
A registered distribution also has \code{logd(x, a)}, the log density, \code{center(a)}, a typical value, and
\code{symmetric}. The log densities of the built-in distributions are not in the record: \code{\link{ir_logjoint}()} is the
reference that the engines are checked against, and it shares nothing with them.
}
\seealso{\code{\link{register_distribution}()} to add a distribution.}
\examples{
ir_dist("dexp")[c("args", "support", "location", "scale")]
ir_dist("dordlogit")[["classes"]](list(eta = 0, cut = c(-1, 1)))
}
\keyword{internal}
