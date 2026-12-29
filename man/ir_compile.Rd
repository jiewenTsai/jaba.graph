\name{ir_compile}
\alias{ir_compile}
\alias{ir_compile_decls}
\alias{dsl_rename_funs}
\title{Compile the jaba Intermediate Representation (IR)}
\description{
Compiles a model AST into the graph-level IR.
}
\usage{
ir_compile(code, data = list(), inits = list())
ir_compile_decls(code, data = list(), inits = list())
dsl_rename_funs(e, in_red = FALSE, strict = TRUE)
}
\arguments{
\item{code}{A quoted \code{\{ ... \}} AST block.}
\item{e}{An R call/expression passed to \code{dsl_rename_funs()}.}
\item{in_red}{Logical; whether \code{e} lies inside a reduction call.}
\item{strict}{Logical; enforce canonical R link function names.}
\item{data}{Named list of data and constants.}
\item{inits}{Named list of starting values.}
}
\section{Checks}{
\code{ir_compile()} stops before any computation when
\itemize{
\item an index is \code{NA}, 0, negative, not a whole number, or larger than the variable;
\item an element depends on itself, directly or through other elements (a chain such as \code{x[t - 1]} is fine);
\item an element is defined twice, or a row reads an element that no row and no data define;
\item a row with one value gets a parameter with several values.
}
The message names the variable and the rows.
}
\value{
An IR object containing declarations, variable table, topological order, row-level dependency graph.
\code{held} is a named list with the positions of the elements held by \code{fix()} in every variable that has some.
}
