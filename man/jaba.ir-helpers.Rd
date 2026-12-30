\name{jaba.graph-helpers}
\alias{\%||\%}
\alias{dsl_dists}
\alias{dsl_dist_table}
\alias{ir_decl_rows}
\alias{ir_dist_args}
\alias{ir_elementwise_bracket}
\alias{ir_est_elems}
\alias{ir_fun_env}
\alias{ir_n_rows}
\alias{ir_row_elems}
\alias{ordered_blocks}
\alias{value_tr}
\alias{ir_dist_support}
\alias{ir_from_free}
\alias{ir_in_open_support}
\alias{ir_inline_expr}
\alias{ir_linear_form}
\alias{ir_log_jacobian}
\alias{ir_rasch_trait}
\alias{ir_scale_trait}
\alias{ir_to_free}
\alias{ir_unit_labels}
\alias{ir_unknown_vars}
\alias{ir_var_support}
\alias{ir_var_transform}
\title{Low-Level DSL, Graph IR, Layer, and AST Lowering Helpers}
\description{
Exported Layer 1 compiler helpers consumed by the engine packages (\pkg{jaba.rcpp}, \pkg{jaba.torch} and \pkg{jaba.nuts}).
They are exported so that those packages can call them, and are not part of the interface for writing models: their arguments may change between versions. The comments above each function in the source say what it takes and returns.
}
\keyword{internal}
