# Values of the deterministic rows of an IR, to check what the DSL writes
ir_calculate <- function(ir, rows, values = ir$values) {
  rows <- unique(rows)
  rows <- rows[!ir$row_stoch[rows]]
  if (length(rows) == 0) return(values)
  rows <- rows[ir_topo_order(ir, rows)]
  fun_env <- ir_fun_env()
  env <- list2env(c(ir$inputs[setdiff(names(ir$inputs), names(values))], values), parent = fun_env)
  for (g in rows) {
    k <- ir$row_decl[g]
    d <- ir$decls[[k]]
    index <- as.list(as.data.frame(d$grid[g - ir$gid0[k], , drop = FALSE]))
    val <- eval(d$rhs, index, env)
    x <- env[[d$target]]
    x[ir_row_elems(ir, g)] <- as.vector(val)
    assign(d$target, x, envir = env)
  }
  for (v in names(values)) values[[v]] <- env[[v]]
  values
}
