# Graph rewrite: put the `<-` lines into the lines that read them. Returns the function that rewrites an expression.
#
# This works on the lines as the user wrote them, where `eta <- X %*% b` has no index: the index of the reader moves to
# the vectors inside. For the compiled rows, where every line has its loop, see ir_inline_expr().
graph_inliner <- function(g, dims = lapply(graph_size(g), `[[`, "dim")) {
  nodes <- g$nodes
  data <- g$data
  det_nodes <- names(nodes)[vapply(nodes, \(x) x$op == "<-", logical(1))]
  if (length(det_nodes) == 0L) return(function(e) e)

  det_map <- list()
  bare_so_far <- list()
  for (dn in det_nodes) {
    rhs1 <- graph_substitute(nodes[[dn]]$rhs, det_map)
    rhs <- if (length(bare_so_far) > 0L) graph_substitute(rhs1, bare_so_far) else rhs1
    d_dim <- dims[[dn]] %||% 1L
    det_map[[dn]] <- local({
      r_expr <- rhs
      d_len <- prod(d_dim)
      function(ix) {
        push_ix <- function(e) {
          if (is.name(e)) {
            nm <- as.character(e)
            if (nm %in% names(dims) && !anyNA(dims[[nm]]) && prod(dims[[nm]]) == d_len && d_len > 1L) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            if (nm %in% names(data) && length(data[[nm]]) == d_len && d_len > 1L) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            return(e)
          }
          if (!is.call(e) || identical(e[[1L]], as.name("["))) return(e)
          if (identical(e[[1L]], as.name("%*%"))) {
            return(as.call(c(list(as.name("["), e), ix)))
          }
          as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (missing(a)) quote(expr = ) else push_ix(a))))
        }
        push_ix(r_expr)
      }
    })
    bare_so_far[[dn]] <- rhs
  }

  function(e) {
    e1 <- graph_substitute(e, det_map[det_nodes])
    graph_substitute(e1, bare_so_far)
  }
}

# Replace names by expressions. An entry that is a function takes the index: v[i] becomes map$v(list(i))
graph_substitute <- function(expr, env_map) {
  if (is.name(expr)) {
    nm <- as.character(expr)
    if (nm %in% names(env_map) && !is.function(env_map[[nm]])) return(env_map[[nm]])
    return(expr)
  }
  if (!is.call(expr)) return(expr)
  if (identical(expr[[1L]], as.name("[")) && is.name(expr[[2L]])) {
    nm <- as.character(expr[[2L]])
    if (nm %in% names(env_map) && is.function(env_map[[nm]])) {
      ix <- as.list(expr)[-(1:2)]
      ix <- lapply(ix, graph_substitute, env_map = env_map)
      return(env_map[[nm]](ix))
    }
  }
  # The name of the function stays: a variable may be called phi, and pnorm() becomes phi()
  as.call(c(expr[[1L]], lapply(as.list(expr)[-1L], function(a) if (missing(a)) quote(expr = ) else graph_substitute(a, env_map))))
}
