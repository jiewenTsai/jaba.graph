# Origin check of condition_out(). A conditioned variable (theta) has no distribution; each of its values can shift by
# itself, and its scale is 1.
# When the item parameters shift together and theta can absorb it in every line, their origin is not fixed. For the
# equations and how they are solved see R/graph_origin.R

# Returns list(loose = the nodes that move with v, fixed if there are none; line = the line that cannot be read)
#
# While the graph is being changed, it is not yet said how other variables will be treated; those whose prior has unknown
# parameters (raters r ~ normal(0, sr)) are taken as if they will be integrated out
graph_origin_free_of <- function(g, v) {
  size <- graph_size(g)
  open <- setdiff(graph_unknown(g), graph_handled(g))
  random <- Filter(\(u) prod(size[[u]]$dim) > 1 && length(intersect(graph_roots(g, g$nodes[[u]]$rhs), graph_unknown(g))) > 0L, open)
  o <- origin_of_graph(g, c(graph_with(g, "integrate_out"), random))
  if (length(o$unread) > 0L) return(list(line = o$unread[[1L]]))
  for (f in origin_free(o)) {
    m <- origin_describe(o, f)
    if (v %in% m$moves$node) return(list(loose = unique(c(setdiff(m$moves$node, v), m$latent))))
  }
  list()
}

# Split the elements of v into blocks; one block uses one shift: when two persons each have a row that reads the same
# things except for v (the same item), their shifts must be equal.
# So complete data have only one block, and there is no need for one unknown per person. Returns the block of each element
origin_blocks <- function(o, v, rows) {
  ir <- o$ir
  id <- origin_row_id(o, rows, v)
  from <- seq_along(rows)
  at <- rows
  link <- list()
  # Which elements of v each row reads, through computed nodes
  while (length(at) > 0L) {
    up <- ir_neighbours(ir, at, "up", with_from = TRUE)
    from <- rep(from, up$n)
    el <- match(up$to, ir$def[[v]])
    link <- c(link, list(cbind(from, el)[!is.na(el), , drop = FALSE]))
    on <- is.na(el) & !ir$row_stoch[up$to]
    from <- from[on]
    at <- up$to[on]
  }
  link <- do.call(rbind, link)
  n <- length(ir$def[[v]])
  root <- ir_groups(n + max(id), link[, 2L], n + id[link[, 1L]])[seq_len(n)]
  match(root, unique(root))
}

# Row ids: rows that read the same things except for v have the same id
origin_row_id <- function(o, rows, v) {
  ir <- o$ir
  number <- \(x) match(x, unique(x))
  known <- list()
  of_decl <- function(k) {
    name <- as.character(k)
    if (!is.null(known[[name]])) return(known[[name]])
    d <- ir$decls[[k]]
    use <- origin_used(o, k)
    cols <- lapply(use$refs, \(r) {
      if (r$var == v || r$bare) return(NULL)
      axes <- lapply(r$axes, \(a) if (is.list(a)) a$which else a %||% seq_len(d$n_rows))
      if (any(vapply(r$axes, \(a) is.null(a) || is.list(a), NA))) return(do.call(paste, axes))
      el <- ir_linear_index(axes, ir$vars[[r$var]]$dims)
      def <- ir$def[[r$var]]
      if (is.null(def)) return(if (ir$vars[[r$var]]$data) ir$inputs[[r$var]][el] else el)
      up <- def[el]
      if (anyNA(up) || any(ir$row_stoch[up])) return(el)
      out <- character(length(up))
      for (j in unique(ir$row_decl[up])) {
        w <- ir$row_decl[up] == j
        out[w] <- paste(j, of_decl(j)[up[w] - ir$gid0[j]])
      }
      out
    })
    cols <- c(Filter(Negate(is.null), cols), lapply(use$index, \(i) d$grid[, i]))
    out <- if (length(cols) == 0L) rep(1L, d$n_rows) else number(do.call(paste, cols))
    known[[name]] <<- out
    out
  }
  out <- character(length(rows))
  for (k in unique(ir$row_decl[rows])) {
    w <- ir$row_decl[rows] == k
    out[w] <- paste(k, of_decl(k)[rows[w] - ir$gid0[k]])
  }
  number(out)
}

# The references and row numbers that the expressions of a declaration really use. When an index is already computed, the
# references inside it (the person[n] of theta[person[n]]) do not count
origin_used <- function(o, k) {
  d <- o$ir$decls[[k]]
  code <- origin_code(o, k)
  refs <- attr(code, "refs")
  at <- integer()
  index <- character()
  walk <- function(e) {
    if (is.name(e)) index <<- union(index, intersect(as.character(e), d$index_names))
    if (!is.call(e)) return()
    if (!identical(e[[1L]], as.name(".ref"))) {
      for (x in as.list(e)[-1L]) if (!identical(x, quote(expr = ))) walk(x)
      return()
    }
    at <<- union(at, e[[2L]])
    for (a in seq_along(refs[[e[[2L]]]]$axes)) {
      x <- e[[a + 2L]]
      if (is.null(refs[[e[[2L]]]]$axes[[a]]) && !identical(x, quote(expr = ))) walk(x)
    }
  }
  for (e in code) walk(e)
  list(refs = refs[at], index = index)
}

# In an expression, an element of v is the symbol of its block
origin_block_of <- function(o, v, el) {
  block <- o$block[[v]][el]
  if (any(block != block[1L])) origin_split(block)
  o$touched <- TRUE
  i <- origin_symbol(o, sprintf("%s in block %d", v, block[1L]), "par")
  o$place[[as.character(i)]] <- list(v = v, el = block[1L])
  origin_one(o, i)
}

# One symbol per block is correct only if what stands in front of v is a fixed number and not 0 (condition_out() also
# accepts only this kind)
origin_check_conditioned <- function(o, eqs) {
  own <- names(Filter(\(p) p$v %in% o$conditioned, o$place))
  if (isTRUE(o$touched) && !any(own %in% unlist(lapply(eqs, names)))) origin_unread("`%s` is multiplied by 0", o$conditioned[1L])
  for (g in eqs) {
    slope <- g[intersect(names(g), own)]
    if (any(as.integer(own) %in% origin_ids(o, unlist(lapply(g, names)))) || !all(vapply(slope, \(p) identical(names(p), "1"), NA))) {
      origin_unread("the coefficient of `%s` is not a fixed number", o$conditioned[1L])
    }
  }
}
