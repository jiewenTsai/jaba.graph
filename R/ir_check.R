# The invariants of the IR (checked at the end of ir_compile() and by ir_validate()):
#   no cycle between elements; edges equal the "definitions" joined to the "reads"; all elements that are read exist; each
#   element is defined only once;
#   a scalar row takes only scalar parameters
# Everything is computed with vectors, about 0.2 seconds for two hundred thousand rows

# Cycles between elements. Look only at edges that can form a cycle: within one declaration, or within a strongly
# connected component at the declaration level.
# A long chain that reads itself (x[t] reads x[t - 1]) is not peeled level by level: first see whether it is monotone
# along some axis; if it is, there is no cycle
ir_check_cycles <- function(ir) {
  from <- ir$edges$from
  to <- ir$edges$to
  if (length(from) == 0L) return(invisible(TRUE))
  bad <- which(from == to)
  if (length(bad) > 0L) {
    # A row with a custom log-likelihood may read its own observed value
    dist <- vapply(ir$decls, `[[`, character(1), "dist")[ir$row_decl[to[bad]]]
    bad <- bad[!(dist %in% "dloglik" & ir$row_obs[to[bad]])]
    if (length(bad) > 0L) ir_stop_cycle(ir, to[bad[1]])
    keep <- from != to
    from <- from[keep]
    to <- to[keep]
  }
  n_decl <- length(ir$decls)
  inside <- function(f, t) {
    kf <- ir$row_decl[f]
    kt <- ir$row_decl[t]
    u <- !duplicated(kf * (n_decl + 1) + kt) & kf != kt
    comps <- scc_topo(n_decl, kf[u], kt[u])
    id <- rep(seq_along(comps), lengths(comps))[order(unlist(comps))]
    id[kf] == id[kt]
  }
  keep <- inside(from, to)
  if (!any(keep) || all(from[keep] < to[keep]) || all(from[keep] > to[keep])) return(invisible(TRUE))
  from <- from[keep]
  to <- to[keep]
  # The positions of the left-hand elements on each axis: when one axis is monotone, only the edges that are equal on that
  # axis can form a cycle
  n_axis <- max(vapply(ir$decls, \(d) length(d$refs[[1]]$axes), integer(1)))
  for (a in rev(seq_len(n_axis))) {
    pos <- unlist(lapply(ir$decls, \(d) {
      ax <- if (length(d$refs[[1]]$axes) >= a) d$refs[[1]]$axes[[a]]
      if (is.null(ax) || is.list(ax)) rep(NA_integer_, d$n_rows) else ax
    }), use.names = FALSE)
    step <- pos[to] - pos[from]
    if (anyNA(step) || !(all(step >= 0L) || all(step <= 0L))) next
    from <- from[step == 0L]
    to <- to[step == 0L]
    if (length(from) == 0L) return(invisible(TRUE))
  }
  keep <- inside(from, to)
  if (!any(keep)) return(invisible(TRUE))
  left <- ir_peel(from[keep], to[keep])
  if (length(left) > 0L) ir_stop_cycle(ir, left[1], from[keep], to[keep], left)
  invisible(TRUE)
}

# Remove the rows without a parent level by level; returns those that cannot be removed (on a cycle or downstream of one).
# Each step touches only the children of the current level
ir_peel <- function(from, to) {
  nodes <- unique(c(from, to))
  f <- match(from, nodes)
  t <- match(to, nodes)
  n <- length(nodes)
  o <- order(f)
  kid <- t[o]
  n_kid <- tabulate(f, n)
  start <- cumsum(c(0L, n_kid))
  indeg <- tabulate(t, n)
  gone <- indeg == 0L
  front <- which(gone)
  while (length(front) > 0L) {
    k <- kid[sequence(n_kid[front], start[front] + 1L)]
    if (length(k) == 0L) break
    u <- unique(k)
    indeg[u] <- indeg[u] - tabulate(match(k, u), length(u))
    front <- u[indeg[u] == 0L]
    gone[front] <- TRUE
  }
  nodes[!gone]
}

# Error message for a cycle: go up along the parents until one repeats, and list the elements on the cycle
ir_stop_cycle <- function(ir, g, from = g, to = g, left = g) {
  path <- g
  repeat {
    up <- from[to == path[length(path)] & from %in% left]
    if (length(up) == 0L) break
    if (up[1] %in% path) {
      path <- c(path[match(up[1], path):length(path)], up[1])
      break
    }
    path <- c(path, up[1])
  }
  nm <- vapply(if (length(unique(path)) == 1L) path[1] else rev(path), \(r) ir_row_name(ir, r), character(1))
  if (length(nm) > 6L) nm <- c(nm[1:5], "...", nm[length(nm)])
  what <- if (length(nm) == 1L) {
    sprintf("`%s` depends on itself", nm)
  } else {
    sprintf("these elements depend on each other in a cycle: %s", paste(nm, collapse = " -> "))
  }
  dyn <- any(vapply(ir$decls[unique(ir$row_decl[path])], \(d) any(vapply(d$refs[-1], \(r) {
    r$var == d$target && !r$bare && any(vapply(r$axes, is.null, logical(1)))
  }, logical(1))), logical(1)))
  stop(sprintf(paste0("jaba: %s. Such a model has no joint density; let every element depend only on earlier ones ",
    "(for example x[t] on x[t - 1]) or write the joint distribution (multi_normal())%s"), what,
  if (dyn) ". An index that is not known in advance counts as reading the whole axis" else ""), call. = FALSE)
}

# A row of one number cannot take an argument that is a vector: dnorm(b * x[1:n], 1) reads the whole vector in every
# row, and an engine would recycle it or shift the rows.
# Only the inside of elementwise functions is checked; inprod(), sum(), matrix products and the like take vectors and
# are not looked into. Densities whose row is a vector or a matrix (out) and registered ones are not checked;
# arguments that take a vector (vec) do not count
ir_check_scalar_rows <- function(ir) {
  for (d in ir$decls) {
    if (d$type == "stoch" && (is.null(dist_spec[[d$dist]]) || dist_spec[[d$dist]]$out != "scalar")) next
    lhs <- d$refs[[1]]
    if (lhs$bare && prod(ir$vars[[lhs$var]]$dims) > 1) next
    if (any(vapply(lhs$axes, \(ax) is.null(ax) || (is.list(ax) && any(lengths(ax) > 1L)), logical(1)))) next
    args <- if (d$type == "stoch") {
      a <- ir_dist_args(d)
      a[setdiff(names(a), dist_spec[[d$dist]]$vec)]
    } else {
      list(d$rhs)
    }
    all_args <- if (d$type == "stoch") as.list(d$rhs)[-1] else list(value = d$rhs)
    asts <- NULL
    walk <- function(e) {
      if (is.name(e)) {
        v <- as.character(e)
        x <- ir$vars[[v]]
        if (!v %in% d$index_names && !is.null(x) && prod(x$dims) > 1) return(v)
        return(NULL)
      }
      if (!is.call(e) || !is.name(e[[1]])) return(NULL)
      fn <- as.character(e[[1]])
      if (fn == "[") {
        idx <- as.list(e)[-(1:2)]
        wide <- vapply(idx, \(ix) identical(ix, quote(expr = )) || (is.call(ix) && identical(ix[[1]], as.name(":"))), logical(1))
        if (!any(wide)) return(NULL)
        if (is.null(asts)) asts <<- unlist(lapply(all_args[!startsWith(names(all_args), ".")], ir_index_refs), recursive = FALSE)
        r <- d$refs[-1][[which(vapply(asts, identical, logical(1), e))[1]]]
        dims <- ir$vars[[r$var]]$dims
        big <- vapply(which(wide), \(a) if (is.null(r$axes[[a]])) dims[a] > 1 else any(lengths(r$axes[[a]]) > 1L), logical(1))
        return(if (any(big)) deparse1(e))
      }
      if (!fn %in% dsl_elementwise || fn == "log_mix_k") return(NULL)
      for (a in as.list(e)[-1]) {
        hit <- walk(a)
        if (!is.null(hit)) return(hit)
      }
      NULL
    }
    for (a in args) {
      hit <- walk(a)
      if (!is.null(hit)) {
        stop(sprintf(paste0("jaba: `%s` gives several values where every row of `%s` needs one: %s. ",
          "Index it with the loop variable (x[i]), or reduce it with sum() or inprod()"), hit, d$target, deparse1(d$code)),
        call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

# An unknown variable of which the model defines only a part: stop when an element is read that no statement defines and
# that has no value in inits
ir_check_defined <- function(ir, inits = list()) {
  for (v in names(ir$def)) {
    x <- ir$vars[[v]]
    none <- is.na(ir$def[[v]])
    if (x$data || all(none) || !any(none)) next
    given <- inits[[v]]
    if (!is.null(given) && identical(as.integer(dim(given) %||% length(given)), x$dims)) none <- none & is.na(as.vector(given))
    at <- which(ir$reads$var == v)
    at <- at[none[ir$reads$elem[at]]]
    if (length(at) == 0L) next
    how <- if (any(ir$row_stoch[ir$def[[v]]], na.rm = TRUE)) "has no prior" else "never defined"
    stop(sprintf("jaba: %s is used in the model but %s, unlike other elements of `%s`: %s",
      ir_elem_names(ir, v, ir$reads$elem[at[1]]), how, v,
      deparse1(ir$decls[[ir$row_decl[ir$reads$row[at[1]]]]]$code)), call. = FALSE)
  }
  invisible(TRUE)
}

# Do not check again when the graph has not changed: note the fields that were checked and compare them with identical()
# next time. For the same object only the address is compared, which takes no time
ir_graph_fields <- c("decls", "vars", "order", "gid0", "def", "reads", "edges", "row_decl", "row_stoch", "row_obs")

ir_graph_checked <- function(ir) {
  if (is.environment(ir$cache)) assign("checked", unclass(ir)[ir_graph_fields], envir = ir$cache)
  invisible(TRUE)
}

# Does the row-level graph agree with the declarations?
ir_check_graph <- function(ir, reads = TRUE) {
  fail <- function(...) stop("jaba.graph: the IR is damaged: ", sprintf(...), call. = FALSE)
  miss <- setdiff(ir_graph_fields, names(ir))
  if (length(miss) > 0L) fail("it has no %s", paste0("`", miss, "`", collapse = ", "))
  n_rows <- vapply(ir$decls, `[[`, integer(1), "n_rows")
  n <- sum(n_rows)
  if (!identical(as.integer(ir$gid0), c(0L, cumsum(n_rows))[seq_along(n_rows)]) ||
    !identical(as.integer(ir$row_decl), rep(seq_along(n_rows), n_rows)) || length(ir$row_stoch) != n || length(ir$row_obs) != n) {
    fail("the row numbers do not match the statements")
  }
  if (any(ir$row_stoch != rep(vapply(ir$decls, \(d) d$type == "stoch", logical(1)), n_rows)) || any(ir$row_obs & !ir$row_stoch)) {
    fail("the type of some rows does not match their statement")
  }

  # Each element is defined by the row whose left-hand side writes to it, and by only one row
  n_def <- list()
  for (k in seq_along(ir$decls)) {
    d <- ir$decls[[k]]
    el <- ir_ref_elems(d$refs[[1]], ir$vars[[d$target]]$dims, d$n_rows)
    if (anyNA(el$elem) || !identical(ir$def[[d$target]][el$elem], as.integer(ir$gid0[k] + el$row))) {
      fail("`def` of `%s` does not point to the rows that define it", d$target)
    }
    n_def[[d$target]] <- (n_def[[d$target]] %||% 0L) + length(el$elem)
  }
  for (v in names(ir$def)) {
    if (length(ir$def[[v]]) != prod(ir$vars[[v]]$dims) || sum(!is.na(ir$def[[v]])) != (n_def[[v]] %||% 0L)) {
      fail("`def` of `%s` does not point to the rows that define it", v)
    }
  }

  # Reads: they agree with the references of the declarations, and the elements all exist
  rd <- ir$reads
  var_id <- match(rd$var, names(ir$vars))
  size <- vapply(ir$vars, \(x) prod(x$dims), numeric(1))
  off <- cumsum(c(0, size))
  out <- which(is.na(var_id) | is.na(rd$elem) | rd$elem < 1 | rd$elem > size[var_id] | is.na(rd$row) | rd$row < 1 | rd$row > n)
  if (length(out) > 0L) {
    fail("row %s reads element %s of `%s`, which does not exist", rd$row[out[1]], rd$elem[out[1]], rd$var[out[1]])
  }
  if (reads) {
    want <- ir_collect_reads(ir$decls, ir$vars, ir$gid0)
    key <- function(r, id) sort((off[id] + r$elem) * (n + 1) + r$row)
    if (!identical(rd, want) && !identical(key(rd, var_id), key(want, match(want$var, names(ir$vars))))) {
      fail("`reads` does not match the statements")
    }
  }

  # Edges = definitions joined to reads
  def_all <- rep(NA_integer_, off[length(off)])
  for (v in names(ir$def)) {
    o <- off[match(v, names(ir$vars))]
    def_all[o + seq_along(ir$def[[v]])] <- ir$def[[v]]
  }
  src <- def_all[off[var_id] + rd$elem]
  has <- !is.na(src)
  e_key <- function(f, t) sort(as.numeric(f) * (n + 1) + t)
  if (!identical(e_key(ir$edges$from, ir$edges$to), unique(e_key(src[has], rd$row[has])))) {
    fail("`edges` does not match the reads and definitions")
  }

  # Order of computation: each declaration once; a deterministic declaration comes before the deterministic declarations
  # that read it (except within the same strongly connected component)
  if (!identical(sort(as.integer(ir$order)), seq_along(ir$decls))) fail("`order` does not list every statement once")
  kf <- ir$row_decl[ir$edges$from]
  kt <- ir$row_decl[ir$edges$to]
  det <- vapply(ir$decls, \(d) d$type == "determ", logical(1))
  u <- which(kf != kt & !duplicated(kf * (length(ir$decls) + 1) + kt))
  if (length(u) > 0L) {
    comps <- scc_topo(length(ir$decls), kf[u], kt[u])
    comp_of <- rep(seq_along(comps), lengths(comps))[order(unlist(comps))]
    pos <- order(ir$order)
    wrong <- u[det[kf[u]] & det[kt[u]] & comp_of[kf[u]] != comp_of[kt[u]] & pos[kf[u]] > pos[kt[u]]]
    if (length(wrong) > 0L) {
      fail("`order` computes `%s` before `%s`, which it reads", ir$decls[[kt[wrong[1]]]]$target, ir$decls[[kf[wrong[1]]]]$target)
    }
  }
  invisible(TRUE)
}

