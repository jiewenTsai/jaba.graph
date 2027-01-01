# Pure IR planning and initialization tools, moved up from jaba.torch 0.8.0/R/ir_plan.R (zero dependence on RTMB / torch /
# C++)

# The non-empty arguments of a call (for example the upper bound left empty in T(dnorm(0, 1), 0, ))
ir_call_args <- function(e) {
  args <- as.list(e)[-1L]
  if (length(args) == 0L) return(args)
  args[as.character(args) != ""]
}

# Unknown variables that have a prior and affect the data but are not (completely) observed (in the order in which their
# declarations appear)
ir_unknown_vars <- function(ir, data_names = names(ir$inputs)) {
  rows <- which(ir$row_stoch & !ir$row_obs)
  rows <- rows[order(ir$row_decl[rows], rows)]
  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  vars <- unique(target_of[ir$row_decl[rows]])
  # Going up once from the data rows shows which variables affect the data
  obs <- which(ir$row_obs)
  reach <- logical(ir_n_rows(ir))
  reach[c(obs, ir_ancestors(ir, obs))] <- TRUE
  affects <- vapply(vars, \(v) any(reach[ir_var_rows(ir, v)]) || any(reach[ir_var_readers(ir, v)]), logical(1))
  vars <- vars[affects]
  partly <- intersect(vars, data_names)
  leaf_only <- vapply(partly, \(v) {
    miss <- ir_latent_rows(ir, v)
    if (length(miss) == 0L) return(FALSE)
    below <- ir_dependents(ir, miss, through_stoch = TRUE, self = FALSE)
    if (length(below) > 0L) below <- below[!ir$row_stoch[below] | ir_row_dist(ir, below) != "dinterval"]
    !any(ir$row_obs[below])
  }, logical(1))
  setdiff(vars, partly[leaf_only])
}

# Unit labels: the connected components of latent nodes linked through deterministic nodes and data (union-find)
ir_unit_labels <- function(ir, latent, marginalize = character(), idx = NULL) {
  if (is.null(idx)) idx <- lapply(stats::setNames(latent, latent), \(v) ir_est_elems(ir, v))
  n_g <- ir_n_rows(ir)
  elem_gid <- integer(0)
  elem_name <- character(0)
  for (v in latent) {
    el <- idx[[v]]
    g <- ir$def[[v]][el] %||% rep(NA_integer_, length(el))
    g[!is.na(g) & !ir$row_stoch[g]] <- NA_integer_
    elem_gid <- c(elem_gid, g)
    elem_name <- c(elem_name, ir_elem_names(ir, v, el))
  }
  z_gid <- if (length(marginalize) > 0L) ir_var_rows(ir, marginalize) else integer(0)
  seeds <- unique(c(elem_gid[!is.na(elem_gid)], z_gid))
  if (length(seeds) == 0L) {
    return(list(unit_gid = rep(NA_integer_, n_g), n_unit = 0L, elem_unit = integer(0),
      elem_name = character(0), elem_gid = integer(0), unit_nodes = character(0),
      unit_of_node = integer(0), node_gid = integer(0)))
  }
  labeled <- logical(n_g)
  labeled[ir_dependents(ir, seeds)] <- TRUE
  passes <- labeled & (!ir$row_stoch | seq_len(n_g) %in% seeds)
  e <- ir$edges[passes[ir$edges$from], , drop = FALSE]
  root <- ifelse(labeled, ir_groups(n_g, e$from, e$to), NA_integer_)
  unit_root <- unique(root[c(elem_gid, z_gid)])
  unit_root <- unit_root[!is.na(unit_root)]
  unit_gid <- match(root, unit_root)
  z_names <- if (length(marginalize) > 0L) ir_row_names(ir, z_gid) else character(0)
  seed_name <- c(elem_name, z_names)
  seed_gid <- c(elem_gid, z_gid)
  list(unit_gid = unit_gid, n_unit = length(unit_root), elem_unit = unit_gid[elem_gid], elem_name = elem_name,
    elem_gid = elem_gid, unit_nodes = seed_name, unit_of_node = unit_gid[seed_gid], node_gid = seed_gid)
}

# Expand sum / prod / inprod / .lse over constant ranges into term-by-term operations
ir_expand_ranges <- function(e, env = emptyenv()) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_expand_ranges(e[[i]], env)
  }
  fn <- as.character(e[[1L]])[1L]
  if (fn == "inprod" && length(e) == 3L) {
    e <- call("sum", call("*", e[[2L]], e[[3L]]))
    fn <- "sum"
  }
  if (!fn %in% c("sum", "prod", ".lse") || length(e) != 2L) return(e)
  arg <- e[[2L]]
  ranges <- list()
  multi_range <- FALSE
  is_range <- \(x) is.call(x) && identical(x[[1L]], as.name(":"))
  collect <- function(x) {
    if (!is.call(x)) return(invisible())
    if (is_range(x)) {
      ranges[[length(ranges) + 1L]] <<- x
      return(invisible())
    }
    if (identical(x[[1L]], as.name("[")) && sum(vapply(as.list(x)[-(1:2)], is_range, logical(1))) > 1L) {
      multi_range <<- TRUE
    }
    for (a in ir_call_args(x)) collect(a)
  }
  collect(arg)
  if (length(ranges) == 0L || multi_range) return(e)
  if (length(unique(vapply(ranges, \(r) paste(deparse(r), collapse = ""), character(1)))) > 1L) return(e)
  vals <- lapply(ranges, \(r) tryCatch(eval(r, env), error = function(err) NULL))
  ok <- all(vapply(vals, \(v) is.numeric(v) && length(v) > 0L && length(v) <= 200L, logical(1)))
  if (!ok || !all(vapply(vals, \(v) identical(as.numeric(v), as.numeric(vals[[1L]])), logical(1)))) return(e)
  replace_range <- function(x, v) {
    if (!is.call(x)) return(x)
    if (identical(x[[1L]], as.name(":"))) return(as.integer(v))
    as.call(c(list(x[[1L]]), lapply(as.list(x)[-1L], replace_range, v = v)))
  }
  terms <- lapply(vals[[1L]], \(v) replace_range(arg, v))
  if (fn == ".lse") return(as.call(c(list(as.name(".lse_n")), terms)))
  op <- if (fn == "sum") "+" else "*"
  if (length(terms) == 1L) terms[[1L]] else Reduce(\(acc, t) call(op, acc, t), terms[-1L], terms[[1L]])
}

# The groups of 1:n connected by edges: for each point, the smallest number in its group
ir_groups <- function(n, from, to) {
  root <- seq_len(n)
  repeat {
    a <- root[from]
    b <- root[to]
    open <- a != b
    if (!any(open)) return(root)
    from <- from[open]
    to <- to[open]
    hi <- pmax(a, b)[open]
    lo <- pmin(a, b)[open]
    o <- order(hi, lo)
    first <- o[!duplicated(hi[o])]
    root[hi[first]] <- lo[first]
    while (!identical(up <- root[root], root)) root <- up
  }
}

ir_row_names <- function(ir, rows) {
  out <- character(length(rows))
  for (k in unique(ir$row_decl[rows])) {
    at <- which(ir$row_decl[rows] == k)
    out[at] <- ir_node_names(ir$decls[[k]])[rows[at] - ir$gid0[k]]
  }
  out
}
