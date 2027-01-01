# Primitives of the scalar / vector bijections for bounds (shared by jaba.graph, jaba and jaba.torch)
ir_to_free <- function(x, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) return(stats::qlogis((x - lo) / (hi - lo)))
  if (is.finite(lo)) return(log(x - lo))
  if (is.finite(hi)) return(log(hi - x))
  x
}

ir_from_free <- function(u, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) return(lo + (hi - lo) * stats::plogis(u))
  if (is.finite(lo)) return(lo + exp(u))
  if (is.finite(hi)) return(hi - exp(u))
  u
}

ir_log_jacobian <- function(u, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) {
    return(log(hi - lo) + stats::plogis(u, log.p = TRUE) + stats::plogis(-u, log.p = TRUE))
  }
  if (is.finite(lo) || is.finite(hi)) return(u)
  rep(0, length(u))
}

# Check whether the values lie strictly inside the open support in IEEE-754 double precision (not collapsed to the
# boundary by floating-point rounding)
ir_in_open_support <- function(x, support) {
  is.finite(x) & is.finite(ir_to_free(x, support))
}

# Evaluate a static bound expression in the constant environment (ir$inputs + ir_fun_env()); returns NULL if it reads
# estimated variables or unknown quantities outside the loop
ir_eval_static_bound <- function(ir, decl, expr, est_vars = character()) {
  if (is.null(expr) || (is.symbol(expr) && !nzchar(as.character(expr)))) return(NULL)
  vars <- all.vars(expr)
  if (any(vars %in% est_vars)) return(list(dynamic = TRUE, values = NULL))
  defined_targets <- unique(vapply(ir$decls, `[[`, character(1), "target"))
  unavail <- setdiff(intersect(vars, defined_targets), names(ir$inputs))
  if (length(unavail) > 0L) return(list(dynamic = TRUE, values = NULL))
  env <- list2env(ir$inputs %||% list(), parent = ir_fun_env())
  idx_used <- intersect(vars, decl$index_names)
  val <- tryCatch({
    if (length(idx_used) == 0L) {
      as.numeric(eval(expr, env))
    } else {
      g_env <- c(as.list(as.data.frame(decl$grid)), list(`[` = ir_elementwise_bracket))
      as.numeric(eval(expr, g_env, env))
    }
  }, error = function(e) NULL)
  if (is.null(val) || length(val) == 0L || anyNA(val)) return(list(dynamic = FALSE, values = NULL))
  list(dynamic = FALSE, values = val)
}

# The static support of variable v (essential support ∩ constant truncation bounds / uniform bounds), and whether it has
# dynamic bounds that depend on parameters
ir_var_support <- function(ir, v, est_vars = NULL) {
  if (is.null(est_vars)) {
    stoch_decls <- Filter(\(d) identical(d$type, "stoch"), ir$decls)
    tgs <- unique(vapply(stoch_decls, `[[`, character(1), "target"))
    obs <- vapply(tgs, \(nm) any(ir$observed[[nm]]), logical(1))
    est_vars <- tgs[!obs]
  }
  rows <- ir_var_rows(ir, v)
  stoch_rows <- rows[ir$row_stoch[rows]]
  ks <- unique(ir$row_decl[stoch_rows])
  if (length(ks) == 0L) {
    return(list(support = c(-Inf, Inf), dynamic_bounds = FALSE, dists = character()))
  }
  dists <- unique(vapply(ks, \(k) ir$decls[[k]]$dist, character(1)))
  sup_mat <- vapply(dists, ir_dist_support, numeric(2))
  lo <- max(sup_mat[1L, ])
  hi <- min(sup_mat[2L, ])
  dyn <- FALSE
  for (k in ks) {
    d <- ir$decls[[k]]
    if (identical(d$dist, "dunif")) {
      da <- ir_dist_args(d)
      b_lo <- ir_eval_static_bound(ir, d, da$min, est_vars)
      b_hi <- ir_eval_static_bound(ir, d, da$max, est_vars)
      if (isTRUE(b_lo$dynamic)) dyn <- TRUE else if (!is.null(b_lo$values)) lo <- max(lo, min(b_lo$values))
      if (isTRUE(b_hi$dynamic)) dyn <- TRUE else if (!is.null(b_hi$values)) hi <- min(hi, max(b_hi$values))
    }
    if (isTRUE(d$truncated)) {
      rl <- as.list(d$rhs)
      b_lo <- ir_eval_static_bound(ir, d, rl[["lower_"]], est_vars)
      b_hi <- ir_eval_static_bound(ir, d, rl[["upper_"]], est_vars)
      if (isTRUE(b_lo$dynamic)) dyn <- TRUE else if (!is.null(b_lo$values)) lo <- max(lo, min(b_lo$values))
      if (isTRUE(b_hi$dynamic)) dyn <- TRUE else if (!is.null(b_hi$values)) hi <- min(hi, max(b_hi$values))
    }
  }
  list(support = c(lo, hi), dynamic_bounds = dyn, dists = dists)
}

# Compute the list of linear index blocks of an ordered variable along the given axis (each block is one strictly
# increasing sequence)
ordered_blocks <- function(dims, axis = NULL) {
  nd <- length(dims)
  ax <- if (is.null(axis)) {
    if (nd == 1L) 1L else 2L
  } else {
    as.integer(axis)
  }
  if (is.na(ax) || ax < 1L || ax > nd) {
    stop(sprintf("jaba: ordered() axis %s is out of range for %dD variable", as.character(ax), nd), call. = FALSE)
  }
  if (dims[ax] < 2L) {
    stop(sprintf("jaba: ordered() needs length >= 2 along axis %d (got %d)", ax, dims[ax]), call. = FALSE)
  }
  if (nd == 1L) return(list(seq_len(dims[1L])))
  other_axes <- setdiff(seq_len(nd), ax)
  grid_other <- expand.grid(lapply(dims[other_axes], seq_len), KEEP.OUT.ATTRS = FALSE)
  strides <- cumprod(c(1L, dims[-nd]))
  k_seq <- seq_len(dims[ax])
  lapply(seq_len(nrow(grid_other)), \(r) {
    base_off <- 1L
    for (ii in seq_along(other_axes)) {
      a_o <- other_axes[ii]
      base_off <- base_off + (grid_other[r, ii] - 1L) * strides[a_o]
    }
    as.integer(base_off + (k_seq - 1L) * strides[ax])
  })
}

# The unified transformation specification for each variable (ir_transform v2): with the intersection of supports,
# dynamic_bounds, the free_mask of fix(), and the ordered blocks
ir_var_transform <- function(ir, v, fix = NULL, ordered = NULL, est_vars = NULL) {
  dims <- ir$vars[[v]]$dims
  n_elem <- prod(dims)
  free_mask <- if (is.null(fix)) rep(TRUE, n_elem) else is.na(as.vector(fix))
  idx <- intersect(ir_est_elems(ir, v), which(free_mask))
  sup_info <- ir_var_support(ir, v, est_vars = est_vars)
  sup <- sup_info$support
  dists <- sup_info$dists
  if (length(dists) > 0L && all(dists %in% c("dwish", "dinvwish"))) {
    blocks <- lapply(ir_node_elems(ir, v), \(pos) {
      p <- round(sqrt(length(pos)))
      lt <- which(lower.tri(diag(p), diag = TRUE))
      list(pos = pos, p = p, lt = lt, dg = which(lt %in% ((seq_len(p) - 1L) * (p + 1L) + 1L)))
    })
    return(list(kind = "pd", support = c(-Inf, Inf), dynamic_bounds = FALSE, free_mask = free_mask,
      info = list(blocks = blocks)))
  }
  if (length(dists) > 0L && all(dists == "ddirch")) {
    return(list(kind = "simplex", support = c(0, 1), dynamic_bounds = FALSE, free_mask = free_mask,
      info = list(blocks = ir_node_elems(ir, v, stoch_only = TRUE))))
  }
  if (!is.null(ordered)) {
    ax <- if (is.list(ordered)) ordered$axis else if (is.numeric(ordered)) as.integer(ordered) else NULL
    blks <- if (is.list(ordered) && !is.null(ordered$blocks)) ordered$blocks else ordered_blocks(dims, axis = ax)
    lo <- if (is.finite(sup[1L])) sup[1L] else -Inf
    return(list(kind = "ordered", support = sup, dynamic_bounds = sup_info$dynamic_bounds, free_mask = free_mask,
      info = list(blocks = blks, axis = ax, positive = isTRUE(lo == 0), lower = lo)))
  }
  kind <- if (identical(sup, c(-Inf, Inf))) {
    "identity"
  } else if (identical(sup, c(0, Inf))) {
    "log"
  } else if (identical(sup, c(0, 1))) {
    "logit"
  } else {
    "bounds"
  }
  list(kind = kind, support = sup, dynamic_bounds = sup_info$dynamic_bounds, free_mask = free_mask,
    info = list(idx = idx, support = sup))
}

