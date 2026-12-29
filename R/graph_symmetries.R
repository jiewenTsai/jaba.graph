# Automatic symmetry detection and multi-chain draw alignment for jaba_graph models.
#
# Supports three exact posterior invariance families:
#   1. "permute"    : discrete latent class label-switching (LCA, LPA, GMM, MLCA, MixRasch,
#                     binary class indexers, and exchangeable parallel factor tuples such as MIRT-NC).
#   2. "procrustes" : continuous orthogonal rotation / reflection invariance (unconstrained EFA,
#                     Latent Space IRT / LSIRM with optional anchor centroid centering).
#   3. "sign"       : 1D / factor-wise sign-flipping (constrained-zero EFA, unconstrained 2PL/CFA/SEM,
#                     unfolding GGUM), including coupled structural paths and factor covariance/correlation
#                     matrices.
#
# Zero external package dependencies: uses a pure-R exact O(K^3) Hungarian linear sum assignment solver
# and base::svd().

sym_positive_dists <- c(
  "lognormal", "half_normal", "exponential", "gamma", "inv_gamma", "weibull",
  "half_flat", "pc_sd", "pc_prec", "beta", "beta_proportion", "dirichlet",
  "wishart", "inv_wishart", "lkj_corr"
)

sym_symmetric_dists <- c("normal", "student_t", "double_exponential", "logistic", "flat", "multi_normal")

# Safely evaluate a constant/data expression against g$data and g$model$env
sym_eval <- function(e, g) {
  if (is.null(e)) return(NULL)
  env <- list2env(g$data, parent = g$model$env %||% baseenv())
  tryCatch(eval(e, envir = env), error = function(err) NULL)
}

# Check whether an expression references any stochastic node name
sym_uses_any <- function(e, nms) {
  if (is.null(e) || length(nms) == 0L) return(FALSE)
  any(all.vars(e) %in% nms)
}

# Parse per-node metadata from g$model$expr and g$nodes
sym_node_meta <- function(g) {
  sz <- graph_size(g)
  body <- g$model$expr
  stmts <- if (is.call(body) && identical(body[[1L]], as.name("{"))) as.list(body)[-1L] else list(body)
  parsed_map <- list()
  for (s in stmts) {
    p <- tryCatch(dsl_statement(s, strict = FALSE), error = function(e) NULL)
    if (is.null(p)) next
    nm <- if (!is.null(p$lhs_vars) && length(p$lhs_vars) > 0L) paste(p$lhs_vars, collapse = ", ") else p$name
    if (!is.null(nm) && !is.na(nm)) parsed_map[[nm]] <- p
  }
  out <- lapply(names(g$nodes), function(v) {
    nd <- g$nodes[[v]]
    p <- parsed_map[[v]]
    dist_v <- nd$dist %||% ""
    dims <- as.integer(sz[[v]]$dim)
    # Resolve true element dims for vector/matrix-valued distributions (dirichlet, multi_normal, wishart, inv_wishart, lkj_corr)
    if (!is.null(g$cache$ir) && !is.null(g$cache$ir$vars[[v]])) {
      dims <- as.integer(g$cache$ir$vars[[v]]$dims)
    } else if (!is.null(p) && dist_v %in% c("dirichlet", "multi_normal", "wishart", "inv_wishart", "lkj_corr")) {
      outer_d <- if (!is.null(p$dim)) as.integer(sym_eval(p$dim, g)) else integer(0)
      if (identical(dist_v, "dirichlet")) {
        al_v <- sym_eval(p$args$alpha, g)
        if (!is.null(al_v) && length(al_v) >= 2L) dims <- c(outer_d, length(al_v))
      } else if (identical(dist_v, "multi_normal")) {
        mu_v <- sym_eval(p$args$mu, g)
        D_v <- if (!is.null(mu_v) && length(mu_v) >= 2L) length(mu_v) else {
          cm_v <- sym_eval(p$args$cov %||% p$args$prec %||% p$args$corr, g)
          if (is.matrix(cm_v)) nrow(cm_v) else NA_integer_
        }
        if (!is.na(D_v) && D_v >= 2L) dims <- c(outer_d, as.integer(D_v))
      } else if (dist_v %in% c("wishart", "inv_wishart")) {
        S_v <- sym_eval(p$args$Sigma, g)
        if (is.matrix(S_v)) dims <- as.integer(dim(S_v))
      } else if (identical(dist_v, "lkj_corr")) {
        if (length(outer_d) == 1L && outer_d >= 2L) dims <- c(outer_d, outer_d)
      }
    }
    n_el <- prod(dims)
    fix_vals <- NULL
    has_fix <- !is.null(p) && !is.null(p$fix)
    if (has_fix) {
      fv <- sym_eval(p$fix, g)
      if (!is.null(fv)) {
        fv <- as.numeric(fv)
        if (length(fv) == 1L) fv <- rep(fv, n_el)
        if (length(fv) == n_el) {
          if (length(dims) > 1L) dim(fv) <- dims
          fix_vals <- fv
        }
      }
    }
    has_ordered <- !is.null(p) && !is.null(p$ordered)
    ordered_axis <- NA_integer_
    if (has_ordered) {
      ax <- p$ordered$axis
      ordered_axis <- if (is.null(ax)) length(dims) else as.integer(sym_eval(ax, g) %||% length(dims))
    }
    lo_val <- if (!is.null(p) && !is.null(p$lower)) sym_eval(p$lower, g) else NULL
    hi_val <- if (!is.null(p) && !is.null(p$upper)) sym_eval(p$upper, g) else NULL
    has_lower <- !is.null(p) && !is.null(p$lower) && (is.null(lo_val) || any(is.finite(lo_val)))
    has_upper <- !is.null(p) && !is.null(p$upper) && (is.null(hi_val) || any(is.finite(hi_val)))
    list(
      name = v,
      op = nd$op,
      stoch = identical(nd$op, "~"),
      observed = isTRUE(nd$observed),
      dist = nd$dist %||% "",
      dims = dims,
      n_el = n_el,
      rhs = nd$rhs,
      args = if (!is.null(p)) p$args else nd$args,
      has_fix = has_fix,
      fix_vals = fix_vals,
      has_ordered = has_ordered,
      ordered_axis = ordered_axis,
      has_lower = has_lower,
      has_upper = has_upper,
      is_bounded = has_lower || has_upper,
      has_tie = !is.null(p) && !is.null(p$tie),
      mark = nd$mark %||% graph_treated(g)[v]
    )
  })
  names(out) <- names(g$nodes)
  out
}

# Check whether an expression evaluates to all zeros (and uses no stochastic nodes)
sym_is_const_zero <- function(e, g, stoch_names) {
  if (is.null(e)) return(FALSE)
  if (sym_uses_any(e, stoch_names)) return(FALSE)
  val <- sym_eval(e, g)
  !is.null(val) && is.numeric(val) && length(val) > 0L && all(is.finite(val)) && all(abs(val) < 1e-12)
}

# Check whether a matrix expression evaluates to c * I_D (c > 0)
sym_is_isotropic_cov <- function(e, D, g, stoch_names) {
  if (is.null(e) || sym_uses_any(e, stoch_names)) return(FALSE)
  val <- sym_eval(e, g)
  if (!is.matrix(val) || !is.numeric(val) || nrow(val) != D || ncol(val) != D) return(FALSE)
  dg <- diag(val)
  if (!all(is.finite(dg)) || any(dg <= 0)) return(FALSE)
  if (max(abs(dg - dg[1L])) > 1e-10 * max(1, abs(dg[1L]))) return(FALSE)
  off <- val - diag(dg, D)
  max(abs(off)) <= 1e-10 * max(1, abs(dg[1L]))
}

# Check whether a matrix expression evaluates to a diagonal matrix
sym_is_diag_mat <- function(e, D, g, stoch_names) {
  if (is.null(e) || sym_uses_any(e, stoch_names)) return(FALSE)
  val <- sym_eval(e, g)
  if (!is.matrix(val) || !is.numeric(val) || nrow(val) != D || ncol(val) != D) return(FALSE)
  off <- val - diag(diag(val), D)
  max(abs(off)) <= 1e-10 * max(1, max(abs(diag(val))))
}

# Check whether a node has an unconstrained symmetric zero-mean prior
sym_is_zero_mean_unbounded <- function(m, g, stoch_names) {
  if (!m$stoch || m$observed || m$is_bounded || m$has_ordered || m$has_tie) return(FALSE)
  if (!m$dist %in% sym_symmetric_dists) return(FALSE)
  if (identical(m$dist, "flat")) return(TRUE)
  sym_is_const_zero(m$args$mu, g, stoch_names)
}

# Check whether a node has an isotropic zero-mean normal prior across its columns (dim = c(N, D))
sym_is_isotropic_zero_normal <- function(m, g, stoch_names) {
  if (!sym_is_zero_mean_unbounded(m, g, stoch_names)) return(FALSE)
  if (identical(m$dist, "normal")) {
    sd_arg <- m$args$sigma
    if (is.null(sd_arg)) return(FALSE)
    if (!sym_uses_any(sd_arg, stoch_names)) {
      val <- sym_eval(sd_arg, g)
      return(!is.null(val) && is.numeric(val) && length(val) == 1L && is.finite(val) && val > 0)
    }
    # Scalar positive stochastic SD parameter
    if (is.name(sd_arg)) {
      sv <- as.character(sd_arg)
      return(sv %in% stoch_names)
    }
    return(FALSE)
  }
  if (identical(m$dist, "multi_normal")) {
    D <- m$dims[length(m$dims)]
    cov_arg <- m$args$cov %||% m$args$prec
    if (!is.null(cov_arg)) return(sym_is_isotropic_cov(cov_arg, D, g, stoch_names))
    return(FALSE)
  }
  FALSE
}

# Check whether a node's prior and constraints are permutation-symmetric along `axis`
sym_prior_perm_symmetric <- function(m, axis, g, stoch_names) {
  if (!m$stoch || m$observed || m$has_tie) return(FALSE)
  if (m$has_ordered && identical(m$ordered_axis, as.integer(axis))) return(FALSE)
  K <- m$dims[axis]
  if (is.na(K) || K < 2L) return(FALSE)
  # Check fix(): if any elements differ across slices of `axis`, symmetry is broken
  if (m$has_fix) {
    if (is.null(m$fix_vals)) return(FALSE)
    arr <- m$fix_vals
    if (is.null(dim(arr))) {
      if (any(!is.na(arr))) {
        if (anyNA(arr) || length(unique(arr)) > 1L) return(FALSE)
      }
    } else {
      perm_ord <- c(axis, setdiff(seq_along(m$dims), axis))
      ap <- aperm(arr, perm_ord)
      mat <- matrix(ap, nrow = K)
      for (col_j in seq_len(ncol(mat))) {
        col_v <- mat[, col_j]
        if (any(!is.na(col_v))) {
          if (anyNA(col_v) || max(abs(col_v - col_v[1L])) > 1e-12) return(FALSE)
        }
      }
    }
  }
  # Check dirichlet(alpha): all concentration parameters must be equal
  if (identical(m$dist, "dirichlet")) {
    al <- sym_eval(m$args$alpha, g)
    if (!is.null(al) && is.numeric(al) && length(al) > 1L) {
      if (max(abs(al - al[1L])) > 1e-10 * max(1, abs(al[1L]))) return(FALSE)
    }
  }
  # Check other constant data arguments: if an arg has length matching K (or array with axis K) and differs along axis
  for (anm in names(m$args)) {
    if (identical(m$dist, "dirichlet") && anm == "alpha") next
    aexpr <- m$args[[anm]]
    if (is.null(aexpr) || sym_uses_any(aexpr, stoch_names)) next
    val <- sym_eval(aexpr, g)
    if (!is.numeric(val) || length(val) <= 1L) next
    if (is.null(dim(val))) {
      if (length(m$dims) == 1L && length(val) == K && max(abs(val - val[1L])) > 1e-10) return(FALSE)
    } else if (length(dim(val)) == length(m$dims) && dim(val)[axis] == K) {
      ap <- aperm(val, c(axis, setdiff(seq_along(m$dims), axis)))
      mat <- matrix(ap, nrow = K)
      if (any(apply(mat, 2L, function(x) max(abs(x - x[1L])) > 1e-10))) return(FALSE)
    }
  }
  TRUE
}

sym_is_empty <- function(x) missing(x) || is.null(x) || identical(x, quote(expr = ))

# Inline plain deterministic (<-) variable references in an expression
sym_inline_determ <- function(e, meta, depth = 0L) {
  if (depth > 8L || sym_is_empty(e)) return(e)
  if (is.name(e)) {
    v <- as.character(e)
    if (v %in% names(meta) && !meta[[v]]$stoch) {
      return(sym_inline_determ(meta[[v]]$rhs, meta, depth + 1L))
    }
    return(e)
  }
  if (!is.call(e)) return(e)
  parts <- as.list(e)
  if (identical(parts[[1L]], as.name("["))) {
    for (k in seq_along(parts)[-(1:2)]) {
      if (!identical(parts[[k]], quote(expr = ))) {
        parts[[k]] <- sym_inline_determ(parts[[k]], meta, depth + 1L)
      }
    }
    return(as.call(parts))
  }
  for (k in seq_along(parts)[-1L]) {
    if (!identical(parts[[k]], quote(expr = ))) {
      parts[[k]] <- sym_inline_determ(parts[[k]], meta, depth + 1L)
    }
  }
  as.call(parts)
}

# Collect all bracket calls v[i1, i2, ...] inside an expression
sym_collect_brackets <- function(e) {
  out <- list()
  walk <- function(x) {
    if (sym_is_empty(x) || !is.call(x)) return()
    if (identical(x[[1L]], as.name("[")) && is.name(x[[2L]])) {
      ix <- as.list(x)[-(1:2)]
      ix <- ix[!(names(ix) %||% rep("", length(ix))) %in% "drop"]
      out[[length(out) + 1L]] <<- list(var = as.character(x[[2L]]), args = ix, expr = x)
      for (k in seq_along(ix)) if (!identical(ix[[k]], quote(expr = ))) walk(ix[[k]])
      return()
    }
    parts <- as.list(x)
    for (k in seq_along(parts)[-1L]) if (!identical(parts[[k]], quote(expr = ))) walk(parts[[k]])
  }
  walk(e)
  out
}

# ---- Detector 1: Label-Switching & Exchangeable Component Permutations ----

sym_detect_permute <- function(g, meta, stoch_names) {
  groups <- list()

  # All expressions to scan for indexing by discrete class variables (both raw and inlined)
  all_exprs <- lapply(meta, function(m) m$rhs)
  inlined_obs <- lapply(Filter(function(m) m$observed, meta), function(m) sym_inline_determ(m$rhs, meta))
  scan_exprs <- c(all_exprs, inlined_obs)
  all_brackets <- unlist(lapply(scan_exprs, sym_collect_brackets), recursive = FALSE)

  # 1A: categorical() discrete latent class nodes
  for (z in stoch_names) {
    mz <- meta[[z]]
    if (mz$observed || mz$has_fix || !identical(mz$dist, "categorical")) next
    prob_arg <- mz$args$p %||% mz$args$logit
    if (is.null(prob_arg)) next

    # Identify probability parameter w and class count K
    w_var <- NULL
    w_axis <- NA_integer_
    K <- NA_integer_
    if (is.name(prob_arg)) {
      cand <- as.character(prob_arg)
      if (cand %in% stoch_names) {
        w_var <- cand
        w_axis <- length(meta[[cand]]$dims)
        K <- meta[[cand]]$dims[w_axis]
      } else {
        val <- sym_eval(prob_arg, g)
        if (is.numeric(val)) K <- length(val)
      }
    } else if (is.call(prob_arg) && identical(prob_arg[[1L]], as.name("[")) && is.name(prob_arg[[2L]])) {
      cand <- as.character(prob_arg[[2L]])
      if (cand %in% stoch_names) {
        ix <- as.list(prob_arg)[-(1:2)]
        empty_ax <- which(vapply(seq_along(ix), function(k) identical(ix[[k]], quote(expr = )) || dsl_is_range(ix[[k]]), logical(1)))
        if (length(empty_ax) == 1L) {
          w_var <- cand
          w_axis <- empty_ax[1L]
          K <- meta[[cand]]$dims[w_axis]
        }
      }
    }

    # Find all parameters indexed by z along some axis
    indexed_members <- list()
    for (br in all_brackets) {
      if (identical(br$var, z) || !br$var %in% stoch_names || meta[[br$var]]$observed) next
      for (ax in seq_along(br$args)) {
        if (identical(br$args[[ax]], quote(expr = ))) next
        a <- br$args[[ax]]
        if (z %in% all.vars(a)) {
          # Direct z or z[...] (not z + 1 which belongs to binary 1B)
          if (is.call(a) && identical(a[[1L]], as.name("+"))) next
          ax_len <- meta[[br$var]]$dims[ax]
          if (is.na(K)) K <- ax_len
          if (!is.na(ax_len) && ax_len == K) {
            key <- paste0(br$var, ":", ax)
            indexed_members[[key]] <- list(var = br$var, kind = "axis", axis = as.integer(ax), dims = meta[[br$var]]$dims)
          }
        }
      }
    }

    if (is.na(K) || K < 2L) next

    # Validate symmetry on w_var and all indexed_members
    members <- list()
    ok <- TRUE
    if (!is.null(w_var)) {
      if (!sym_prior_perm_symmetric(meta[[w_var]], w_axis, g, stoch_names)) {
        ok <- FALSE
      } else {
        members[[paste0(w_var, ":", w_axis)]] <- list(
          var = w_var, kind = "axis", axis = as.integer(w_axis), dims = meta[[w_var]]$dims
        )
      }
    }
    if (ok) {
      for (key in names(indexed_members)) {
        mem <- indexed_members[[key]]
        if (!sym_prior_perm_symmetric(meta[[mem$var]], mem$axis, g, stoch_names)) {
          ok <- FALSE
          break
        }
        members[[key]] <- mem
      }
    }
    if (!ok || length(members) == 0L) next

    # Include discrete latent z itself
    members[[paste0(z, ":value")]] <- list(var = z, kind = "value", axis = "value", dims = mz$dims)
    groups[[length(groups) + 1L]] <- list(
      type = "permute",
      K = as.integer(K),
      latent = z,
      members = unname(members)
    )
  }

  # 1B: bernoulli() binary latent class z used as 2-class index (e.g. e[item, z[person] + 1])
  for (z in stoch_names) {
    mz <- meta[[z]]
    if (mz$observed || mz$has_fix || !identical(mz$dist, "bernoulli")) next
    indexed_members <- list()
    for (br in all_brackets) {
      if (identical(br$var, z) || !br$var %in% stoch_names || meta[[br$var]]$observed) next
      for (ax in seq_along(br$args)) {
        if (identical(br$args[[ax]], quote(expr = ))) next
        a <- br$args[[ax]]
        # Match z + 1, z[...] + 1, 1 + z[...]
        if (is.call(a) && identical(a[[1L]], as.name("+")) && length(a) == 3L && z %in% all.vars(a)) {
          other <- if (z %in% all.vars(a[[2L]])) a[[3L]] else a[[2L]]
          ov <- sym_eval(other, g)
          if (!is.null(ov) && is.numeric(ov) && length(ov) == 1L && ov == 1) {
            ax_len <- meta[[br$var]]$dims[ax]
            if (!is.na(ax_len) && ax_len == 2L) {
              key <- paste0(br$var, ":", ax)
              indexed_members[[key]] <- list(var = br$var, kind = "axis", axis = as.integer(ax), dims = meta[[br$var]]$dims)
            }
          }
        }
      }
    }
    if (length(indexed_members) == 0L) next

    ok <- TRUE
    for (mem in indexed_members) {
      if (!sym_prior_perm_symmetric(meta[[mem$var]], mem$axis, g, stoch_names)) {
        ok <- FALSE
        break
      }
    }
    if (!ok) next

    # Check z's probability prior symmetry (p = pz / pz[...] with symmetric beta(a, a), or p = 0.5)
    p_arg <- mz$args$p
    logit_arg <- mz$args$logit
    members <- unname(indexed_members)
    if (!is.null(p_arg)) {
      pz_var <- if (is.name(p_arg)) as.character(p_arg) else if (is.call(p_arg) && identical(p_arg[[1L]], as.name("[")) && is.name(p_arg[[2L]])) as.character(p_arg[[2L]]) else NULL
      if (!is.null(pz_var) && pz_var %in% stoch_names) {
        mpz <- meta[[pz_var]]
        if (!identical(mpz$dist, "beta") || mpz$has_fix || mpz$has_ordered || mpz$is_bounded) next
        al <- sym_eval(mpz$args$alpha, g)
        be <- sym_eval(mpz$args$beta, g)
        if (is.null(al) || is.null(be) || any(abs(al - be) > 1e-10)) next
        members[[length(members) + 1L]] <- list(var = pz_var, kind = "complement", axis = "complement", dims = mpz$dims)
      } else {
        pv <- sym_eval(p_arg, g)
        if (is.null(pv) || !is.numeric(pv) || any(abs(pv - 0.5) > 1e-10)) next
      }
    } else if (!is.null(logit_arg) && is.name(logit_arg) && as.character(logit_arg) %in% stoch_names) {
      lv <- as.character(logit_arg)
      if (!sym_is_zero_mean_unbounded(meta[[lv]], g, stoch_names)) next
      members[[length(members) + 1L]] <- list(var = lv, kind = "negate", axis = "negate", dims = meta[[lv]]$dims)
    } else {
      next
    }

    members[[length(members) + 1L]] <- list(var = z, kind = "binary_flip", axis = "value", dims = mz$dims)
    groups[[length(groups) + 1L]] <- list(
      type = "permute",
      K = 2L,
      latent = z,
      members = members
    )
  }

  # 1C: Exchangeable parallel component tuples in commutative * or + chains (e.g. MIRT-NC)
  groups <- c(groups, sym_detect_exchangeable_tuples(g, meta, stoch_names))

  # Post-process: tag exclusive vs shared members and order downstream groups first (for MLCA)
  if (length(groups) > 1L) {
    var_counts <- table(unlist(lapply(groups, function(gr) {
      unique(unlist(lapply(gr$members, function(m) if (!is.null(m$vars)) m$vars else m$var)))
    })))
    groups <- lapply(groups, function(gr) {
      gr$members <- lapply(gr$members, function(m) {
        vs <- if (!is.null(m$vars)) m$vars else m$var
        m$exclusive <- all(var_counts[vs] == 1L)
        m
      })
      gr
    })
    # Topological ordering: if group A's latent reads group B's latent (or B's prob var), A comes BEFORE B
    n_g <- length(groups)
    deps <- matrix(FALSE, n_g, n_g)
    for (i in seq_len(n_g)) {
      lat_i <- groups[[i]]$latent
      if (is.null(lat_i) || !lat_i %in% names(g$nodes)) next
      reads_i <- unique(vapply(g$nodes[[lat_i]]$reads, `[[`, "", "var"))
      for (j in seq_len(n_g)) {
        if (i == j) next
        lat_j <- groups[[j]]$latent
        if (!is.null(lat_j) && lat_j %in% reads_i) deps[i, j] <- TRUE
      }
    }
    # Score: descendant depth (higher = closer to observed data = align first), tie-break by exclusive continuous count
    depth_score <- rowSums(deps) - colSums(deps)
    excl_cnt <- vapply(groups, function(gr) {
      sum(vapply(gr$members, function(m) isTRUE(m$exclusive) && m$kind %in% c("axis", "var_tuple"), logical(1)))
    }, integer(1))
    groups <- groups[order(-depth_score, -excl_cnt)]
  } else if (length(groups) == 1L) {
    groups[[1L]]$members <- lapply(groups[[1L]]$members, function(m) {
      m$exclusive <- TRUE
      m
    })
  }

  groups
}

# Flatten commutative binary operator (+ or *) into operand list
sym_flatten_op <- function(e, op) {
  if (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) {
    return(sym_flatten_op(e[[2L]], op))
  }
  if (is.call(e) && identical(e[[1L]], as.name(op)) && length(e) == 3L) {
    return(c(sym_flatten_op(e[[2L]], op), sym_flatten_op(e[[3L]], op)))
  }
  list(e)
}

# Detect exchangeable parallel stochastic tuples inside commutative * or + expressions (e.g. MIRT-NC)
sym_detect_exchangeable_tuples <- function(g, meta, stoch_names) {
  groups <- list()
  seen_sigs <- character()

  # Extract candidate commutative chains inside observed nodes
  find_chains <- function(e) {
    out <- list()
    walk <- function(x) {
      if (sym_is_empty(x) || !is.call(x)) return()
      if (is.name(x[[1L]]) && as.character(x[[1L]]) %in% c("*", "+") && length(x) == 3L) {
        op <- as.character(x[[1L]])
        terms <- sym_flatten_op(x, op)
        if (length(terms) >= 2L) out[[length(out) + 1L]] <<- terms
      }
      parts <- as.list(x)
      for (k in seq_along(parts)[-1L]) if (!identical(parts[[k]], quote(expr = ))) walk(parts[[k]])
    }
    walk(e)
    out
  }

  # Canonicalize an expression by renaming a specified vector of variable names to ..s1.., ..s2.., ...
  canonicalize <- function(e, vars) {
    if (length(vars) == 0L) return(deparse1(e))
    # Preserve order of first appearance in e
    ord <- character()
    collect <- function(x) {
      if (sym_is_empty(x)) return()
      if (is.name(x)) {
        nm <- as.character(x)
        if (nm %in% vars && !nm %in% ord) ord <<- c(ord, nm)
        return()
      }
      if (!is.call(x)) return()
      parts <- as.list(x)
      for (k in seq_along(parts)[-1L]) if (!identical(parts[[k]], quote(expr = ))) collect(parts[[k]])
    }
    collect(e)
    sub_map <- stats::setNames(lapply(seq_along(ord), function(k) as.name(paste0("..sym_slot_", k, ".."))), ord)
    skel <- do.call(substitute, list(e, sub_map))
    list(skel = deparse1(skel), vars = ord)
  }

  obs_nodes <- Filter(function(m) m$observed, meta)
  # Count total occurrences of each stochastic node across all stochastic declarations
  var_decl_refs <- stats::setNames(integer(length(stoch_names)), stoch_names)
  for (m in meta) {
    used <- intersect(all.vars(m$rhs), stoch_names)
    for (u in used) var_decl_refs[u] <- var_decl_refs[u] + 1L
  }

  for (om in obs_nodes) {
    rhs <- sym_inline_determ(om$rhs, meta)
    chains <- find_chains(rhs)
    for (terms in chains) {
      term_vars <- lapply(terms, function(t) intersect(all.vars(t), stoch_names))
      # Variables shared by all terms in the chain are not swapped
      shared <- Reduce(intersect, term_vars)
      excl_vars <- lapply(term_vars, function(vs) setdiff(vs, shared))
      # Canonicalize each term with respect to its exclusive stochastic variables
      cans <- Map(canonicalize, terms, excl_vars)
      skels <- vapply(cans, function(c) if (is.list(c)) c$skel else c, character(1))
      by_skel <- split(seq_along(terms), skels)
      for (idx in by_skel) {
        K <- length(idx)
        if (K < 2L) next
        var_lists <- lapply(cans[idx], `[[`, "vars")
        n_slots <- length(var_lists[[1L]])
        if (n_slots == 0L || any(lengths(var_lists) != n_slots)) next
        all_v <- unlist(var_lists)
        # Must be strictly disjoint across the K terms and not referenced elsewhere
        if (anyDuplicated(all_v)) next
        if (any(var_decl_refs[all_v] != 1L)) next
        # Check identical priors & dims within each slot across the K terms
        ok <- TRUE
        members <- list()
        for (sl in seq_len(n_slots)) {
          tup <- vapply(var_lists, `[`, character(1), sl)
          m1 <- meta[[tup[1L]]]
          if (m1$observed || m1$has_fix || m1$has_ordered || m1$has_tie) {
            ok <- FALSE
            break
          }
          rhs1 <- deparse1(m1$rhs)
          for (k in 2:K) {
            mk <- meta[[tup[k]]]
            if (mk$observed || mk$has_fix || mk$has_ordered || mk$has_tie ||
                !identical(mk$dist, m1$dist) || !identical(mk$dims, m1$dims) ||
                !identical(deparse1(mk$rhs), rhs1)) {
              ok <- FALSE
              break
            }
          }
          if (!ok) break
          members[[sl]] <- list(
            var = paste(tup, collapse = "/"),
            vars = tup,
            kind = "var_tuple",
            axis = "tuple",
            dims = m1$dims
          )
        }
        if (!ok) next
        sig <- paste(sort(all_v), collapse = ",")
        if (sig %in% seen_sigs) next
        seen_sigs <- c(seen_sigs, sig)
        groups[[length(groups) + 1L]] <- list(
          type = "permute",
          K = as.integer(K),
          latent = NULL,
          members = members
        )
      }
    }
  }
  groups
}

# ---- Detector 2: Continuous Orthogonal Rotation / Reflection (Procrustes) ----

# Check whether an expression contains a bilinear product between 2D lam[J, D] and eta[N, D]
sym_has_bilinear_efa <- function(e, lam, eta, D) {
  # Pattern 1: inprod(lam[...], eta[...]) or sum(lam[...] * eta[...]) or %*%
  found_vec <- FALSE
  # Pattern 2: explicit lam[..., d] * eta[..., d] for all d in 1..D
  matched_cols <- logical(D)

  check_pair <- function(a, b) {
    if (!is.call(a) || !is.call(b)) return()
    if (!identical(a[[1L]], as.name("[")) || !identical(b[[1L]], as.name("["))) return()
    if (!is.name(a[[2L]]) || !is.name(b[[2L]])) return()
    va <- as.character(a[[2L]])
    vb <- as.character(b[[2L]])
    if (identical(va, eta) && identical(vb, lam)) {
      tmp <- a; a <- b; b <- tmp; va <- lam; vb <- eta
    }
    if (!identical(va, lam) || !identical(vb, eta)) return()
    ia <- as.list(a)[-(1:2)]
    ib <- as.list(b)[-(1:2)]
    if (length(ia) != 2L || length(ib) != 2L) return()
    # Vector slice: lam[i, ] * eta[p, ]
    if ((identical(ia[[2L]], quote(expr = )) || dsl_is_range(ia[[2L]])) &&
        (identical(ib[[2L]], quote(expr = )) || dsl_is_range(ib[[2L]]))) {
      found_vec <<- TRUE
      return()
    }
    # Explicit column index d
    if (is.numeric(ia[[2L]]) && is.numeric(ib[[2L]]) && ia[[2L]] == ib[[2L]]) {
      d <- as.integer(ia[[2L]])
      if (d >= 1L && d <= D) matched_cols[d] <<- TRUE
    }
  }

  walk <- function(x) {
    if (is.null(x) || sym_is_empty(x) || !is.call(x)) return()
    fn <- if (is.name(x[[1L]])) as.character(x[[1L]]) else ""
    if (fn %in% c("*", "inprod", "%*%") && length(x) == 3L) {
      check_pair(x[[2L]], x[[3L]])
      # Also handle eta %*% t(lam) or t(lam) %*% eta
      if (fn == "%*%") {
        vs2 <- all.vars(x[[2L]])
        vs3 <- all.vars(x[[3L]])
        if ((lam %in% vs2 && eta %in% vs3) || (eta %in% vs2 && lam %in% vs3)) {
          found_vec <<- TRUE
        }
      }
    }
      parts <- as.list(x)
    for (k in seq_along(parts)[-1L]) if (!identical(parts[[k]], quote(expr = ))) walk(parts[[k]])
  }
  walk(e)
  found_vec || all(matched_cols)
}

# Detect squared Euclidean distance pairs (A - B)^2 across D >= 2 dimensions (LSIRM)
sym_detect_lsirm_pairs <- function(e, meta, stoch_names) {
  pairs <- list()

  # Extract (u - v)^2 calls from e
  sq_diffs <- list()
  walk <- function(x) {
    if (is.null(x) || sym_is_empty(x) || !is.call(x)) return()
    fn <- if (is.name(x[[1L]])) as.character(x[[1L]]) else ""
    if (fn %in% c("^", "pow") && length(x) == 3L && is.numeric(x[[3L]]) && x[[3L]] == 2) {
      inner <- x[[2L]]
      while (is.call(inner) && identical(inner[[1L]], as.name("(")) && length(inner) == 2L) inner <- inner[[2L]]
      if (is.call(inner) && identical(inner[[1L]], as.name("-")) && length(inner) == 3L) {
        sq_diffs[[length(sq_diffs) + 1L]] <<- list(lhs = inner[[2L]], rhs = inner[[3L]])
      }
    }
    parts <- as.list(x)
    for (k in seq_along(parts)[-1L]) if (!identical(parts[[k]], quote(expr = ))) walk(parts[[k]])
  }
  walk(e)

  if (length(sq_diffs) == 0L) return(pairs)

  # Group by (varA, varB) pair
  pair_cols <- list()
  for (sd_item in sq_diffs) {
    a <- sd_item$lhs
    b <- sd_item$rhs
    if (!is.call(a) || !is.call(b)) next
    if (!identical(a[[1L]], as.name("[")) || !identical(b[[1L]], as.name("["))) next
    if (!is.name(a[[2L]]) || !is.name(b[[2L]])) next
    va <- as.character(a[[2L]])
    vb <- as.character(b[[2L]])
    if (identical(va, vb) || !va %in% stoch_names || !vb %in% stoch_names) next
    ia <- as.list(a)[-(1:2)]
    ib <- as.list(b)[-(1:2)]
    if (length(ia) == 2L && length(ib) == 2L) {
      key <- paste(sort(c(va, vb)), collapse = "||")
      if (is.null(pair_cols[[key]])) pair_cols[[key]] <- list(v1 = min(va, vb), v2 = max(va, vb), cols = integer(), slice = FALSE)
      if ((identical(ia[[2L]], quote(expr = )) || dsl_is_range(ia[[2L]])) &&
          (identical(ib[[2L]], quote(expr = )) || dsl_is_range(ib[[2L]]))) {
        pair_cols[[key]]$slice <- TRUE
      } else if (is.numeric(ia[[2L]]) && is.numeric(ib[[2L]]) && ia[[2L]] == ib[[2L]]) {
        pair_cols[[key]]$cols <- union(pair_cols[[key]]$cols, as.integer(ia[[2L]]))
      }
    }
  }

  for (pc in pair_cols) {
    m1 <- meta[[pc$v1]]
    m2 <- meta[[pc$v2]]
    if (length(m1$dims) != 2L || length(m2$dims) != 2L) next
    D <- m1$dims[2L]
    if (D < 2L || m2$dims[2L] != D) next
    if (!pc$slice && !identical(sort(pc$cols), seq_len(D))) next
    pairs[[length(pairs) + 1L]] <- list(v1 = pc$v1, v2 = pc$v2, D = as.integer(D))
  }
  pairs
}

sym_detect_procrustes <- function(g, meta, stoch_names) {
  groups <- list()
  obs_exprs <- lapply(Filter(function(m) m$observed, meta), function(m) sym_inline_determ(m$rhs, meta))
  if (length(obs_exprs) == 0L) return(groups)

  # 2A: Unconstrained EFA (eta ~ isotropic zero-mean normal, lam ~ unconstrained zero-mean normal)
  for (eta in stoch_names) {
    me <- meta[[eta]]
    if (me$observed || me$has_fix || length(me$dims) != 2L) next
    D <- me$dims[2L]
    if (D < 2L) next
    if (!sym_is_isotropic_zero_normal(me, g, stoch_names)) next

    for (lam in setdiff(stoch_names, eta)) {
      ml <- meta[[lam]]
      if (ml$observed || length(ml$dims) != 2L || ml$dims[2L] != D || ml$dims[1L] < D) next
      # Any fix() on lam breaks full continuous O(D) rotation (for D = 2 even 1 fixed zero breaks it)
      if (ml$has_fix) next
      if (!sym_is_zero_mean_unbounded(ml, g, stoch_names)) next
      matched <- any(vapply(obs_exprs, sym_has_bilinear_efa, logical(1), lam = lam, eta = eta, D = D))
      if (!matched) next
      # Avoid flipping roles if both eta and lam look isotropic: prefer non-integrated / smaller-row as anchors
      e_int <- !is.na(me$mark) && me$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")
      l_int <- !is.na(ml$mark) && ml$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")
      if (l_int && !e_int) next
      if (e_int == l_int && me$dims[1L] < ml$dims[1L]) next
      groups[[length(groups) + 1L]] <- list(
        type = "procrustes",
        D = as.integer(D),
        anchors = lam,
        latents = eta,
        dims_anchors = ml$dims,
        dims_latents = me$dims,
        center = FALSE
      )
    }
  }

  # 2B: LSIRM Euclidean distance (z, w)
  seen_lsirm <- character()
  for (oe in obs_exprs) {
    lpairs <- sym_detect_lsirm_pairs(oe, meta, stoch_names)
    for (lp in lpairs) {
      key <- paste(sort(c(lp$v1, lp$v2)), collapse = "||")
      if (key %in% seen_lsirm) next
      m1 <- meta[[lp$v1]]
      m2 <- meta[[lp$v2]]
      if (m1$has_fix || m2$has_fix) next
      if (!sym_is_isotropic_zero_normal(m1, g, stoch_names) || !sym_is_isotropic_zero_normal(m2, g, stoch_names)) next
      # Choose anchor (item positions w) vs latents (person positions z)
      int1 <- !is.na(m1$mark) && m1$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")
      int2 <- !is.na(m2$mark) && m2$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")
      if (int1 && !int2) {
        anch <- lp$v2; lat <- lp$v1
      } else if (int2 && !int1) {
        anch <- lp$v1; lat <- lp$v2
      } else if (m1$dims[1L] <= m2$dims[1L]) {
        anch <- lp$v1; lat <- lp$v2
      } else {
        anch <- lp$v2; lat <- lp$v1
      }
      seen_lsirm <- c(seen_lsirm, key)
      groups[[length(groups) + 1L]] <- list(
        type = "procrustes",
        D = as.integer(lp$D),
        anchors = anch,
        latents = lat,
        dims_anchors = meta[[anch]]$dims,
        dims_latents = meta[[lat]]$dims,
        center = TRUE
      )
    }
  }

  groups
}

# ---- Detector 3: Factor-wise Sign-Flipping ----

# Expand an algebraic expression into additive terms (distributing * over + and -)
sym_expand_terms <- function(e) {
  if (is.null(e) || sym_is_empty(e)) return(list())
  if (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) {
    return(sym_expand_terms(e[[2L]]))
  }
  if (is.call(e) && is.name(e[[1L]])) {
    fn <- as.character(e[[1L]])
    if (fn == "+" && length(e) == 3L) {
      return(c(sym_expand_terms(e[[2L]]), sym_expand_terms(e[[3L]])))
    }
    if (fn == "-" && length(e) == 3L) {
      return(c(sym_expand_terms(e[[2L]]), lapply(sym_expand_terms(e[[3L]]), function(t) call("-", t))))
    }
    if (fn == "-" && length(e) == 2L) {
      return(lapply(sym_expand_terms(e[[2L]]), function(t) call("-", t)))
    }
    if (fn == "*" && length(e) == 3L) {
      L <- sym_expand_terms(e[[2L]])
      R <- sym_expand_terms(e[[3L]])
      if (length(L) > 1L || length(R) > 1L) {
        out <- list()
        for (a in L) for (b in R) out[[length(out) + 1L]] <- call("*", a, b)
        return(out)
      }
    }
  }
  list(e)
}

# Flatten a multiplicative term into its multiplicative factors (stripping unary - and parens)
sym_mul_factors <- function(e) {
  if (is.null(e) || sym_is_empty(e)) return(list())
  if (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) {
    return(sym_mul_factors(e[[2L]]))
  }
  if (is.call(e) && identical(e[[1L]], as.name("-")) && length(e) == 2L) {
    return(sym_mul_factors(e[[2L]]))
  }
  if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 2L) {
    return(sym_mul_factors(e[[2L]]))
  }
  if (is.call(e) && identical(e[[1L]], as.name("*")) && length(e) == 3L) {
    return(c(sym_mul_factors(e[[2L]]), sym_mul_factors(e[[3L]])))
  }
  list(e)
}

# Extract the linear predictor expression from an observed distribution call
sym_obs_linpred <- function(m, meta) {
  args <- m$args
  if (is.null(args) || length(args) == 0L) return(NULL)
  e <- args$mu %||% args$logit %||% args$probit %||% args$eta %||% args$log %||% args$p
  if (is.null(e)) return(NULL)
  sym_inline_determ(e, meta)
}

# Check whether an element subset of node `m` has any non-zero fixed values
sym_has_nonzero_fix <- function(m, elem_idx = NULL) {
  if (!m$has_fix) return(FALSE)
  if (is.null(m$fix_vals)) return(TRUE)
  fv <- as.numeric(m$fix_vals)
  if (!is.null(elem_idx)) fv <- fv[elem_idx]
  any(!is.na(fv) & abs(fv) > 1e-12)
}

# Determine which elements of a loading variable `L` correspond to a factor occurrence in a multiplicative term
sym_loading_elements <- function(L_expr, L_meta, fac_expr, other_factors, g) {
  dims <- L_meta$dims
  n_el <- L_meta$n_el
  # Case 1: 2D loading matrix L[item, d]
  if (length(dims) == 2L && is.call(L_expr) && identical(L_expr[[1L]], as.name("["))) {
    ix <- as.list(L_expr)[-(1:2)]
    if (length(ix) == 2L && is.numeric(ix[[2L]])) {
      d <- as.integer(ix[[2L]])
      if (d >= 1L && d <= dims[2L]) {
        return(seq_len(dims[1L]) + (d - 1L) * dims[1L])
      }
    }
  }
  # Case 2: 1D loading vector L[item] with 2D factor eta[person, f[item]]
  if (length(dims) == 1L && is.call(L_expr) && identical(L_expr[[1L]], as.name("[")) &&
      is.call(fac_expr) && identical(fac_expr[[1L]], as.name("["))) {
    fix_ix <- as.list(fac_expr)[-(1:2)]
    if (length(fix_ix) == 2L && is.call(fix_ix[[2L]]) && identical(fix_ix[[2L]][[1L]], as.name("["))) {
      f_vec <- sym_eval(fix_ix[[2L]][[2L]], g)
      if (!is.null(f_vec) && is.numeric(f_vec) && length(f_vec) == dims[1L]) {
        return(list(by_factor = as.integer(f_vec)))
      }
    }
  }
  # Case 3: 1D loading vector L[item] multiplied by a data indicator (e.g. i1 * e1[person] in SEM)
  if (length(dims) == 1L && is.call(L_expr) && identical(L_expr[[1L]], as.name("["))) {
    l_ix <- as.list(L_expr)[-(1:2)]
    if (length(l_ix) == 1L && is.name(l_ix[[1L]])) {
      item_vec <- sym_eval(l_ix[[1L]], g)
      if (is.numeric(item_vec) && length(other_factors) > 0L) {
        for (of in other_factors) {
          ind <- sym_eval(of, g)
          if (is.numeric(ind) && length(ind) == length(item_vec) && any(ind == 0) && any(ind != 0)) {
            return(sort(unique(as.integer(item_vec[ind != 0]))))
          }
        }
      }
    }
  }
  seq_len(n_el)
}

# Check for 1D unfolding even-function symmetry (GGUM: z <- theta - b, p(-z) == p(z))
sym_detect_unfolding <- function(g, meta, stoch_names, covered_vars) {
  factors <- list()
  for (m in meta) {
    if (!m$observed || !identical(m$dist, "bernoulli") || is.null(m$args$p)) next
    # Look for a deterministic node z <- theta[...] - b[...]
    det_nodes <- Filter(function(x) !x$stoch, meta)
    for (dn in det_nodes) {
      e <- dn$rhs
      if (!is.call(e) || !identical(e[[1L]], as.name("-")) || length(e) != 3L) next
      v1 <- all.vars(e[[2L]])
      v2 <- all.vars(e[[3L]])
      s1 <- intersect(v1, stoch_names)
      s2 <- intersect(v2, stoch_names)
      if (length(s1) != 1L || length(s2) != 1L || identical(s1, s2)) next
      if (s1 %in% covered_vars || s2 %in% covered_vars) next
      m1 <- meta[[s1]]
      m2 <- meta[[s2]]
      if (length(m1$dims) != 1L || length(m2$dims) != 1L) next
      if (!sym_is_zero_mean_unbounded(m1, g, stoch_names) || !sym_is_zero_mean_unbounded(m2, g, stoch_names)) next
      if (m1$has_fix || m2$has_fix) next
      # Inline all deterministic nodes EXCEPT dn$name into m$args$p
      meta_sub <- meta[setdiff(names(meta), dn$name)]
      p_expr <- sym_inline_determ(m$args$p, meta_sub)
      if (!dn$name %in% all.vars(p_expr)) next
      # Numerically test whether p_expr is an even function of dn$name
      other_s <- setdiff(intersect(all.vars(p_expr), stoch_names), dn$name)
      env_plus <- new.env(parent = baseenv())
      env_minus <- new.env(parent = baseenv())
      env_double <- new.env(parent = baseenv())
      for (nm in names(g$data)) {
        val <- g$data[[nm]]
        if (length(val) > 1L) val <- val[1L]
        env_plus[[nm]] <- env_minus[[nm]] <- env_double[[nm]] <- val
      }
      for (os in other_s) {
        mv <- meta[[os]]
        val <- if (mv$dist %in% sym_positive_dists) 1.2 else -0.7
        val_vec <- rep(val, mv$n_el)
        env_plus[[os]] <- env_minus[[os]] <- env_double[[os]] <- val_vec
      }
      env_plus[[dn$name]] <- 0.73
      env_minus[[dn$name]] <- -0.73
      env_double[[dn$name]] <- 1.46
      vp <- tryCatch(eval(p_expr, envir = env_plus), error = function(err) NA_real_)
      vm <- tryCatch(eval(p_expr, envir = env_minus), error = function(err) NA_real_)
      vd <- tryCatch(eval(p_expr, envir = env_double), error = function(err) NA_real_)
      if (length(vp) == 1L && is.finite(vp) && is.finite(vm) && is.finite(vd) &&
          abs(vp - vm) < 1e-10 && abs(vp - vd) > 1e-5) {
        int1 <- !is.na(m1$mark) && m1$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")
        lat <- if (int1 || m1$dims[1L] >= m2$dims[1L]) s1 else s2
        anch <- if (identical(lat, s1)) s2 else s1
        factors[[length(factors) + 1L]] <- list(
          id = lat,
          latents = list(list(var = lat, dims = meta[[lat]]$dims, elem_idx = seq_len(meta[[lat]]$n_el))),
          loadings = list(list(var = anch, dims = meta[[anch]]$dims, elem_idx = seq_len(meta[[anch]]$n_el)))
        )
      }
    }
  }
  factors
}

sym_detect_sign <- function(g, meta, stoch_names, covered_vars) {
  obs_nodes <- Filter(function(m) m$observed, meta)
  if (length(obs_nodes) == 0L) return(list())

  # Step 1: Identify structural regressions among continuous zero-mean/linear-mean latent nodes
  # e.g., e2 ~ normal(a * e1, s2), e3 ~ normal(cp * e1 + b * e2, s3)
  struct_edges <- list()
  cand_lat_vars <- character()
  for (v in setdiff(stoch_names, covered_vars)) {
    mv <- meta[[v]]
    if (mv$observed || mv$has_fix || mv$has_ordered || mv$is_bounded || mv$has_tie) next
    if (!mv$dist %in% sym_symmetric_dists) next
    if (sym_is_zero_mean_unbounded(mv, g, stoch_names)) {
      cand_lat_vars <- c(cand_lat_vars, v)
      next
    }
    # Check homogeneous linear regression mean: normal(sum(coef * parent_lat), sd)
    if (identical(mv$dist, "normal") && !is.null(mv$args$mu)) {
      terms <- sym_expand_terms(mv$args$mu)
      edges_v <- list()
      ok_lin <- length(terms) > 0L
      for (tm in terms) {
        fs <- sym_mul_factors(tm)
        s_in <- unique(unlist(lapply(fs, function(f) intersect(all.vars(f), stoch_names))))
        if (length(s_in) != 2L) {
          ok_lin <- FALSE
          break
        }
        # One must be a scalar/path coef (zero-mean unbounded, no fix) and the other a parent latent
        c_idx <- which(vapply(s_in, function(u) meta[[u]]$n_el == 1L && sym_is_zero_mean_unbounded(meta[[u]], g, stoch_names) && !meta[[u]]$has_fix, logical(1)))
        p_idx <- which(vapply(s_in, function(u) meta[[u]]$n_el == mv$n_el && identical(meta[[u]]$dims, mv$dims), logical(1)))
        if (length(c_idx) != 1L || length(p_idx) != 1L || c_idx == p_idx) {
          ok_lin <- FALSE
          break
        }
        edges_v[[length(edges_v) + 1L]] <- list(coef = s_in[c_idx], from = s_in[p_idx], to = v)
      }
      if (ok_lin && length(edges_v) > 0L) {
        cand_lat_vars <- c(cand_lat_vars, v)
        struct_edges <- c(struct_edges, edges_v)
      }
    }
  }

  # Step 2: Expand linear predictors of observed nodes and identify multiplicative (loading, factor) pairs
  # Build candidate factor registry keyed by "var" (1D) or "var:d" (2D col d)
  factor_loadings <- list()   # key -> list of list(var, dims, elem_idx)
  factor_latents <- list()    # key -> list(var, dims, elem_idx)
  factor_pinned <- character()

  add_loading <- function(key, var, dims, elem_idx) {
    if (is.null(factor_loadings[[key]])) factor_loadings[[key]] <<- list()
    # Merge if var already present
    for (k in seq_along(factor_loadings[[key]])) {
      if (identical(factor_loadings[[key]][[k]]$var, var)) {
        factor_loadings[[key]][[k]]$elem_idx <<- sort(unique(c(factor_loadings[[key]][[k]]$elem_idx, elem_idx)))
        return()
      }
    }
    factor_loadings[[key]][[length(factor_loadings[[key]]) + 1L]] <<- list(var = var, dims = dims, elem_idx = sort(unique(as.integer(elem_idx))))
  }

  for (om in obs_nodes) {
    lp <- sym_obs_linpred(om, meta)
    if (is.null(lp)) next
    terms <- sym_expand_terms(lp)

    # Track loading vars that also multiply a second zero-mean parameter (e.g. a * (theta - b) -> -a * b)
    loading_paired_terms <- list()

    for (tm in terms) {
      fs <- sym_mul_factors(tm)
      # Find stochastic expressions in this product term
      stoch_fs <- list()
      non_stoch_fs <- list()
      for (f in fs) {
        sv <- intersect(all.vars(f), stoch_names)
        if (length(sv) == 0L) {
          non_stoch_fs[[length(non_stoch_fs) + 1L]] <- f
        } else if (length(sv) == 1L) {
          # Ensure f is a plain reference v or v[...] (not nonlinear exp(v), plogis(v), etc.)
          is_plain_ref <- is.name(f) || (is.call(f) && identical(f[[1L]], as.name("[")) && is.name(f[[2L]]))
          if (!is_plain_ref) {
            # Nonlinear function of sv -> pin all factors of sv
            factor_pinned <- c(factor_pinned, sv)
          } else {
            stoch_fs[[length(stoch_fs) + 1L]] <- list(var = sv, expr = f)
          }
        } else {
          # Complex nonlinear combo of multiple stochastic nodes -> pin them
          factor_pinned <- c(factor_pinned, sv)
        }
      }

      if (length(stoch_fs) == 1L) {
        # Additive term with fixed slope 1 (e.g. theta[person] - b[item]): pin this variable!
        sv <- stoch_fs[[1L]]$var
        factor_pinned <- c(factor_pinned, sv)
      } else if (length(stoch_fs) == 2L) {
        v1 <- stoch_fs[[1L]]$var; e1 <- stoch_fs[[1L]]$expr
        v2 <- stoch_fs[[2L]]$var; e2 <- stoch_fs[[2L]]$expr
        if (identical(v1, v2)) {
          factor_pinned <- c(factor_pinned, v1)
          next
        }
        if (v1 %in% covered_vars || v2 %in% covered_vars) next
        m1 <- meta[[v1]]; m2 <- meta[[v2]]
        # Decide which is latent factor vs loading:
        # Prefer marked latent (quadrature/laplace/grid/vi/integrate_out), else structural latent, else larger nrow
        is_lat1 <- (!is.na(m1$mark) && m1$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")) ||
                   (v1 %in% vapply(struct_edges, `[[`, "", "from") || v1 %in% vapply(struct_edges, `[[`, "", "to"))
        is_lat2 <- (!is.na(m2$mark) && m2$mark %in% c("quadrature", "grid", "laplace", "vi", "latent", "integrate_out")) ||
                   (v2 %in% vapply(struct_edges, `[[`, "", "from") || v2 %in% vapply(struct_edges, `[[`, "", "to"))
        if (is_lat1 && !is_lat2) {
          lat_v <- v1; lat_e <- e1; load_v <- v2; load_e <- e2
        } else if (is_lat2 && !is_lat1) {
          lat_v <- v2; lat_e <- e2; load_v <- v1; load_e <- e1
        } else if (m1$dims[1L] > m2$dims[1L]) {
          lat_v <- v1; lat_e <- e1; load_v <- v2; load_e <- e2
        } else if (m2$dims[1L] > m1$dims[1L]) {
          lat_v <- v2; lat_e <- e2; load_v <- v1; load_e <- e1
        } else {
          # Same-dimension product (e.g. a[item] * b[item] from expanding a * (theta - b)): save for coupling!
          loading_paired_terms[[length(loading_paired_terms) + 1L]] <- list(v1 = v1, v2 = v2)
          next
        }

        mlat <- meta[[lat_v]]
        mload <- meta[[load_v]]
        if (!lat_v %in% cand_lat_vars) next

        # Determine factor key(s)
        if (length(mlat$dims) == 1L) {
          keys <- lat_v
          lat_el_map <- stats::setNames(list(seq_len(mlat$n_el)), lat_v)
          el_info <- sym_loading_elements(load_e, mload, lat_e, non_stoch_fs, g)
          el_map <- stats::setNames(list(el_info), lat_v)
        } else if (length(mlat$dims) == 2L && is.call(lat_e) && identical(lat_e[[1L]], as.name("["))) {
          lat_ix <- as.list(lat_e)[-(1:2)]
          D <- mlat$dims[2L]
          if (length(lat_ix) == 2L && is.numeric(lat_ix[[2L]])) {
            d <- as.integer(lat_ix[[2L]])
            k <- paste0(lat_v, ":", d)
            keys <- k
            lat_el_map <- stats::setNames(list(seq_len(mlat$dims[1L]) + (d - 1L) * mlat$dims[1L]), k)
            el_info <- sym_loading_elements(load_e, mload, lat_e, non_stoch_fs, g)
            el_map <- stats::setNames(list(el_info), k)
          } else {
            # Simple structure eta[person, f[item]]
            el_info <- sym_loading_elements(load_e, mload, lat_e, non_stoch_fs, g)
            if (is.list(el_info) && !is.null(el_info$by_factor)) {
              keys <- paste0(lat_v, ":", seq_len(D))
              lat_el_map <- stats::setNames(lapply(seq_len(D), function(d) seq_len(mlat$dims[1L]) + (d - 1L) * mlat$dims[1L]), keys)
              el_map <- stats::setNames(lapply(seq_len(D), function(d) which(el_info$by_factor == d)), keys)
            } else {
              factor_pinned <- c(factor_pinned, lat_v)
              next
            }
          }
        } else {
          factor_pinned <- c(factor_pinned, lat_v)
          next
        }

        # Validate loading prior & fix() for each factor key
        for (k in keys) {
          el_idx <- el_map[[k]]
          if (length(el_idx) == 0L) next
          # Check positivity / bounds / non-zero prior mean / non-zero fix()
          if (!sym_is_zero_mean_unbounded(mload, g, stoch_names) || sym_has_nonzero_fix(mload, el_idx)) {
            factor_pinned <- c(factor_pinned, k)
            next
          }
          factor_latents[[k]] <- list(var = lat_v, dims = mlat$dims, elem_idx = lat_el_map[[k]])
          add_loading(k, load_v, mload$dims, el_idx)
        }
      }
    }

    # Handle coupled same-dim products like a[item] * b[item] from a[item] * (theta[person] - b[item])
    for (pt in loading_paired_terms) {
      for (k in names(factor_loadings)) {
        lvars <- vapply(factor_loadings[[k]], `[[`, "", "var")
        partner <- if (pt$v1 %in% lvars && !pt$v2 %in% lvars) pt$v2 else if (pt$v2 %in% lvars && !pt$v1 %in% lvars) pt$v1 else NULL
        if (is.null(partner)) next
        mp <- meta[[partner]]
        if (!sym_is_zero_mean_unbounded(mp, g, stoch_names) || sym_has_nonzero_fix(mp)) {
          factor_pinned <- c(factor_pinned, k)
        } else {
          add_loading(k, partner, mp$dims, seq_len(mp$n_el))
        }
      }
    }
  }

  # Filter out pinned factors (both by whole var name and by specific factor key "var:d")
  pinned_set <- unique(factor_pinned)
  free_keys <- character()
  for (k in names(factor_latents)) {
    base_v <- sub(":.*$", "", k)
    if (k %in% pinned_set || base_v %in% pinned_set) next
    if (length(factor_loadings[[k]]) == 0L) next
    free_keys <- c(free_keys, k)
  }

  # Build factor list
  factors <- lapply(free_keys, function(k) {
    list(
      id = k,
      latents = list(factor_latents[[k]]),
      loadings = factor_loadings[[k]]
    )
  })

  # Append unfolding (GGUM) sign factors if not already covered
  unfold <- sym_detect_unfolding(g, meta, stoch_names, union(covered_vars, vapply(factors, `[[`, "", "id")))
  if (length(unfold) > 0L) {
    factors <- c(factors, unfold)
    free_keys <- c(free_keys, vapply(unfold, `[[`, "", "id"))
  }

  if (length(factors) == 0L) return(list())

  # Collect coupled bilinear structural paths (e.g. a, b, cp in unconstrained SEM)
  bilinear <- list()
  for (ed in struct_edges) {
    f1 <- match(ed$from, free_keys, nomatch = 0L)
    f2 <- match(ed$to, free_keys, nomatch = 0L)
    if (f1 > 0L || f2 > 0L) {
      mc <- meta[[ed$coef]]
      bilinear[[length(bilinear) + 1L]] <- list(
        var = ed$coef,
        dims = mc$dims,
        elem_idx = seq_len(mc$n_el),
        f1 = as.integer(f1),
        f2 = as.integer(f2)
      )
    }
  }

  # Collect coupled factor covariance / correlation matrices (Phi ~ inv_wishart, R ~ lkj_corr)
  cov_mats <- list()
  seen_cov <- character()
  for (k in free_keys) {
    lv <- factor_latents[[k]]$var
    if (is.null(lv) || lv %in% seen_cov) next
    ml <- meta[[lv]]
    if (!identical(ml$dist, "multi_normal")) next
    D <- ml$dims[2L]
    c_expr <- ml$args$cov %||% ml$args$corr
    if (is.null(c_expr) || !is.name(c_expr)) next
    cv <- as.character(c_expr)
    if (!cv %in% stoch_names || cv %in% seen_cov) next
    mc <- meta[[cv]]
    ok_cov <- identical(mc$dist, "lkj_corr") ||
      (mc$dist %in% c("inv_wishart", "wishart") && sym_is_diag_mat(mc$args$Sigma, D, g, stoch_names))
    if (!ok_cov) next
    fmap <- vapply(seq_len(D), function(d) match(paste0(lv, ":", d), free_keys, nomatch = 0L), integer(1))
    if (any(fmap > 0L)) {
      seen_cov <- c(seen_cov, cv)
      cov_mats[[length(cov_mats) + 1L]] <- list(
        var = cv,
        dims = mc$dims,
        factor_map = as.integer(fmap)
      )
    }
  }

  list(list(
    type = "sign",
    factors = factors,
    bilinear = bilinear,
    cov_mats = cov_mats
  ))
}

#' Detect exact posterior symmetries of a `jaba_graph`
#'
#' Inspects a [jaba_graph()] and identifies exact posterior invariances that cause
#' multi-chain MCMC label-switching, orthogonal rotation drift, or sign-flipping:
#'
#' * `"permute"`: discrete latent class label-switching (`categorical()` or binary
#'   class indexers without breaking `fix()`/`ordered()` constraints) and
#'   exchangeable parallel factor tuples (e.g., non-compensatory MIRT).
#' * `"procrustes"`: continuous orthogonal rotation/reflection invariance
#'   (unconstrained EFA factor loadings and Latent Space IRT Euclidean distances).
#' * `"sign"`: factor-wise sign-flipping on unconstrained zero-mean continuous
#'   latent factors, including coupled structural path coefficients and factor
#'   covariance/correlation matrices.
#'
#' @param g A `jaba_graph` object created by [jaba_graph()].
#' @return An object of class `jaba_symmetries` (a list of symmetry group descriptors).
#' @seealso [align_draws()]
#' @export
graph_symmetries <- function(g) {
  if (!inherits(g, "jaba_graph")) {
    stop("graph_symmetries: `g` must be a `jaba_graph` object", call. = FALSE)
  }
  meta <- sym_node_meta(g)
  stoch_names <- names(Filter(function(m) m$stoch && !m$observed, meta))

  perm_groups <- sym_detect_permute(g, meta, stoch_names)
  proc_groups <- sym_detect_procrustes(g, meta, stoch_names)

  covered <- unique(c(
    unlist(lapply(perm_groups, function(gr) {
      c(gr$latent, unlist(lapply(gr$members, function(m) if (!is.null(m$vars)) m$vars else m$var)))
    })),
    unlist(lapply(proc_groups, function(gr) c(gr$anchors, gr$latents)))
  ))

  sign_groups <- sym_detect_sign(g, meta, stoch_names, covered)
  structure(c(perm_groups, proc_groups, sign_groups), class = "jaba_symmetries")
}

#' @param x A `jaba_symmetries` object from [graph_symmetries()].
#' @param ... Not used.
#' @rdname graph_symmetries
#' @export
print.jaba_symmetries <- function(x, ...) {
  if (length(x) == 0L) {
    cat("jaba symmetries: none detected\n")
    return(invisible(x))
  }
  cat(sprintf("jaba symmetries: %d group%s detected\n", length(x), if (length(x) == 1L) "" else "s"))
  for (i in seq_along(x)) {
    gr <- x[[i]]
    if (identical(gr$type, "permute")) {
      mems <- vapply(gr$members, function(m) {
        if (identical(m$kind, "var_tuple")) {
          sprintf("(%s)", paste(m$vars, collapse = ", "))
        } else if (identical(m$kind, "axis")) {
          sprintf("%s[axis %d]", m$var, m$axis)
        } else {
          sprintf("%s[%s]", m$var, m$kind)
        }
      }, character(1))
      cat(sprintf("  %d. permute (K = %d): %s\n", i, gr$K, paste(mems, collapse = ", ")))
    } else if (identical(gr$type, "procrustes")) {
      cat(sprintf("  %d. procrustes (D = %d%s): anchors = %s, latents = %s\n",
        i, gr$D, if (isTRUE(gr$center)) ", centered" else "", gr$anchors, gr$latents))
    } else if (identical(gr$type, "sign")) {
      fids <- vapply(gr$factors, `[[`, character(1), "id")
      extra <- character()
      if (length(gr$bilinear) > 0L) extra <- c(extra, paste0("paths = ", paste(vapply(gr$bilinear, `[[`, "", "var"), collapse = "/")))
      if (length(gr$cov_mats) > 0L) extra <- c(extra, paste0("cov = ", paste(vapply(gr$cov_mats, `[[`, "", "var"), collapse = "/")))
      cat(sprintf("  %d. sign (%d factor%s): %s%s\n", i, length(fids), if (length(fids) == 1L) "" else "s",
        paste(fids, collapse = ", "), if (length(extra) > 0L) paste0(" [", paste(extra, collapse = "; "), "]") else ""))
    }
  }
  invisible(x)
}

# ---- Exact O(K^3) Hungarian Linear Sum Assignment Solver ----

# Solves min_{p in S_K} sum_{i=1}^K cost[i, p[i]] using shortest augmenting paths (Jonker-Volgenant).
# Returns integer vector p of length K where row i is matched to column p[i].
solve_lsap_min <- function(cost) {
  cost <- as.matrix(cost)
  K <- nrow(cost)
  if (K == 0L) return(integer(0))
  if (K == 1L) return(1L)
  if (K == 2L) {
    return(if (cost[1L, 1L] + cost[2L, 2L] <= cost[1L, 2L] + cost[2L, 1L]) c(1L, 2L) else c(2L, 1L))
  }
  u <- numeric(K + 1L)
  v <- numeric(K + 1L)
  p <- integer(K + 1L)
  way <- integer(K + 1L)
  for (i in seq_len(K)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, K + 1L)
    used <- logical(K + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 1L
      for (j in 2L:(K + 1L)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(K + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  ans <- integer(K)
  for (j in seq_len(K)) ans[p[j + 1L]] <- j
  ans
}

# ---- Column Locator for Parameter Draws ----

# Maps a parameter `var` with shape `dims` to column indices in `cnames` (R column-major order).
# Supports: scalar `v`, linear `v[1]..v[n]` (jaba.rcpp::gibbs), multi-index `v[i,j]` / `v[i, j]` (Stan/RTMB/IR),
# and coordinate-labeled `v[item01,1]`. Returns NULL if variable is absent or incomplete.
sym_find_var_cols <- function(cnames, var, dims) {
  if (is.null(cnames) || length(cnames) == 0L) return(NULL)
  n <- as.integer(prod(dims))
  if (n == 1L) {
    hit <- match(var, cnames)
    if (is.na(hit)) hit <- match(paste0(var, "[1]"), cnames)
    return(if (is.na(hit)) NULL else as.integer(hit))
  }
  # 1. Exact linear indexing v[1]..v[n]
  lin <- sprintf("%s[%d]", var, seq_len(n))
  hit <- match(lin, cnames)
  if (!anyNA(hit)) return(as.integer(hit))

  # 2. Multi-index v[i,j] or v[i, j]
  if (length(dims) > 1L) {
    sub <- arrayInd(seq_len(n), dims)
    m_nospace <- sprintf("%s[%s]", var, apply(sub, 1L, paste, collapse = ","))
    hit <- match(m_nospace, cnames)
    if (!anyNA(hit)) return(as.integer(hit))
    m_space <- sprintf("%s[%s]", var, apply(sub, 1L, paste, collapse = ", "))
    hit <- match(m_space, cnames)
    if (!anyNA(hit)) return(as.integer(hit))
  }

  # 3. Coordinate-labeled columns matching ^var\[...\] in exact column-major order
  esc <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", var)
  idx <- grep(paste0("^", esc, "\\["), cnames)
  if (length(idx) == n) return(as.integer(idx))

  NULL
}

# Pick an actual draw index from chain 1 (or highest log_post) as an un-smeared reference anchor
sym_pick_ref_draw <- function(mat, idx1, log_post = NULL) {
  if (!is.null(log_post)) {
    lp <- as.numeric(log_post)
    if (length(lp) == nrow(mat) && any(is.finite(lp))) {
      lp[!is.finite(lp)] <- -Inf
      return(which.max(lp))
    }
  }
  sub <- mat[idx1, , drop = FALSE]
  if (nrow(sub) == 1L) return(idx1[1L])
  # Subsample at most 200 draws from chain 1 for fast medoid selection
  pick <- if (nrow(sub) > 200L) unique(round(seq(1, nrow(sub), length.out = 200L))) else seq_len(nrow(sub))
  sp <- sub[pick, , drop = FALSE]
  med <- apply(sp, 2L, stats::median, na.rm = TRUE)
  if (sum(med^2) > 1e-10) {
    d2 <- rowSums(sweep(sp, 2L, med, `-`)^2)
    return(idx1[pick[which.min(d2)]])
  }
  # Fallback if median is near zero (e.g. symmetric 50/50 within-chain switches): pick largest norm draw
  n2 <- rowSums(sp^2)
  idx1[pick[which.max(n2)]]
}

# ---- Per-Group Alignment Kernels ----

# Align one "permute" group using Stephens (2000) iterative relabeling + exact Hungarian assignment
sym_align_permute <- function(draws, group, chain_id, log_post, max_iter) {
  S <- nrow(draws)
  K <- group$K
  cnames <- colnames(draws)
  idx1 <- which(chain_id == unique(chain_id)[1L])

  # Locate present members in draws
  present <- list()
  for (m in group$members) {
    if (identical(m$kind, "var_tuple")) {
      col_list <- lapply(m$vars, function(v) sym_find_var_cols(cnames, v, m$dims))
      if (any(vapply(col_list, is.null, logical(1)))) next
      present[[length(present) + 1L]] <- c(m, list(col_list = col_list))
    } else {
      cols <- sym_find_var_cols(cnames, m$var, m$dims)
      if (is.null(cols)) next
      present[[length(present) + 1L]] <- c(m, list(cols = cols))
    }
  }

  # Continuous members eligible for the cost matrix
  cont_idx <- which(vapply(present, function(m) m$kind %in% c("axis", "var_tuple"), logical(1)))
  if (length(cont_idx) == 0L) {
    return(list(draws = draws, n_swapped = 0L, n_chain_flips = 0L))
  }
  # Prefer exclusive continuous members (critical for nested MLCA where wl/pz is shared with h)
  excl_idx <- cont_idx[vapply(present[cont_idx], function(m) isTRUE(m$exclusive), logical(1))]
  cost_idx <- if (length(excl_idx) > 0L) excl_idx else cont_idx

  # Extract standardized [S, L_m, K] blocks for cost computation
  blocks <- list()
  ref_flat <- list()
  for (ci in cost_idx) {
    m <- present[[ci]]
    if (identical(m$kind, "var_tuple")) {
      L <- length(m$col_list[[1L]])
      arr <- array(0, dim = c(S, L, K))
      for (k in seq_len(K)) arr[, , k] <- draws[, m$col_list[[k]], drop = FALSE]
    } else {
      dims <- m$dims
      ax <- m$axis
      col_arr <- array(m$cols, dim = dims)
      perm_ord <- c(setdiff(seq_along(dims), ax), ax)
      col_perm <- aperm(col_arr, perm_ord)
      L <- as.integer(length(m$cols) / K)
      col_mat <- matrix(col_perm, nrow = L, ncol = K)
      arr <- array(0, dim = c(S, L, K))
      for (k in seq_len(K)) arr[, , k] <- draws[, col_mat[, k], drop = FALSE]
    }
    sc <- stats::sd(as.numeric(arr))
    if (!is.finite(sc) || sc < 1e-6) sc <- 1
    blocks[[length(blocks) + 1L]] <- arr / sc
    ref_flat[[length(ref_flat) + 1L]] <- matrix(arr / sc, nrow = S, ncol = L * K)
  }

  # Choose an un-smeared reference draw from chain 1 (or highest log_post)
  ref_idx <- sym_pick_ref_draw(do.call(cbind, ref_flat), idx1, log_post)
  A_ref <- lapply(blocks, function(b) matrix(b[ref_idx, , ], nrow = dim(b)[2L], ncol = K))

  # Stephens (2000) iterative relabeling
  perm_mat <- matrix(rep(seq_len(K), each = S), nrow = S, ncol = K)
  for (it in seq_len(max_iter)) {
    new_perm <- matrix(0L, nrow = S, ncol = K)
    for (s in seq_len(S)) {
      C <- matrix(0, nrow = K, ncol = K)
      for (bi in seq_along(blocks)) {
        Xs <- matrix(blocks[[bi]][s, , ], nrow = dim(blocks[[bi]])[2L], ncol = K)
        Ref <- A_ref[[bi]]
        # C[k, k'] = ||Xs[, k] - Ref[, k']||^2
        # Vectorized via crossprod: ||x||^2 + ||r||^2 - 2 x^T r
        nx <- colSums(Xs^2)
        nr <- colSums(Ref^2)
        C <- C + outer(nx, nr, `+`) - 2 * crossprod(Xs, Ref)
      }
      new_perm[s, ] <- solve_lsap_min(C)
    }
    if (identical(new_perm, perm_mat)) break
    perm_mat <- new_perm
    # Update A_ref to the mean of aligned draws
    for (bi in seq_along(blocks)) {
      L <- dim(blocks[[bi]])[2L]
      acc <- matrix(0, nrow = L, ncol = K)
      for (s in seq_len(S)) {
        inv_p <- order(perm_mat[s, ])
        Xs <- matrix(blocks[[bi]][s, , ], nrow = L, ncol = K)
        acc <- acc + Xs[, inv_p, drop = FALSE]
      }
      A_ref[[bi]] <- acc / S
    }
  }

  # Identify draws where permutation is non-identity
  id_perm <- seq_len(K)
  swapped <- apply(perm_mat, 1L, function(p) !identical(as.integer(p), id_perm))
  swap_rows <- which(swapped)

  # Apply final permutations synchronously to EVERY present member
  if (length(swap_rows) > 0L) {
    for (m in present) {
      if (identical(m$kind, "axis")) {
        dims <- m$dims
        ax <- m$axis
        col_arr <- array(m$cols, dim = dims)
        col_perm <- aperm(col_arr, c(setdiff(seq_along(dims), ax), ax))
        L <- as.integer(length(m$cols) / K)
        col_mat <- matrix(col_perm, nrow = L, ncol = K)
        for (s in swap_rows) {
          inv_p <- order(perm_mat[s, ])
          vals <- matrix(draws[s, as.vector(col_mat)], nrow = L, ncol = K)
          draws[s, as.vector(col_mat)] <- as.vector(vals[, inv_p, drop = FALSE])
        }
      } else if (identical(m$kind, "var_tuple")) {
        L <- length(m$col_list[[1L]])
        all_cols <- unlist(m$col_list, use.names = FALSE)
        for (s in swap_rows) {
          inv_p <- order(perm_mat[s, ])
          vals <- matrix(draws[s, all_cols], nrow = L, ncol = K)
          draws[s, all_cols] <- as.vector(vals[, inv_p, drop = FALSE])
        }
      } else if (identical(m$kind, "value")) {
        cols <- m$cols
        for (s in swap_rows) {
          p <- perm_mat[s, ]
          zv <- draws[s, cols]
          zi <- as.integer(round(zv))
          ok <- !is.na(zi) & zi >= 1L & zi <= K
          zv[ok] <- p[zi[ok]]
          draws[s, cols] <- zv
        }
      } else if (identical(m$kind, "complement") && K == 2L) {
        cols <- m$cols
        draws[swap_rows, cols] <- 1 - draws[swap_rows, cols, drop = FALSE]
      } else if (identical(m$kind, "negate") && K == 2L) {
        cols <- m$cols
        draws[swap_rows, cols] <- -draws[swap_rows, cols, drop = FALSE]
      } else if (identical(m$kind, "binary_flip") && K == 2L) {
        cols <- m$cols
        draws[swap_rows, cols] <- 1 - draws[swap_rows, cols, drop = FALSE]
      }
    }
  }

  # Count chains whose modal permutation differs from chain 1's modal permutation
  n_chain_flips <- 0L
  uch <- unique(chain_id)
  if (length(uch) > 1L) {
    p_str <- apply(perm_mat, 1L, paste, collapse = ",")
    mode_of <- function(ch) {
      tb <- table(p_str[chain_id == ch])
      names(tb)[which.max(tb)]
    }
    m1 <- mode_of(uch[1L])
    n_chain_flips <- sum(vapply(uch[-1L], function(ch) !identical(mode_of(ch), m1), logical(1)))
  }

  list(draws = draws, n_swapped = length(swap_rows), n_chain_flips = as.integer(n_chain_flips))
}

# Align one "procrustes" group (orthogonal O(D) rotation/reflection + optional anchor centering)
sym_align_procrustes <- function(draws, group, chain_id, log_post, max_iter) {
  S <- nrow(draws)
  D <- group$D
  cnames <- colnames(draws)
  idx1 <- which(chain_id == unique(chain_id)[1L])

  cols_a <- sym_find_var_cols(cnames, group$anchors, group$dims_anchors)
  cols_z <- sym_find_var_cols(cnames, group$latents, group$dims_latents)
  if (is.null(cols_a) && is.null(cols_z)) {
    return(list(draws = draws, n_swapped = 0L, n_chain_flips = 0L))
  }
  use_z_as_anchor <- is.null(cols_a)
  anch_cols <- if (use_z_as_anchor) cols_z else cols_a
  anch_dims <- if (use_z_as_anchor) group$dims_latents else group$dims_anchors
  J <- anch_dims[1L]

  # Extract anchor matrices A[s, J, D]
  A_orig <- array(0, dim = c(S, J, D))
  for (s in seq_len(S)) {
    A_orig[s, , ] <- matrix(draws[s, anch_cols], nrow = J, ncol = D)
  }

  # Optional centroid centering (LSIRM)
  Z_orig <- NULL
  N <- 0L
  if (!use_z_as_anchor && !is.null(cols_z)) {
    N <- group$dims_latents[1L]
    Z_orig <- array(0, dim = c(S, N, D))
    for (s in seq_len(S)) {
      Z_orig[s, , ] <- matrix(draws[s, cols_z], nrow = N, ncol = D)
    }
  }
  if (isTRUE(group$center)) {
    for (s in seq_len(S)) {
      ctr <- colMeans(A_orig[s, , , drop = FALSE][1L, , ])
      A_orig[s, , ] <- sweep(A_orig[s, , ], 2L, ctr, `-`)
      if (!is.null(Z_orig)) {
        Z_orig[s, , ] <- sweep(Z_orig[s, , ], 2L, ctr, `-`)
      }
    }
  }

  # Reference anchor matrix from chain 1 (or highest log_post)
  A_flat <- matrix(A_orig, nrow = S, ncol = J * D)
  ref_idx <- sym_pick_ref_draw(A_flat, idx1, log_post)
  A_ref <- A_orig[ref_idx, , ]

  # Orthogonal Procrustes iterations (min(max_iter, 3L) rounds)
  R_list <- vector("list", S)
  A_cur <- A_orig
  n_rounds <- max(1L, min(as.integer(max_iter), 3L))
  for (it in seq_len(n_rounds)) {
    acc <- matrix(0, nrow = J, ncol = D)
    for (s in seq_len(S)) {
      As <- A_orig[s, , ]
      sv <- svd(crossprod(As, A_ref))
      Rs <- sv$u %*% t(sv$v)
      R_list[[s]] <- Rs
      Ar <- As %*% Rs
      A_cur[s, , ] <- Ar
      acc <- acc + Ar
    }
    A_ref <- acc / S
  }

  # Write rotated anchors and paired latents back to draws
  for (s in seq_len(S)) {
    draws[s, anch_cols] <- as.vector(A_cur[s, , ])
    if (!is.null(Z_orig)) {
      draws[s, cols_z] <- as.vector(Z_orig[s, , ] %*% R_list[[s]])
    }
  }

  # Diagnostics: count rotated draws and chain-level orientation shifts
  eye <- diag(D)
  n_swapped <- sum(vapply(R_list, function(R) max(abs(R - eye)) > 1e-4, logical(1)))
  n_chain_flips <- 0L
  uch <- unique(chain_id)
  if (length(uch) > 1L) {
    mean_R <- function(ch) Reduce(`+`, R_list[chain_id == ch]) / sum(chain_id == ch)
    R1 <- mean_R(uch[1L])
    n_chain_flips <- sum(vapply(uch[-1L], function(ch) sqrt(sum((mean_R(ch) - R1)^2)) > 0.3, logical(1)))
  }

  list(draws = draws, n_swapped = as.integer(n_swapped), n_chain_flips = as.integer(n_chain_flips))
}

# Align one "sign" group (factor-wise sign flipping + coupled paths & covariance/correlation matrices)
sym_align_sign <- function(draws, group, chain_id, log_post, max_iter) {
  S <- nrow(draws)
  M <- length(group$factors)
  cnames <- colnames(draws)
  idx1 <- which(chain_id == unique(chain_id)[1L])

  sgn_mat <- matrix(1, nrow = S, ncol = M)
  fac_cols <- vector("list", M)

  # Determine sign vector sgn_mat[, f] for each factor independently from its loadings (or latents fallback)
  for (f in seq_len(M)) {
    fac <- group$factors[[f]]
    load_cols <- integer()
    for (ld in fac$loadings) {
      all_c <- sym_find_var_cols(cnames, ld$var, ld$dims)
      if (!is.null(all_c)) load_cols <- c(load_cols, all_c[ld$elem_idx])
    }
    lat_cols <- integer()
    for (lt in fac$latents) {
      all_c <- sym_find_var_cols(cnames, lt$var, lt$dims)
      if (!is.null(all_c)) lat_cols <- c(lat_cols, all_c[lt$elem_idx])
    }
    fac_cols[[f]] <- unique(c(load_cols, lat_cols))
    anchor_cols <- if (length(load_cols) > 0L) load_cols else lat_cols
    if (length(anchor_cols) == 0L) next

    X <- draws[, anchor_cols, drop = FALSE]
    ref_idx <- sym_pick_ref_draw(X, idx1, log_post)
    ref_vec <- as.numeric(X[ref_idx, ])
    sgn_f <- rep(1, S)
    for (it in seq_len(max_iter)) {
      ip <- as.numeric(X %*% ref_vec)
      new_sgn <- ifelse(ip < 0, -1, 1)
      if (identical(new_sgn, sgn_f)) break
      sgn_f <- new_sgn
      ref_vec <- colMeans(X * sgn_f)
    }
    sgn_mat[, f] <- sgn_f
  }

  # Apply factor signs to loadings and latents
  for (f in seq_len(M)) {
    cols <- fac_cols[[f]]
    if (length(cols) == 0L) next
    flips <- which(sgn_mat[, f] < 0)
    if (length(flips) > 0L) {
      draws[flips, cols] <- -draws[flips, cols, drop = FALSE]
    }
  }

  # Apply bilinear signs to structural path coefficients
  for (bl in group$bilinear) {
    all_c <- sym_find_var_cols(cnames, bl$var, bl$dims)
    if (is.null(all_c)) next
    cols <- all_c[bl$elem_idx]
    s1 <- if (bl$f1 > 0L) sgn_mat[, bl$f1] else rep(1, S)
    s2 <- if (bl$f2 > 0L) sgn_mat[, bl$f2] else rep(1, S)
    flips <- which((s1 * s2) < 0)
    if (length(flips) > 0L) {
      draws[flips, cols] <- -draws[flips, cols, drop = FALSE]
    }
  }

  # Apply bilinear signs to off-diagonal elements of factor covariance / correlation matrices
  for (cm in group$cov_mats) {
    all_c <- sym_find_var_cols(cnames, cm$var, cm$dims)
    if (is.null(all_c)) next
    D <- cm$dims[1L]
    col_mat <- matrix(all_c, nrow = D, ncol = D)
    fmap <- cm$factor_map
    for (d1 in seq_len(D)) {
      for (d2 in seq_len(D)) {
        if (d1 == d2) next
        f1 <- fmap[d1]; f2 <- fmap[d2]
        if (f1 == 0L && f2 == 0L) next
        s1 <- if (f1 > 0L) sgn_mat[, f1] else rep(1, S)
        s2 <- if (f2 > 0L) sgn_mat[, f2] else rep(1, S)
        flips <- which((s1 * s2) < 0)
        if (length(flips) > 0L) {
          draws[flips, col_mat[d1, d2]] <- -draws[flips, col_mat[d1, d2]]
        }
      }
    }
  }

  n_swapped <- sum(apply(sgn_mat, 1L, function(r) any(r < 0)))
  n_chain_flips <- 0L
  uch <- unique(chain_id)
  if (length(uch) > 1L) {
    sig_str <- apply(sgn_mat, 1L, paste, collapse = ",")
    mode_of <- function(ch) {
      tb <- table(sig_str[chain_id == ch])
      names(tb)[which.max(tb)]
    }
    m1 <- mode_of(uch[1L])
    n_chain_flips <- sum(vapply(uch[-1L], function(ch) !identical(mode_of(ch), m1), logical(1)))
  }

  list(draws = draws, n_swapped = as.integer(n_swapped), n_chain_flips = as.integer(n_chain_flips))
}

#' Align MCMC draws across detected posterior symmetries
#'
#' Resolves exact label-switching (`"permute"`), orthogonal rotation/reflection
#' (`"procrustes"`), and factor sign-flipping (`"sign"`) across draws and chains
#' of a [jaba_graph()] model. Absent or unmonitored parameters are silently
#' skipped while all present members of each symmetry group are aligned
#' synchronously.
#'
#' @param g A `jaba_graph` object from [jaba_graph()].
#' @param draws Either a 2D numeric matrix (`total_draws x P`, chains stacked
#'   sequentially in rows) or a 3D numeric array (`[iter, chain, par]`).
#' @param chains Number of equal-length chains stacked in `draws` (ignored when
#'   `draws` is a 3D array), or an integer vector of length `nrow(draws)` giving
#'   each row's chain index.
#' @param log_post Optional numeric vector of log-posterior values (one per draw)
#'   used to pick the reference draw; when `NULL`, a representative draw from
#'   chain 1 is used.
#' @param max_iter Maximum number of Stephens / Procrustes / sign-alignment
#'   iterations (default `5L`).
#' @param symmetries Optional precomputed [graph_symmetries()] result. When
#'   `NULL`, computed via `graph_symmetries(g)`.
#' @return An object with the same dimensions and dimnames as `draws`, with an
#'   `"alignment"` attribute containing `n_groups`, `groups`, `n_swapped_draws`,
#'   `n_chain_flips`, and a one-line English `summary`.
#' @seealso [graph_symmetries()]
#' @export
align_draws <- function(g, draws, chains = 1L, log_post = NULL, max_iter = 5L, symmetries = NULL) {
  if (!inherits(g, "jaba_graph")) {
    stop("align_draws: `g` must be a `jaba_graph` object", call. = FALSE)
  }
  if (is.null(symmetries)) symmetries <- graph_symmetries(g)
  if (length(symmetries) == 0L) {
    out <- draws
    attr(out, "alignment") <- list(
      n_groups = 0L,
      groups = symmetries,
      n_swapped_draws = 0L,
      n_chain_flips = 0L,
      summary = "no symmetries detected"
    )
    return(out)
  }

  # Normalize 3D [iter, chain, par] or 2D [total_draws, par] input
  is_3d <- length(dim(draws)) == 3L
  orig_dim <- dim(draws)
  orig_dimnames <- dimnames(draws)
  if (is_3d) {
    n_it <- orig_dim[1L]
    n_ch <- orig_dim[2L]
    n_par <- orig_dim[3L]
    mat <- matrix(0, nrow = n_it * n_ch, ncol = n_par)
    for (ch in seq_len(n_ch)) {
      mat[(ch - 1L) * n_it + seq_len(n_it), ] <- draws[, ch, ]
    }
    colnames(mat) <- orig_dimnames[[3L]]
    chain_id <- rep(seq_len(n_ch), each = n_it)
  } else {
    if (!is.matrix(draws) || !is.numeric(draws)) {
      stop("align_draws: `draws` must be a numeric matrix or 3D array [iter, chain, par]", call. = FALSE)
    }
    mat <- draws
    S <- nrow(mat)
    if (length(chains) == 1L) {
      n_ch <- as.integer(chains)
      if (is.na(n_ch) || n_ch < 1L) stop("align_draws: `chains` must be a positive integer", call. = FALSE)
      if (S %% n_ch != 0L) {
        stop(sprintf("align_draws: nrow(draws) (%d) is not divisible by chains (%d)", S, n_ch), call. = FALSE)
      }
      chain_id <- rep(seq_len(n_ch), each = as.integer(S / n_ch))
    } else if (length(chains) == S) {
      chain_id <- as.integer(chains)
    } else {
      stop("align_draws: `chains` must be a single integer or a vector of length nrow(draws)", call. = FALSE)
    }
  }

  max_iter <- max(1L, as.integer(max_iter))
  total_swapped <- 0L
  total_chain_flips <- 0L
  parts <- character()

  for (gr in symmetries) {
    res <- switch(gr$type,
      permute = sym_align_permute(mat, gr, chain_id, log_post, max_iter),
      procrustes = sym_align_procrustes(mat, gr, chain_id, log_post, max_iter),
      sign = sym_align_sign(mat, gr, chain_id, log_post, max_iter),
      list(draws = mat, n_swapped = 0L, n_chain_flips = 0L)
    )
    mat <- res$draws
    total_swapped <- total_swapped + as.integer(res$n_swapped)
    total_chain_flips <- total_chain_flips + as.integer(res$n_chain_flips)
    parts <- c(parts, sprintf("%s (%d draw%s, %d chain flip%s)",
      gr$type, res$n_swapped, if (res$n_swapped == 1L) "" else "s",
      res$n_chain_flips, if (res$n_chain_flips == 1L) "" else "s"))
  }

  if (is_3d) {
    out <- array(0, dim = orig_dim, dimnames = orig_dimnames)
    n_it <- orig_dim[1L]
    n_ch <- orig_dim[2L]
    for (ch in seq_len(n_ch)) {
      out[, ch, ] <- mat[(ch - 1L) * n_it + seq_len(n_it), ]
    }
  } else {
    out <- mat
    dimnames(out) <- orig_dimnames
  }

  summary_str <- sprintf("aligned %d symmetry group%s: %s",
    length(symmetries), if (length(symmetries) == 1L) "" else "s", paste(parts, collapse = "; "))
  attr(out, "alignment") <- list(
    n_groups = length(symmetries),
    groups = symmetries,
    n_swapped_draws = as.integer(total_swapped),
    n_chain_flips = as.integer(total_chain_flips),
    summary = summary_str
  )
  out
}
