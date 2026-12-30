# Language-agnostic JSON Schema v1.0 + binary Fortran-order data exporter for certified GLLVAM graphs.
# Lives in jaba.graph so downstream backends (e.g. jaba.torch persistent PyTorch worker) consume a
# stable, zero-`:::` public specification directly from graph_gllvam_view().

spec_ast_to_json <- function(expr) {
  if (is.null(expr) || missing(expr)) return(list(kind = "const", val = 0))
  if (is.numeric(expr) || is.logical(expr)) {
    v <- as.numeric(expr)
    if (any(!is.finite(v))) {
      stop("graph_gllvam_spec: non-finite numeric constant in model AST: ", deparse1(expr), call. = FALSE)
    }
    if (length(v) == 1L) return(list(kind = "const", val = v))
    return(list(kind = "const_vec", val = I(v)))
  }
  if (is.name(expr)) {
    return(list(kind = "var", name = as.character(expr)))
  }
  if (!is.call(expr)) {
    stop("graph_gllvam_spec: unsupported AST node type: ", typeof(expr), call. = FALSE)
  }
  op <- if (is.name(expr[[1L]])) as.character(expr[[1L]]) else deparse1(expr[[1L]])
  if (op == "(") return(spec_ast_to_json(expr[[2L]]))
  if (op == "[") {
    target <- spec_ast_to_json(expr[[2L]])
    raw_idx <- as.list(expr)[-(1:2)]
    idx_list <- lapply(raw_idx, function(a) {
      if (missing(a) || (is.name(a) && identical(as.character(a), ""))) {
        list(kind = "slice_all")
      } else {
        spec_ast_to_json(a)
      }
    })
    return(list(kind = "index", target = target, idx = idx_list))
  }
  args <- lapply(as.list(expr)[-1L], spec_ast_to_json)
  if (op == "-" && length(args) == 1L) return(list(kind = "call", fn = "neg", args = args))
  if (op == "+" && length(args) == 1L) return(args[[1L]])
  list(kind = "call", fn = op, args = args)
}

# Inline deterministic (`<-`) nodes into an AST, preserving matrix-vector `%*%` indexing
spec_make_inliner <- function(g, dims) {
  nodes <- g$nodes
  data <- g$data
  det_nodes <- names(nodes)[vapply(nodes, \(x) x$op == "<-", logical(1))]
  if (length(det_nodes) == 0L) return(function(e) e)

  det_map <- list()
  bare_so_far <- list()
  for (dn in det_nodes) {
    rhs1 <- gllvam_ast_sub(nodes[[dn]]$rhs, det_map)
    rhs <- if (length(bare_so_far) > 0L) gllvam_ast_sub(rhs1, bare_so_far) else rhs1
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
          as.call(lapply(as.list(e), \(a) if (missing(a)) quote(expr = ) else push_ix(a)))
        }
        push_ix(r_expr)
      }
    })
    det_map[[paste0(".bare_", dn)]] <- rhs
    bare_so_far[[dn]] <- rhs
  }

  function(e) {
    e1 <- gllvam_ast_sub(e, det_map[det_nodes])
    gllvam_ast_sub(e1, bare_so_far)
  }
}

# Structurally collect all index variable symbols & indexed target symbols from ASTs
spec_scan_indexing <- function(exprs, data_names) {
  index_cols <- character()
  indexed_targets <- character()
  target_index_map <- list()
  walk <- function(e) {
    if (missing(e) || !is.call(e)) return()
    if (identical(e[[1L]], as.name("["))) {
      if (is.name(e[[2L]])) {
        tnm <- as.character(e[[2L]])
        indexed_targets <<- c(indexed_targets, tnm)
        ix_list <- as.list(e)[-(1:2)]
        ix_syms <- unlist(lapply(ix_list, function(a) if (!missing(a)) all.vars(a) else character()))
        d_syms <- intersect(ix_syms, data_names)
        if (length(d_syms) > 0L) {
          index_cols <<- c(index_cols, d_syms)
          target_index_map[[tnm]] <<- unique(c(target_index_map[[tnm]], d_syms))
        }
      } else {
        walk(e[[2L]])
      }
      for (a in as.list(e)[-(1:2)]) if (!missing(a)) walk(a)
      return()
    }
    for (a in as.list(e)[-1L]) if (!missing(a)) walk(a)
  }
  for (ex in exprs) walk(ex)
  list(
    index_cols = unique(index_cols),
    indexed_targets = unique(indexed_targets),
    target_index_map = target_index_map
  )
}

# Extract ordered(axis = ...) and fix(values) wrappers from a parameter node's rhs
spec_parse_wrappers <- function(rhs, dm, data, var_name = "") {
  ordered_axis <- NULL
  fix_vals <- NULL
  cur <- rhs
  while (is.call(cur) && is.name(cur[[1L]])) {
    fn <- as.character(cur[[1L]])
    if (fn == "ordered") {
      oargs <- as.list(cur)[-(1:2)]
      ax <- oargs$axis %||% (if (length(oargs) >= 1L) oargs[[1L]] else NULL)
      if (is.null(ax)) {
        if (length(dm) == 1L) {
          ordered_axis <- 1L
        } else if (length(dm) == 2L) {
          ordered_axis <- 2L
        } else {
          stop(sprintf("graph_gllvam_spec: ordered() on %dD `%s` requires explicit `axis =`", length(dm), var_name),
               call. = FALSE)
        }
      } else {
        ordered_axis <- as.integer(eval(ax, envir = data))
      }
      cur <- cur[[2L]]
    } else if (fn == "fix") {
      fargs <- as.list(cur)[-(1:2)]
      fnm <- names(fargs) %||% rep("", length(fargs))
      if ("as_data" %in% fnm && isTRUE(eval(fargs[["as_data"]], envir = data))) {
        stop(sprintf("graph_gllvam_spec: fix(..., as_data = TRUE) on `%s` is not supported by GLLVAM spec export", var_name),
             call. = FALSE)
      }
      val_idx <- which(fnm != "as_data")
      raw_fix <- eval(fargs[[val_idx[1L]]], envir = data)
      n_el <- prod(dm)
      if (length(raw_fix) == 1L) raw_fix <- rep(raw_fix, n_el)
      fv <- as.numeric(as.vector(raw_fix))
      if (length(fv) != n_el) {
        stop(sprintf("graph_gllvam_spec: fix() length %d does not match parameter dim %d", length(fv), n_el), call. = FALSE)
      }
      fix_vals <- fv
      cur <- cur[[2L]]
    } else {
      break
    }
  }
  list(ordered_axis = ordered_axis, fix_vals = fix_vals, base = cur)
}

# Canonicalize named/positional prior arguments using exact 2-pass R-style matching
spec_canonical_prior_args <- function(dist, raw_args, inline_fn) {
  raw_args <- raw_args %||% list()
  nms <- names(raw_args)
  if (!is.null(nms)) {
    drop_keys <- if (identical(dist, "uniform")) c("dim", "observed") else c("dim", "observed", "lower", "upper")
    keep <- which(!(nms %in% drop_keys))
    raw_args <- raw_args[keep]
    nms <- nms[keep]
  } else {
    nms <- rep("", length(raw_args))
  }

  # An argument that no slot knows stops here: the default in its place would be another prior without a word
  match_slots <- function(slots, other = character()) {
    n_slots <- length(slots)
    out <- vector("list", n_slots)
    matched <- logical(n_slots)
    used <- logical(length(raw_args))

    # Pass 1: match by explicit argument name
    for (s in seq_len(n_slots)) {
      for (k in slots[[s]]$keys) {
        w <- which(!used & nms == k)
        if (length(w) > 0L) {
          out[[s]] <- raw_args[[w[1L]]]
          matched[s] <- TRUE
          used[w[1L]] <- TRUE
          break
        }
      }
    }
    # Pass 2: assign remaining unnamed positional args in order to unmatched slots
    rem_pos <- which(!used & !nzchar(nms))
    p_idx <- 1L
    for (s in seq_len(n_slots)) {
      if (!matched[s]) {
        if (p_idx <= length(rem_pos)) {
          out[[s]] <- raw_args[[rem_pos[p_idx]]]
          used[rem_pos[p_idx]] <- TRUE
          p_idx <- p_idx + 1L
          matched[s] <- TRUE
        } else {
          out[[s]] <- slots[[s]]$default
        }
      }
    }
    left <- setdiff(nms[!used], other)
    if (length(left) > 0L) stop(sprintf("graph_gllvam_spec: %s() has an argument `%s` that the export does not know", dist, left[1L]), call. = FALSE)
    out
  }

  out_exprs <- switch(
    dist,
    normal = match_slots(list(
      list(keys = c("mean", "mu"), default = quote(0)),
      list(keys = c("sd", "sigma"), default = quote(1))
    )),
    lognormal = match_slots(list(
      list(keys = c("meanlog", "mean", "mu"), default = quote(0)),
      list(keys = c("sdlog", "sd", "sigma"), default = quote(1))
    )),
    half_normal = match_slots(list(
      list(keys = c("sd", "sigma"), default = quote(1))
    )),
    half_t = match_slots(list(
      list(keys = c("df", "nu"), default = quote(3)),
      list(keys = c("sd", "sigma", "scale"), default = quote(1))
    )),
    gamma = {
      res <- match_slots(list(
        list(keys = c("shape", "alpha"), default = quote(2)),
        list(keys = c("rate", "beta"), default = NULL)
      ), other = "scale")
      sh <- res[[1L]]
      rt <- res[[2L]]
      if (is.null(rt)) {
        w_sc <- which(nms == "scale")
        rt <- if (length(w_sc) > 0L) call("/", quote(1), raw_args[[w_sc[1L]]]) else quote(2)
      }
      list(sh, rt)
    },
    inv_gamma = match_slots(list(
      list(keys = c("alpha", "shape"), default = quote(2)),
      list(keys = c("beta", "scale"), default = quote(1))
    )),
    pc_sd = match_slots(list(
      list(keys = c("u"), default = quote(1)),
      list(keys = c("alpha"), default = quote(0.01))
    )),
    pc_prec = match_slots(list(
      list(keys = c("u"), default = quote(1)),
      list(keys = c("alpha"), default = quote(0.01))
    )),
    exponential = match_slots(list(
      list(keys = c("lam", "rate", "lambda"), default = quote(1))
    )),
    beta = match_slots(list(
      list(keys = c("shape1", "alpha", "a"), default = quote(2)),
      list(keys = c("shape2", "beta", "b"), default = quote(2))
    )),
    uniform = match_slots(list(
      list(keys = c("min", "lower", "a"), default = quote(0)),
      list(keys = c("max", "upper", "b"), default = quote(1))
    )),
    dirichlet = match_slots(list(
      list(keys = c("alpha", "concentration"), default = quote(1))
    )),
    lkj_corr = match_slots(list(
      list(keys = c("eta", "shape"), default = quote(1))
    )),
    lkj = match_slots(list(
      list(keys = c("eta", "shape"), default = quote(1))
    )),
    lkj_corr_cholesky = match_slots(list(
      list(keys = c("eta", "shape"), default = quote(1))
    )),
    inv_wishart = match_slots(list(
      list(keys = c("df", "nu"), default = quote(3)),
      list(keys = c("Sigma", "S", "scale", "Psi"), default = quote(1))
    )),
    student_t = match_slots(list(
      list(keys = c("df", "nu"), default = quote(3)),
      list(keys = c("mean", "mu", "loc"), default = quote(0)),
      list(keys = c("sd", "sigma", "scale"), default = quote(1))
    )),
    t = match_slots(list(
      list(keys = c("df", "nu"), default = quote(3)),
      list(keys = c("mean", "mu", "loc"), default = quote(0)),
      list(keys = c("sd", "sigma", "scale"), default = quote(1))
    )),
    unname(raw_args)
  )
  lapply(out_exprs, \(e) spec_ast_to_json(inline_fn(e)))
}

# Build symbolic Layer 2 Hessian sparsity pattern (likelihood cliques + Layer 2 prior coupling + structured blocks)
spec_hessian_sparsity <- function(g, view, u_blocks, obs_names, outcomes_spec, inline_fn, target_index_map, clean_data) {
  u_meta <- list()
  off <- 0L
  for (blk in u_blocks) {
    ud <- as.integer(blk$unc_dim)
    u_meta[[blk$var]] <- list(offset = off, dim = ud, nat_dim = as.integer(blk$dim),
                              bijector = blk$bijector, has_fix = !is.null(blk$fix_vals),
                              has_ord = !is.null(blk$ordered_axis))
    off <- off + ud
  }
  q_u <- off
  if (q_u == 0L) return(list(q_u = 0L, rows = I(integer()), cols = I(integer())))

  adj <- lapply(seq_len(q_u), \(i) integer())
  add_clique <- function(idx0) {
    idx0 <- sort(unique(idx0[!is.na(idx0)]))
    k <- length(idx0)
    if (k <= 1L) return()
    for (a in seq_len(k - 1L)) {
      ia <- idx0[a] + 1L
      adj[[ia]] <<- c(adj[[ia]], idx0[(a + 1L):k])
    }
  }

  # 1. Structured blocks (simplex, corr, cov, ordered) couple their internal unconstrained coordinates
  for (blk in u_blocks) {
    m <- u_meta[[blk$var]]
    if ((blk$bijector %in% c("simplex", "corr", "corr_cholesky", "cov") || m$has_ord) && m$dim > 1L) {
      add_clique(seq.int(m$offset, m$offset + m$dim - 1L))
    }
  }

  # 2. Layer 2 prior-to-prior coupling edges
  u_names <- names(u_meta)
  for (blk in u_blocks) {
    v <- blk$var
    prior_vars <- intersect(all.vars(inline_fn(g$nodes[[v]]$rhs)), setdiff(u_names, v))
    if (length(prior_vars) > 0L) {
      mv <- u_meta[[v]]
      v_idx <- if (mv$dim > 0L) seq.int(mv$offset, mv$offset + mv$dim - 1L) else integer()
      for (pv in prior_vars) {
        mp <- u_meta[[pv]]
        p_idx <- if (mp$dim > 0L) seq.int(mp$offset, mp$offset + mp$dim - 1L) else integer()
        add_clique(c(v_idx, p_idx))
      }
    }
  }

  # 3. Likelihood & Layer 1 cliques (per outcome)
  l1_vars <- c(view$slot3_latent$layer1_cont$vars, view$slot3_latent$layer1_disc$vars)
  lik_exprs <- c(
    lapply(obs_names, \(ov) inline_fn(g$nodes[[ov]]$rhs)),
    lapply(l1_vars, \(lv) inline_fn(g$nodes[[lv]]$rhs))
  )

  # Any multi-outcome model with differing lengths or structured/fixed/2D blocks treats those blocks densely (always safe!)
  obs_lens <- vapply(outcomes_spec, `[[`, integer(1), "n_obs")
  single_obs_len <- length(unique(obs_lens)) == 1L
  n_obs <- obs_lens[1L]
  unit_col <- outcomes_spec[[1L]]$plate

  var_index_col <- list()
  global_u_vars <- character()
  for (blk in u_blocks) {
    v <- blk$var
    m <- u_meta[[v]]
    if (m$dim == 0L) next
    cols_v <- intersect(target_index_map[[v]] %||% character(), names(clean_data))
    if (single_obs_len && !(blk$bijector %in% c("simplex", "corr", "corr_cholesky", "cov")) &&
        !m$has_fix && !m$has_ord && length(blk$shape) == 1L &&
        length(cols_v) == 1L && length(clean_data[[cols_v]]) == n_obs) {
      var_index_col[[v]] <- cols_v
    } else if (any(vapply(lik_exprs, \(e) v %in% all.vars(e), logical(1)))) {
      global_u_vars <- c(global_u_vars, v)
    }
  }

  global_idx0 <- unlist(lapply(global_u_vars, \(v) {
    m <- u_meta[[v]]
    seq.int(m$offset, m$offset + m$dim - 1L)
  }), use.names = FALSE)
  if (length(global_idx0) > 1L) add_clique(global_idx0)

  if (length(var_index_col) > 0L) {
    if (!is.null(unit_col) && unit_col %in% names(clean_data)) {
      by_unit <- split(seq_len(n_obs), as.integer(clean_data[[unit_col]]))
    } else {
      by_unit <- as.list(seq_len(n_obs))
    }
    seen_sigs <- new.env(hash = TRUE, parent = emptyenv())
    col_vecs <- lapply(var_index_col, \(cn) as.integer(clean_data[[cn]]))
    for (rows in by_unit) {
      touched <- integer()
      for (v in names(col_vecs)) {
        m <- u_meta[[v]]
        vals <- unique(col_vecs[[v]][rows])
        vals <- vals[!is.na(vals) & vals >= 1L & vals <= m$dim]
        if (length(vals) > 0L) touched <- c(touched, m$offset + vals - 1L)
      }
      if (length(touched) > 0L) {
        touched_all <- c(global_idx0, touched)
        sig <- paste(sort(unique(touched_all)), collapse = ",")
        if (!exists(sig, envir = seen_sigs, inherits = FALSE)) {
          assign(sig, TRUE, envir = seen_sigs)
          add_clique(touched_all)
        }
      }
    }
  }

  rows_out <- seq.int(0L, q_u - 1L)
  cols_out <- seq.int(0L, q_u - 1L)
  for (i in seq_len(q_u)) {
    nb <- unique(adj[[i]])
    nb <- nb[!is.na(nb) & nb > (i - 1L)]
    if (length(nb) > 0L) {
      rows_out <- c(rows_out, rep.int(i - 1L, length(nb)), nb)
      cols_out <- c(cols_out, nb, rep.int(i - 1L, length(nb)))
    }
  }
  list(q_u = q_u, rows = I(as.integer(rows_out)), cols = I(as.integer(cols_out)))
}

#' Export a certified GLLVAM `jaba_graph` to JSON Schema v1.0 + binary Fortran-order data
#'
#' Produces a language-agnostic specification (`spec.json`) and lossless little-endian binary
#' array pack (`data.bin`, Fortran column-major `order = "F"`) suitable for external inference
#' engines such as `jaba.torch`'s persistent Python PyTorch worker.
#'
#' @param g A `jaba_graph` from [jaba_graph()].
#' @param out_dir Optional directory path where `spec.json` and `data.bin` are written. When
#'   `NULL`, returns the in-memory `spec` list without writing files.
#' @param allow_3pl Logical; whether to certify 3PL/4PL guessing expressions.
#' @return A list with `spec`, `view`, and (when `out_dir` is provided) `spec_path` and `bin_path`.
#' @export
graph_gllvam_spec <- function(g, out_dir = NULL, allow_3pl = TRUE) {
  view <- graph_gllvam_view(g, allow_3pl = allow_3pl)
  graph_gllvam_validate(view)

  decl <- g$cache$decl_ir %||% ir_compile_decls(g)
  nodes <- g$nodes
  dims <- gllvam_resolve_shapes(nodes, decl$dims, g$data)
  inline_fn <- spec_make_inliner(g, dims)
  empty_map <- structure(list(), names = character(0))

  obs_names <- names(view$slot1_outcomes)
  if (length(obs_names) == 0L) stop("graph_gllvam_spec: graph has no observed outcome nodes", call. = FALSE)

  l1_c_vars <- view$slot3_latent$layer1_cont$vars
  l1_d_vars <- view$slot3_latent$layer1_disc$vars
  all_l1 <- c(l1_c_vars, l1_d_vars)

  # Structural scan of all ASTs for index columns & indexed targets
  all_inlined <- lapply(nodes, \(x) inline_fn(x$rhs))
  idx_scan <- spec_scan_indexing(all_inlined, names(g$data))

  # Primary Layer 1 plate & unit count
  primary_plate <- view$slot3_latent$layer1_cont$plate
  if ((is.null(primary_plate) || is.na(primary_plate)) && length(l1_d_vars) > 0L) {
    cand <- idx_scan$target_index_map[[l1_d_vars[1L]]]
    if (length(cand) > 0L && cand[1L] %in% names(g$data)) primary_plate <- cand[1L]
  }
  if (is.na(primary_plate %||% NA_character_)) primary_plate <- NULL

  # Per-outcome plate detection (supports multi-outcome models with differing lengths like ctar/mnar/riclpm!)
  find_first_l1_plate <- function(expr, n_ov) {
    found <- NULL
    walk <- function(e) {
      if (!is.null(found) || missing(e) || !is.call(e)) return()
      if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% all_l1) {
        ix1 <- e[[3L]]
        if (is.name(ix1)) {
          cn <- as.character(ix1)
          if (cn %in% names(g$data) && length(g$data[[cn]]) == n_ov) { found <<- cn; return() }
        }
      }
      for (a in as.list(e)[-1L]) if (!missing(a)) walk(a)
    }
    walk(expr)
    found
  }

  outcomes_spec <- list()
  all_obs_cols <- character()
  for (ov in obs_names) {
    nd <- nodes[[ov]]
    ov_info <- view$slot1_outcomes[[ov]]
    lk <- gllvam_extract_outcome_link(nd, allow_3pl = allow_3pl, disc_lats = l1_d_vars, inline_fn = inline_fn)
    eta_inlined <- inline_fn(lk$eta)
    extra_inlined <- lapply(lk$extra, inline_fn)
    y_val <- g$data[[ov]]
    n_ov <- as.integer(length(y_val))
    ov_plate <- find_first_l1_plate(eta_inlined, n_ov)
    if (is.null(ov_plate) && !is.null(primary_plate) && length(g$data[[primary_plate]]) == n_ov) {
      ov_plate <- primary_plate
    }
    # Which data columns appear in this outcome with length n_ov?
    ov_vars <- unique(c(ov, all.vars(eta_inlined), unlist(lapply(extra_inlined, all.vars))))
    ov_obs_cols <- Filter(function(vn) {
      vn %in% names(g$data) && is.null(dim(g$data[[vn]])) && length(g$data[[vn]]) == n_ov &&
        !(vn %in% idx_scan$indexed_targets && vn != ov)
    }, ov_vars)
    if (!is.null(ov_plate)) ov_obs_cols <- unique(c(ov_obs_cols, ov_plate))
    all_obs_cols <- unique(c(all_obs_cols, ov_obs_cols))

    extra_json <- if (length(extra_inlined) > 0L) lapply(extra_inlined, spec_ast_to_json) else empty_map
    outcomes_spec[[ov]] <- list(
      name = ov,
      dist = ov_info$dist,
      link = ov_info$link,
      n_obs = n_ov,
      plate = ov_plate,
      obs_cols = I(ov_obs_cols),
      eta_ast = spec_ast_to_json(eta_inlined),
      extra_asts = extra_json
    )
  }
  n_obs <- as.integer(outcomes_spec[[1L]]$n_obs)

  index_cols <- unique(c(primary_plate, unlist(lapply(outcomes_spec, `[[`, "plate")), idx_scan$index_cols))
  index_cols <- intersect(index_cols, names(g$data))

  # Sanitize & validate data columns
  clean_data <- list()
  for (nm in names(g$data)) {
    val <- g$data[[nm]]
    is_obs_y <- nm %in% obs_names
    is_idx <- nm %in% index_cols

    if (is.factor(val) || is.character(val)) {
      if (is_idx) {
        lvls <- if (is.factor(val)) levels(val) else sort(unique(val[!is.na(val)]))
        val <- as.integer(match(as.character(val), lvls))
      } else {
        next
      }
    }
    if (!is.numeric(val) && !is.logical(val)) next

    if (is_obs_y) {
      dv <- as.double(val)
      if (any(is.infinite(dv))) {
        stop(sprintf("graph_gllvam_spec: observed outcome `%s` contains Inf/-Inf", nm), call. = FALSE)
      }
      if (!is.null(dim(val))) dim(dv) <- dim(val)
      clean_data[[nm]] <- dv
      next
    }

    if (is_idx) {
      flat <- as.double(val)
      if (anyNA(flat) || any(!is.finite(flat))) {
        stop(sprintf("graph_gllvam_spec: index column `%s` contains NA or non-finite values", nm), call. = FALSE)
      }
      if (any(flat != round(flat)) || any(flat < 1) || any(flat > 2147483647)) {
        stop(sprintf("graph_gllvam_spec: index column `%s` must contain positive 1-based integers (got range [%g, %g])",
                     nm, min(flat), max(flat)), call. = FALSE)
      }
      iv <- as.integer(flat)
      if (!is.null(dim(val))) dim(iv) <- dim(val)
      clean_data[[nm]] <- iv
      next
    }

    if (is.logical(val)) {
      dv <- as.double(val)
      if (!is.null(dim(val))) dim(dv) <- dim(val)
      clean_data[[nm]] <- dv
    } else if (is.integer(val) && !anyNA(val)) {
      clean_data[[nm]] <- val
    } else {
      dv <- as.double(val)
      if (any(is.infinite(dv))) {
        stop(sprintf("graph_gllvam_spec: data variable `%s` contains Inf/-Inf", nm), call. = FALSE)
      }
      if (!is.null(dim(val))) dim(dv) <- dim(val)
      clean_data[[nm]] <- dv
    }
  }

  # Derive n_units from L1 declaration dim (falling back to max(primary_plate) or n_obs)
  l1_first <- all_l1[1L]
  n_units <- if (!is.null(l1_first) && !is.na(l1_first) && !is.null(dims[[l1_first]])) {
    as.integer(dims[[l1_first]][1L])
  } else if (!is.null(primary_plate) && primary_plate %in% names(clean_data)) {
    as.integer(max(clean_data[[primary_plate]], na.rm = TRUE))
  } else {
    n_obs
  }
  if (!is.null(primary_plate) && primary_plate %in% names(clean_data)) {
    if (max(clean_data[[primary_plate]]) > n_units) {
      stop(sprintf("graph_gllvam_spec: `%s` has index %d > n_units (%d)",
                   primary_plate, max(clean_data[[primary_plate]]), n_units), call. = FALSE)
    }
  }

  # Layer 1 Continuous (supporting normal AND multi_normal with cov / sd + corr)
  l1_cont_specs <- lapply(l1_c_vars, function(lv) {
    nd <- nodes[[lv]]
    dm <- as.integer(dims[[lv]] %||% 1L)
    wrap_l1 <- spec_parse_wrappers(nd$rhs, dm, g$data, var_name = lv)
    if (!is.null(wrap_l1$fix_vals)) {
      stop(sprintf("graph_gllvam_spec: fix() on integrated Layer 1 latent `%s` is not supported by GLLVAM spec export", lv),
           call. = FALSE)
    }
    ncol_k <- if (length(dm) >= 2L) dm[2L] else 1L
    mu_raw <- nd$args$mean %||% nd$args$mu %||% nd$args[[1L]] %||% quote(0)
    if (isTRUE(nd$dist %in% c("multi_normal", "mvnorm"))) {
      if (!is.null(nd$args$prec)) {
        stop(sprintf("graph_gllvam_spec: multi_normal(prec = ...) on Layer 1 latent `%s` is not supported by GLLVAM spec export (use `cov =` or `sd =` + `corr =`)", lv),
             call. = FALSE)
      }
      list(
        var = lv,
        dist = "multi_normal",
        dim = as.integer(prod(dm)),
        shape = I(dm),
        n_cols = as.integer(ncol_k),
        plate = primary_plate,
        mean_ast = spec_ast_to_json(inline_fn(mu_raw)),
        cov_ast = if (!is.null(nd$args$cov)) spec_ast_to_json(inline_fn(nd$args$cov)) else NULL,
        sd_ast = if (!is.null(nd$args$sd %||% nd$args$sigma)) spec_ast_to_json(inline_fn(nd$args$sd %||% nd$args$sigma)) else NULL,
        corr_ast = if (!is.null(nd$args$corr)) spec_ast_to_json(inline_fn(nd$args$corr)) else NULL
      )
    } else {
      sd_raw <- nd$args$sd %||% nd$args$sigma %||% nd$args[[2L]] %||% quote(1)
      list(
        var = lv,
        dist = "normal",
        dim = as.integer(prod(dm)),
        shape = I(dm),
        n_cols = as.integer(ncol_k),
        plate = primary_plate,
        mean_ast = spec_ast_to_json(inline_fn(mu_raw)),
        sd_ast = spec_ast_to_json(inline_fn(sd_raw))
      )
    }
  })

  # Layer 1 Discrete (supporting categorical(prob=...), categorical(logit=...), and multi-column bernoulli(pk, dim=c(N,K)))
  l1_disc_specs <- lapply(l1_d_vars, function(dv) {
    nd <- nodes[[dv]]
    dm <- as.integer(dims[[dv]] %||% 1L)
    wrap_d1 <- spec_parse_wrappers(nd$rhs, dm, g$data, var_name = dv)
    if (!is.null(wrap_d1$fix_vals)) {
      stop(sprintf("graph_gllvam_spec: fix() on integrated Layer 1 discrete latent `%s` is not supported by GLLVAM spec export", dv),
           call. = FALSE)
    }
    ncol_k <- if (length(dm) >= 2L) dm[2L] else 1L
    has_logit <- !is.null(nd$args$logit)
    prob_raw <- if (has_logit) nd$args$logit else (nd$args$prob %||% nd$args$p %||% nd$args[[1L]])
    list(
      var = dv,
      dist = nd$dist,
      dim = as.integer(prod(dm)),
      shape = I(dm),
      n_cols = as.integer(ncol_k),
      plate = primary_plate,
      n_classes = as.integer(view$counts$C_classes),
      prob_link = if (has_logit) "logit" else "prob",
      prob_ast = spec_ast_to_json(inline_fn(prob_raw))
    )
  })

  # Layer 2 u & Layer 3 h parameter blocks (supporting ordered, fix, corr, cov, interval, simplex)
  prior_block_spec <- function(v, layer_tag) {
    nd <- nodes[[v]]
    dist <- nd$dist %||% "normal"
    bij <- gllvam_bijector_of(dist)
    dm <- as.integer(dims[[v]] %||% 1L)
    nat_dim <- as.integer(prod(dm))
    wrap <- spec_parse_wrappers(nd$rhs, dm, g$data, var_name = v)
    base_nms <- if (is.call(wrap$base)) (names(wrap$base) %||% character()) else character()
    arg_nms <- names(nd$args %||% list()) %||% character()
    if (!identical(dist, "uniform") && any(c("lower", "upper") %in% c(base_nms, arg_nms))) {
      stop(sprintf("graph_gllvam_spec: truncated bounds (`lower`/`upper`) on `%s` (%s) are not supported by GLLVAM spec export", v, dist),
           call. = FALSE)
    }

    unc_dim <- if (!is.null(wrap$fix_vals)) {
      as.integer(sum(is.na(wrap$fix_vals)))
    } else if (identical(bij, "simplex")) {
      as.integer(nat_dim - 1L)
    } else if (bij %in% c("corr", "corr_cholesky") && length(dm) == 2L) {
      as.integer(dm[1L] * (dm[1L] - 1L) / 2L)
    } else if (identical(bij, "cov") && length(dm) == 2L) {
      as.integer(dm[1L] * (dm[1L] + 1L) / 2L)
    } else {
      nat_dim
    }

    list(
      var = v,
      layer = layer_tag,
      dist = dist,
      bijector = bij,
      dim = nat_dim,
      shape = I(dm),
      unc_dim = unc_dim,
      ordered_axis = wrap$ordered_axis,
      fix_vals = if (!is.null(wrap$fix_vals)) I(wrap$fix_vals) else NULL,
      arg_asts = spec_canonical_prior_args(dist, nd$args, inline_fn)
    )
  }

  u_vars <- intersect(names(nodes), c(names(view$slot3_latent$layer2_u$gmrf_blocks),
                                      names(view$slot3_latent$layer2_u$smooth_blocks)))
  l2_blocks <- lapply(u_vars, prior_block_spec, layer_tag = "layer2_u")
  h_vars <- intersect(names(nodes), view$slot4_priors_hyper$names)
  l3_blocks <- lapply(h_vars, prior_block_spec, layer_tag = "layer3_h")

  hess_pattern <- spec_hessian_sparsity(
    g, view, l2_blocks, obs_names, outcomes_spec,
    inline_fn = inline_fn, target_index_map = idx_scan$target_index_map,
    clean_data = clean_data
  )

  # Pack data.bin in raw Fortran column-major order
  data_manifest <- empty_map
  spec_path <- NULL
  bin_path <- NULL
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    bin_path <- file.path(out_dir, "data.bin")
    con <- file(bin_path, "wb")
    byte_off <- 0
    tryCatch({
      for (nm in names(clean_data)) {
        val <- clean_data[[nm]]
        shp <- if (!is.null(dim(val))) as.integer(dim(val)) else as.integer(length(val))
        flat <- as.vector(val)
        if (is.integer(val)) {
          writeBin(flat, con, size = 4L, endian = "little")
          nbytes <- 4 * length(flat)
          dtype <- "int32"
        } else {
          writeBin(as.double(flat), con, size = 8L, endian = "little")
          nbytes <- 8 * length(flat)
          dtype <- "float64"
        }
        data_manifest[[nm]] <- list(
          dtype = dtype,
          order = "F",
          shape = I(shp),
          is_scalar = is.null(dim(val)) && length(flat) == 1L && !(nm %in% idx_scan$indexed_targets) && !(nm %in% all_obs_cols),
          offset = byte_off,
          nbytes = nbytes
        )
        byte_off <- byte_off + nbytes
      }
    }, finally = close(con))
  }

  spec <- list(
    schema_version = "1.0",
    certified = isTRUE(view$certified),
    counts = list(
      d_theta = as.integer(view$counts$d_theta),
      C_classes = as.integer(view$counts$C_classes),
      dim_h = as.integer(sum(vapply(l3_blocks, `[[`, integer(1), "unc_dim"))),
      q_u = as.integer(sum(vapply(l2_blocks, `[[`, integer(1), "unc_dim"))),
      n_units = as.integer(n_units),
      n_obs = as.integer(n_obs)
    ),
    primary_plate = primary_plate,
    index_cols = I(index_cols),
    obs_cols = I(all_obs_cols),
    indexed_data_cols = I(intersect(idx_scan$indexed_targets, names(clean_data))),
    outcomes = unname(outcomes_spec),
    layer1_cont = l1_cont_specs,
    layer1_disc = l1_disc_specs,
    layer2_u = l2_blocks,
    layer3_h = l3_blocks,
    hessian_pattern = hess_pattern,
    data_manifest = data_manifest
  )

  if (!is.null(out_dir)) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("graph_gllvam_spec: package `jsonlite` is required when `out_dir` is specified", call. = FALSE)
    }
    spec_path <- file.path(out_dir, "spec.json")
    jsonlite::write_json(spec, spec_path, auto_unbox = TRUE, null = "null", na = "null", digits = NA, pretty = FALSE)
  }
  list(spec = spec, view = view, spec_path = spec_path, bin_path = bin_path)
}
