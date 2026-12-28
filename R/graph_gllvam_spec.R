# Language-agnostic JSON Schema v1.0 + binary Fortran-order data exporter for certified GLLVAM graphs.
# Lives in jaba.ir so downstream backends (e.g. jaba.torch persistent PyTorch worker) consume a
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
  for (dn in det_nodes) {
    rhs <- gllvam_ast_sub(nodes[[dn]]$rhs, det_map)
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
  }

  function(e) {
    bare_map <- stats::setNames(lapply(det_nodes, \(dn) det_map[[paste0(".bare_", dn)]]), det_nodes)
    e1 <- gllvam_ast_sub(e, det_map[det_nodes])
    gllvam_ast_sub(e1, bare_map)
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

# Canonicalize named/positional prior arguments so reversed named args (e.g. normal(sd=2, mean=0))
# never silently swap parameters in downstream backends.
spec_canonical_prior_args <- function(dist, raw_args, inline_fn) {
  raw_args <- raw_args %||% list()
  nms <- names(raw_args)
  if (!is.null(nms)) {
    keep <- which(!(nms %in% c("dim", "observed", "lower", "upper")))
    raw_args <- raw_args[keep]
    nms <- nms[keep]
  } else {
    nms <- rep("", length(raw_args))
  }
  get_arg <- function(keys, pos, default = NULL) {
    for (k in keys) {
      w <- which(nms == k)
      if (length(w) > 0L) return(raw_args[[w[1L]]])
    }
    # Positional fallback: pick pos-th unnamed argument if available, else pos-th overall
    unnamed <- which(!nzchar(nms))
    if (length(unnamed) >= pos) return(raw_args[[unnamed[pos]]])
    if (length(raw_args) >= pos && !nzchar(nms[pos])) return(raw_args[[pos]])
    default
  }

  out_exprs <- switch(
    dist,
    normal = list(get_arg(c("mean", "mu"), 1L, quote(0)), get_arg(c("sd", "sigma"), 2L, quote(1))),
    lognormal = list(get_arg(c("meanlog", "mean", "mu"), 1L, quote(0)),
                     get_arg(c("sdlog", "sd", "sigma"), 2L, quote(1))),
    half_normal = list(get_arg(c("sd", "sigma"), 1L, quote(1))),
    half_t = list(get_arg(c("df", "nu"), 1L, quote(3)), get_arg(c("sd", "sigma", "scale"), 2L, quote(1))),
    gamma = {
      sh <- get_arg(c("shape", "alpha"), 1L, quote(2))
      rt <- get_arg(c("rate", "beta"), 2L, NULL)
      if (is.null(rt)) {
        sc <- get_arg(c("scale"), 2L, NULL)
        rt <- if (!is.null(sc)) call("/", quote(1), sc) else quote(2)
      }
      list(sh, rt)
    },
    exponential = list(get_arg(c("rate", "lambda"), 1L, quote(1))),
    beta = list(get_arg(c("shape1", "alpha", "a"), 1L, quote(2)),
                get_arg(c("shape2", "beta", "b"), 2L, quote(2))),
    dirichlet = list(get_arg(c("alpha", "concentration"), 1L, quote(1))),
    student_t = list(get_arg(c("df", "nu"), 1L, quote(3)),
                     get_arg(c("mean", "mu", "loc"), 2L, quote(0)),
                     get_arg(c("sd", "sigma", "scale"), 3L, quote(1))),
    t = list(get_arg(c("df", "nu"), 1L, quote(3)),
             get_arg(c("mean", "mu", "loc"), 2L, quote(0)),
             get_arg(c("sd", "sigma", "scale"), 3L, quote(1))),
    unname(raw_args)
  )
  lapply(out_exprs, \(e) spec_ast_to_json(inline_fn(e)))
}

# Build symbolic Layer 2 Hessian sparsity pattern (likelihood cliques + Layer 2 prior coupling + simplex blocks)
spec_hessian_sparsity <- function(g, view, u_blocks, obs_names, unit_col, n_obs, inline_fn, target_index_map, clean_data) {
  u_meta <- list()
  off <- 0L
  for (blk in u_blocks) {
    ud <- as.integer(blk$unc_dim)
    u_meta[[blk$var]] <- list(offset = off, dim = ud, nat_dim = as.integer(blk$dim), bijector = blk$bijector)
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

  # 1. Simplex blocks couple all their own unconstrained coordinates
  for (blk in u_blocks) {
    m <- u_meta[[blk$var]]
    if (identical(blk$bijector, "simplex") && m$dim > 1L) {
      add_clique(seq.int(m$offset, m$offset + m$dim - 1L))
    }
  }

  # 2. Layer 2 prior-to-prior coupling edges (e.g. b ~ normal(mu_b, s_b))
  u_names <- names(u_meta)
  for (blk in u_blocks) {
    v <- blk$var
    prior_vars <- intersect(all.vars(inline_fn(g$nodes[[v]]$rhs)), setdiff(u_names, v))
    if (length(prior_vars) > 0L) {
      mv <- u_meta[[v]]
      v_idx <- seq.int(mv$offset, mv$offset + mv$dim - 1L)
      for (pv in prior_vars) {
        mp <- u_meta[[pv]]
        add_clique(c(v_idx, seq.int(mp$offset, mp$offset + mp$dim - 1L)))
      }
    }
  }

  # 3. Classify indexed vs global Layer 2 variables in likelihood & Layer 1 priors
  l1_vars <- c(view$slot3_latent$layer1_cont$vars, view$slot3_latent$layer1_disc$vars)
  lik_exprs <- c(
    lapply(obs_names, \(ov) inline_fn(g$nodes[[ov]]$rhs)),
    lapply(l1_vars, \(lv) inline_fn(g$nodes[[lv]]$rhs))
  )

  var_index_col <- list()
  global_u_vars <- character()
  for (blk in u_blocks) {
    v <- blk$var
    cols_v <- intersect(target_index_map[[v]] %||% character(), names(clean_data))
    # Only use single-column 1D observation index for non-simplex 1D blocks; simplex or 2D blocks are dense
    if (!identical(blk$bijector, "simplex") && length(blk$shape) == 1L &&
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
#' @param allow_3pl Logical; whether to certify 3PL guessing expressions.
#' @return A list with `spec`, `view`, and (when `out_dir` is provided) `spec_path` and `bin_path`.
#' @export
graph_gllvam_spec <- function(g, out_dir = NULL, allow_3pl = TRUE) {
  view <- graph_gllvam_view(g, allow_3pl = allow_3pl)
  graph_gllvam_validate(view)

  decl <- g$cache$decl_ir %||% ir_compile_decls(g)
  nodes <- g$nodes
  dims <- decl$dims
  inline_fn <- spec_make_inliner(g, dims)
  empty_map <- structure(list(), names = character(0))

  # 1. Outcomes
  obs_names <- names(view$slot1_outcomes)
  if (length(obs_names) == 0L) stop("graph_gllvam_spec: graph has no observed outcome nodes", call. = FALSE)
  outcomes_spec <- list()
  obs_lengths <- integer()
  for (ov in obs_names) {
    nd <- nodes[[ov]]
    ov_info <- view$slot1_outcomes[[ov]]
    lk <- gllvam_extract_outcome_link(nd, allow_3pl = allow_3pl,
                                      disc_lats = view$slot3_latent$layer1_disc$vars)
    eta_inlined <- inline_fn(lk$eta)
    extra_inlined <- lapply(lk$extra, inline_fn)
    y_val <- g$data[[ov]]
    obs_lengths[[ov]] <- length(y_val)
    extra_json <- if (length(extra_inlined) > 0L) lapply(extra_inlined, spec_ast_to_json) else empty_map
    outcomes_spec[[ov]] <- list(
      name = ov,
      dist = ov_info$dist,
      link = ov_info$link,
      n_obs = as.integer(length(y_val)),
      eta_ast = spec_ast_to_json(eta_inlined),
      extra_asts = extra_json
    )
  }
  if (length(unique(obs_lengths)) > 1L) {
    stop("graph_gllvam_spec: multi-outcome models with differing observation lengths are not yet supported (",
         paste(names(obs_lengths), obs_lengths, sep = "=", collapse = ", "), ")", call. = FALSE)
  }
  n_obs <- as.integer(obs_lengths[[1L]])

  # 2. Structural scan of all ASTs for index columns & indexed targets
  all_inlined <- lapply(nodes, \(x) inline_fn(x$rhs))
  idx_scan <- spec_scan_indexing(all_inlined, names(g$data))

  # 3. Primary Layer 1 plate & unit count
  l1_c_vars <- view$slot3_latent$layer1_cont$vars
  l1_d_vars <- view$slot3_latent$layer1_disc$vars
  primary_plate <- view$slot3_latent$layer1_cont$plate
  if ((is.null(primary_plate) || is.na(primary_plate)) && length(l1_d_vars) > 0L) {
    cand <- idx_scan$target_index_map[[l1_d_vars[1L]]]
    if (length(cand) > 0L && cand[1L] %in% names(g$data)) primary_plate <- cand[1L]
  }
  if (is.na(primary_plate %||% NA_character_)) primary_plate <- NULL

  index_cols <- unique(c(primary_plate, idx_scan$index_cols))
  index_cols <- intersect(index_cols, names(g$data))

  # 4. Sanitize & validate data columns (encode factor/character indices; validate 1-based integers; check Inf)
  clean_data <- list()
  obs_cols <- character()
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
      if (is.null(dim(val)) && length(dv) == n_obs) obs_cols <- c(obs_cols, nm)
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
      if (is.null(dim(val)) && length(iv) == n_obs) obs_cols <- c(obs_cols, nm)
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
    if (is.null(dim(val)) && length(clean_data[[nm]]) == n_obs && !(nm %in% idx_scan$indexed_targets)) {
      obs_cols <- c(obs_cols, nm)
    }
  }
  obs_cols <- unique(obs_cols)

  # Derive n_units from L1 declaration dim (falling back to max(primary_plate) or n_obs)
  l1_first <- c(l1_c_vars, l1_d_vars)[1L]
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

  # 5. Layer 1 Continuous & Discrete
  l1_cont_specs <- lapply(l1_c_vars, function(lv) {
    nd <- nodes[[lv]]
    dm <- as.integer(dims[[lv]] %||% 1L)
    ncol_k <- if (length(dm) >= 2L) dm[2L] else 1L
    mu_raw <- nd$args$mean %||% nd$args$mu %||% nd$args[[1L]] %||% quote(0)
    sd_raw <- nd$args$sd %||% nd$args$sigma %||% nd$args[[2L]] %||% quote(1)
    list(
      var = lv,
      dim = as.integer(prod(dm)),
      shape = I(dm),
      n_cols = as.integer(ncol_k),
      plate = primary_plate,
      mean_ast = spec_ast_to_json(inline_fn(mu_raw)),
      sd_ast = spec_ast_to_json(inline_fn(sd_raw))
    )
  })

  l1_disc_specs <- lapply(l1_d_vars, function(dv) {
    nd <- nodes[[dv]]
    prob_raw <- nd$args$prob %||% nd$args$p %||% nd$args[[1L]]
    list(
      var = dv,
      dist = nd$dist,
      dim = as.integer(prod(dims[[dv]] %||% 1L)),
      plate = primary_plate,
      n_classes = as.integer(view$counts$C_classes),
      prob_ast = spec_ast_to_json(inline_fn(prob_raw))
    )
  })

  # 6. Layer 2 u & Layer 3 h parameter blocks with canonicalized prior args and full shapes
  prior_block_spec <- function(v, layer_tag) {
    nd <- nodes[[v]]
    dist <- nd$dist %||% "normal"
    bij <- gllvam_bijector_of(dist)
    dm <- as.integer(dims[[v]] %||% 1L)
    nat_dim <- as.integer(prod(dm))
    unc_dim <- if (identical(bij, "simplex")) as.integer(nat_dim - 1L) else nat_dim
    list(
      var = v,
      layer = layer_tag,
      dist = dist,
      bijector = bij,
      dim = nat_dim,
      shape = I(dm),
      unc_dim = unc_dim,
      arg_asts = spec_canonical_prior_args(dist, nd$args, inline_fn)
    )
  }

  u_vars <- intersect(names(nodes), c(names(view$slot3_latent$layer2_u$gmrf_blocks),
                                      names(view$slot3_latent$layer2_u$smooth_blocks)))
  l2_blocks <- lapply(u_vars, prior_block_spec, layer_tag = "layer2_u")
  h_vars <- intersect(names(nodes), view$slot4_priors_hyper$names)
  l3_blocks <- lapply(h_vars, prior_block_spec, layer_tag = "layer3_h")

  # 7. Symbolic Layer 2 Hessian sparsity pattern
  hess_pattern <- spec_hessian_sparsity(
    g, view, l2_blocks, obs_names,
    unit_col = primary_plate, n_obs = n_obs,
    inline_fn = inline_fn, target_index_map = idx_scan$target_index_map,
    clean_data = clean_data
  )

  # 8. Pack data.bin in raw Fortran column-major order (works identically for 1D, 2D, 3D, 4D+ arrays)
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
        flat <- as.vector(val) # Raw R column-major (order = "F")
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
          is_scalar = is.null(dim(val)) && length(flat) == 1L && !(nm %in% idx_scan$indexed_targets) && !(nm %in% obs_cols),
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
    obs_cols = I(obs_cols),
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
    jsonlite::write_json(spec, spec_path, auto_unbox = TRUE, null = "null", digits = NA, pretty = FALSE)
  }
  list(spec = spec, view = view, spec_path = spec_path, bin_path = bin_path)
}
