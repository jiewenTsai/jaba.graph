# 上收自 jaba.torch 0.8.0/R/ir_plan.R 的純 IR 規劃與初始化工具（零 RTMB / torch / C++ 相依）

ir_discrete_dists <- c("dcat", "dcatlogit", "dbern")
ir_positive_dists <- c("dgamma", "dexp", "dlnorm", "dinvgamma", "dweib", "dchisq", "dpar", "dhalfflat", "dpc_sd", "dpc_prec")

# 呼叫的非空引數（例如 T(dnorm(0, 1), 0, ) 留空的上界）
ir_call_args <- function(e) {
  args <- as.list(e)[-1L]
  if (length(args) == 0L) return(args)
  args[as.character(args) != ""]
}

# 有先驗、影響資料、但不是（全部）觀測到的未知變數（照宣告出現順序）
ir_unknown_vars <- function(ir, data_names = names(ir$inputs)) {
  rows <- which(ir$row_stoch & !ir$row_obs)
  rows <- rows[order(ir$row_decl[rows], rows)]
  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  vars <- unique(target_of[ir$row_decl[rows]])
  # 從資料列往上走一次，就知道哪些變數影響資料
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

# 單位標記：潛在節點經由決定性節點與資料連起來的連通分量（union-find）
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

ir_prior_roles <- function(ir, vars) {
  roles <- stats::setNames(rep("coef", length(vars)), vars)
  bare <- function(a) {
    if (is.name(a)) return(as.character(a))
    if (is.call(a) && identical(a[[1L]], as.name("[")) && is.name(a[[2L]])) return(as.character(a[[2L]]))
    if (is.call(a) && identical(a[[1L]], as.name("/"))) return(bare(a[[2L]]))
    NA_character_
  }
  rank <- c(coef = 0, prob = 1, simplex = 1, cut = 1, var = 2, prec = 2, sd = 3)
  set_role <- function(v, r) if (rank[[r]] > rank[[roles[[v]]]]) roles[[v]] <<- r
  arg_role <- function(dist, nm) {
    if (nm %in% c("sd", "sdlog", "sigma", "scale")) return("sd")
    if (dist %in% c("dshash", "dald") && nm == "tau") return("coef")
    if (nm %in% c("tau", "taulog")) return("prec")
    if (nm == "var") return("var")
    if (dist == "dcat" && nm == "prob") return("simplex")
    if (dist %in% c("dordlogit", "dordprobit", "dpcm", "dtppcm") && nm == "cut") return("cut")
    if (nm == "prob") return("prob")
    "coef"
  }
  for (d in ir$decls) {
    if (!identical(d$type, "stoch")) next
    da <- ir_dist_args(d)
    for (nm in names(da)) {
      v <- bare(da[[nm]])
      if (!is.na(v) && v %in% vars) set_role(v, arg_role(d$dist, nm))
    }
  }
  roles
}

# 列 g 可能的值的範圍：support 和這一列自己的 lower、upper 的交集。算不出來或範圍是空的就用 support
ir_row_range <- function(ir, g, support) {
  d <- ir$decls[[ir$row_decl[g]]]
  if (!isTRUE(d$truncated)) return(support)
  rhs <- as.list(d$rhs)
  index <- as.list(as.data.frame(d$grid[g - ir$gid0[ir$row_decl[g]], , drop = FALSE]))
  env <- list2env(c(ir$inputs, ir$values), parent = ir_fun_env())
  bound <- function(e, default) {
    if (is.null(e)) return(default)
    out <- suppressWarnings(tryCatch(as.numeric(eval(e, index, env)), error = function(err) NA_real_))
    if (length(out) == 1L && !is.na(out)) out else default
  }
  out <- c(max(support[1L], bound(rhs$lower_, -Inf)), min(support[2L], bound(rhs$upper_, Inf)))
  if (out[1L] < out[2L]) out else support
}

# 補齊未知變數的預設起始值（支援常數／呼叫式截斷界、1D 與正支撐 ordered_blocks、以及 fix() 錨點）
ir_fill_inits <- function(ir, vars = NULL, mult = character(), roles = NULL, scale = list(),
                          fix = list(), ordered = list(), user_init_vars = character()) {
  est_all <- ir_unknown_vars(ir)
  if (is.null(vars)) vars <- est_all
  if (is.null(roles)) roles <- ir_prior_roles(ir, vars)
  ord_names <- if (is.character(ordered)) ordered else (names(ordered) %||% character())
  for (v in vars) {
    role <- if (v %in% names(roles)) roles[[v]] else "coef"
    u <- if (is.null(scale[[v]])) 1 else scale[[v]]
    was_na <- is.na(ir$values[[v]])
    sup_all <- sup_v <- ir_var_support(ir, v, est_vars = est_all)$support
    for (g in ir_latent_rows(ir, v)) {
      el <- ir_row_elems(ir, g)
      cur <- ir$values[[v]][el]
      if (!anyNA(cur)) next
      dist <- ir_row_dist(ir, g)
      n <- length(cur)
      if (dist %in% c("dwish", "dinvwish")) cur <- matrix(cur, round(sqrt(n)))
      param <- \(name) ir_row_param(ir, g, name)
      lo <- param("min")
      hi <- param("max")
      val <- switch(dist,
        dunif = {
          if (!is.finite(lo) || !is.finite(hi)) 0.5
          else if (lo >= 0 && hi > 10 * u) min(max(u, lo + 0.01 * (hi - lo)), hi)
          else (lo + hi) / 2
        },
        dbeta = 0.5,
        ddirch = rep(1 / n, n),
        dwish = ,
        dinvwish = diag(nrow(as.matrix(cur))),
        dnorm = ,
        dt = ,
        dlogis = {
          mu <- param(if (dist == "dnorm") "mean" else if (dist == "dt") "mu" else "location")
          if (!is.finite(mu)) mu <- 0
          if (mu == 0 && v %in% mult) 1 else mu
        },
        if (dist %in% ir_positive_dists) 1 else 0)
      start_scale <- switch(role, sd = u, prec = 1 / u^2, var = u^2, NA_real_)
      in_support <- is.finite(start_scale) && start_scale > 0 &&
        (dist != "dunif" || (is.finite(lo) && is.finite(hi) && start_scale > lo && start_scale < hi))
      if (in_support && length(val) == 1L && dist %in% c(ir_positive_dists, "dunif", "dt", "dnorm", "dlogis")) {
        val <- start_scale
      }
      # 這一列自己的界（lower、upper 是資料向量時各列不同），和整個變數的範圍取交集
      sup_v <- ir_row_range(ir, g, sup_all)
      if (length(val) == 1L && (val <= sup_v[1L] || val >= sup_v[2L])) {
        step_u <- if (is.finite(u) && u > 0) u else 1
        val <- if (is.finite(sup_v[1L]) && is.finite(sup_v[2L])) {
          0.5 * (sup_v[1L] + sup_v[2L])
        } else if (is.finite(sup_v[1L])) {
          sup_v[1L] + step_u
        } else if (is.finite(sup_v[2L])) {
          sup_v[2L] - step_u
        } else {
          val
        }
      }
      if (is.matrix(cur) && !is.matrix(val)) val <- matrix(val, nrow(cur), ncol(cur))
      if (length(val) == 1L && n > 1L && !is.matrix(cur)) val <- rep(val, n)
      cur[is.na(cur)] <- if (is.matrix(val)) val[is.na(cur)] else rep_len(val, n)[is.na(cur)]
      ir$values[[v]][el] <- as.vector(cur)
    }
    sup_v <- sup_all
    # 切點或 ordered() 變數：按 ordered_blocks 與支撐域（含正支撐、雙側有界與 fix() 錨點）嚴格遞增排開
    is_ord <- v %in% ord_names
    if ((is_ord || role == "cut") && !(v %in% user_init_vars && !any(was_na))) {
      dims_v <- ir$vars[[v]]$dims
      entry <- if (is.list(ordered) && v %in% names(ordered)) ordered[[v]] else NULL
      ax <- if (is.list(entry)) entry$axis else if (is.numeric(entry)) as.integer(entry) else NULL
      can_block <- dims_v[ax %||% if (length(dims_v) == 1L) 1L else 2L] >= 2L
      blks <- if (is.list(entry) && !is.null(entry$blocks)) {
        entry$blocks
      } else if (can_block) {
        ordered_blocks(dims_v, axis = ax)
      } else {
        list()
      }
      x_v <- as.numeric(ir$values[[v]])
      fx_v <- if (!is.null(fix[[v]])) as.numeric(fix[[v]]) else rep(NA_real_, length(x_v))
      changed <- FALSE
      for (blk in blks) {
        sv <- x_v[blk]
        in_sup <- !anyNA(sv) && all(sv > sup_v[1L] & sv < sup_v[2L])
        if (in_sup && (length(sv) <= 1L || all(diff(sv) > 0)) && (!role == "cut" || !any(was_na[blk]) || is_ord)) {
          if (is_ord || all(diff(sv) > 0)) next
        }
        L <- length(blk)
        fslice <- fx_v[blk]
        grid_b <- if (is.finite(sup_v[1L]) && is.finite(sup_v[2L])) {
          sup_v[1L] + (sup_v[2L] - sup_v[1L]) * seq_len(L) / (L + 1L)
        } else if (is.finite(sup_v[1L])) {
          sup_v[1L] + seq(0.5, by = 0.5, length.out = L)
        } else if (is.finite(sup_v[2L])) {
          sup_v[2L] - rev(seq(0.5, by = 0.5, length.out = L))
        } else {
          seq(-1, 1, length.out = L)
        }
        anch <- which(!is.na(fslice))
        if (length(anch) == 1L) {
          cand <- fslice[anch] + (seq_len(L) - anch) * 0.5
          if (all(cand > sup_v[1L] & cand < sup_v[2L])) grid_b <- cand
        } else if (length(anch) > 1L) {
          grid_b[anch] <- fslice[anch]
          if (anch[1L] > 1L) grid_b[seq_len(anch[1L] - 1L)] <- fslice[anch[1L]] - rev(seq_len(anch[1L] - 1L)) * 0.5
          if (anch[length(anch)] < L) {
            tn <- L - anch[length(anch)]
            grid_b[(anch[length(anch)] + 1L):L] <- fslice[anch[length(anch)]] + seq_len(tn) * 0.5
          }
          for (m in seq_len(length(anch) - 1L)) {
            i1 <- anch[m]; i2 <- anch[m + 1L]
            if (i2 > i1 + 1L) grid_b[(i1 + 1L):(i2 - 1L)] <- seq(fslice[i1], fslice[i2], length.out = i2 - i1 + 1L)[-c(1L, i2 - i1 + 1L)]
          }
        }
        x_v[blk] <- grid_b
        changed <- TRUE
      }
      if (changed) ir$values[[v]] <- if (length(dims_v) > 1L) array(x_v, dim = dims_v) else x_v
    }
    if (!is.null(fix[[v]])) {
      fx <- fix[[v]]
      hit <- !is.na(fx)
      ir$values[[v]][hit] <- fx[hit]
    }
  }
  ir
}

# 常數範圍的 sum / prod / inprod / .lse 展開成逐項運算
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

# 1:n 用邊連起來的群組：每個點所在群組裡最小的編號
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
