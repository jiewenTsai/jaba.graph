# 看式子本身的性質：化簡、展開決定性節點、線性、尺度、類別。只看文字，不代值，也不看每一列

# ---- 1. 符號 AST 化簡與決定性節點展開（不改寫原始 ir$decls） ----

ir_ast_simplify <- function(e) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_ast_simplify(e[[i]])
  }
  fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  is_num <- \(x, val) is.numeric(x) && length(x) == 1L && isTRUE(x == val)
  if (fn == "(" && (!is.call(e[[2L]]) || is.numeric(e[[2L]]) || is.name(e[[2L]]))) return(e[[2L]])
  if (length(e) == 2L && fn == "+") return(e[[2L]])
  if (length(e) == 2L && fn == "-" && is.numeric(e[[2L]])) return(-e[[2L]])
  if (length(e) == 3L) {
    a <- e[[2L]]
    b <- e[[3L]]
    if (fn == "+") {
      if (is_num(a, 0)) return(b)
      if (is_num(b, 0)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a + b)
    } else if (fn == "-") {
      if (is_num(b, 0)) return(a)
      if (is_num(a, 0)) return(ir_ast_simplify(call("-", b)))
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a - b)
    } else if (fn == "*") {
      if (is_num(a, 0) || is_num(b, 0)) return(0)
      if (is_num(a, 1)) return(b)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a * b)
    } else if (fn == "/") {
      if (is_num(a, 0)) return(0)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L && b != 0) return(a / b)
    } else if (fn %in% c("^", "pow")) {
      if (is_num(b, 0)) return(1)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a^b)
    }
  }
  e
}

# 跳過呼叫開頭 e[[1]] 的安全符號代換（避免名為 c / exp 的變數把函數名稱換壞）
ir_subst_symbols <- function(e, map) {
  if (is.name(e)) {
    nm <- as.character(e)
    if (nm %in% names(map)) return(map[[nm]])
    return(e)
  }
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_subst_symbols(e[[i]], map)
  }
  e
}

# 建立單一模板決定性宣告的展開表（分段遞迴定義如 mu[1] <- 0; mu[t] <- rho * mu[t-1] 自動標記為不可單一代入）
ir_determ_templates <- function(ir) {
  det_ks <- which(vapply(ir$decls, \(d) identical(d$type, "determ"), logical(1)))
  if (length(det_ks) == 0L) return(list(templates = list(), piecewise = character()))
  tgs <- vapply(ir$decls[det_ks], `[[`, character(1), "target")
  counts <- table(tgs)
  templates <- list()
  piecewise <- character()
  # 按 ir$order 的拓撲順序建立，讓下游決定性節點自動展開上游決定性節點
  ord_det <- intersect(ir$order, det_ks)
  for (k in ord_det) {
    d <- ir$decls[[k]]
    v <- d$target
    if (counts[[v]] > 1L || v %in% all.vars(d$rhs)) {
      piecewise <- union(piecewise, v)
      next
    }
    lhs <- d$lhs
    rhs_exp <- ir_expand_determ_ast(d$rhs, templates)
    if (is.name(lhs)) {
      templates[[v]] <- list(arity = 0L, params = character(), body = rhs_exp, decl = k)
    } else if (is.call(lhs) && identical(lhs[[1L]], as.name("["))) {
      idx_args <- as.list(lhs)[-(1:2)]
      ok_params <- all(vapply(idx_args, is.name, logical(1)))
      pnames <- if (ok_params) vapply(idx_args, as.character, character(1)) else character()
      if (!ok_params || anyDuplicated(pnames)) {
        piecewise <- union(piecewise, v)
        next
      }
      templates[[v]] <- list(arity = length(pnames), params = pnames, body = rhs_exp, decl = k)
    } else {
      piecewise <- union(piecewise, v)
    }
  }
  list(templates = templates, piecewise = piecewise)
}

ir_expand_determ_ast <- function(e, templates) {
  if (length(templates) == 0L) return(e)
  if (is.name(e)) {
    nm <- as.character(e)
    tp <- templates[[nm]]
    if (!is.null(tp) && tp$arity == 0L) return(call("(", tp$body))
    return(e)
  }
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_expand_determ_ast(e[[i]], templates)
  }
  if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
    nm <- as.character(e[[2L]])
    tp <- templates[[nm]]
    idx_args <- as.list(e)[-(1:2)]
    if (!is.null(tp) && tp$arity == length(idx_args) && !any(vapply(idx_args, \(a) identical(a, quote(expr = )), logical(1)))) {
      sub_map <- stats::setNames(idx_args, tp$params)
      return(call("(", ir_subst_symbols(tp$body, sub_map)))
    }
  }
  e
}

# 將式子中的決定性節點與常數範圍展開為純隨機變數／資料 AST
ir_inline_expr <- function(ir, expr, templates = ir_determ_templates(ir)$templates, expand_ranges = TRUE) {
  out <- ir_expand_determ_ast(expr, templates)
  if (expand_ranges) {
    env <- list2env(ir$inputs %||% list(), parent = baseenv())
    out <- ir_expand_ranges(out, env)
  }
  ir_ast_simplify(out)
}

# ---- 2. 式子的性質：線性、精確度或變異數、類別的依賴、Rasch ----

# expr 對 var（一個或好幾個變數，一起看）是不是線性：expr = c0 + Σ_m coef_m * ref_m。整個家族只有這一份判斷。
# 只讀式子，不代值。乘積的兩邊都讀到 var、var 在索引裡、不認得的函數裡有 var，都不是線性
# - linear：是不是線性。why：不是的話，哪一段不是
# - ok：線性，而且每一項都是「係數 × 一個元素」，c0 與 terms 可以直接用
# - terms：每一項的元素 ref 與係數 coef。sum()、c() 這類把元素混在一起的式子是線性，但列不出來，terms 是 NULL
ir_linear_form <- function(expr, var, env = NULL) {
  if (!is.null(env)) expr <- ir_expand_ranges(expr, env)
  reads <- \(e) any(all.vars(e) %in% var)
  no <- \(why, e) list(linear = FALSE, ok = FALSE, why = sprintf("%s in `%s`", why, paste(deparse(e, width.cutoff = 500L), collapse = "")))
  yes <- \(c0, terms, ok = TRUE) list(linear = TRUE, ok = ok, c0 = c0, terms = terms)
  mixed <- list(linear = TRUE, ok = FALSE, c0 = NULL, terms = NULL)
  is_zero <- \(x) is.numeric(x) && length(x) == 1L && x == 0
  some <- \(terms) Filter(\(x) !is_zero(x$coef), terms)
  # 係數和常數項同時換成 f(它)
  each <- function(r, f, ok = r$ok) {
    if (!r$linear || is.null(r$terms)) return(r)
    yes(ir_ast_simplify(f(r$c0)), some(lapply(r$terms, \(x) list(ref = x$ref, coef = ir_ast_simplify(f(x$coef))))), ok)
  }
  # 兩段相加、相減，或 ifelse() 的兩邊
  join <- function(a, b, f) {
    if (!a$linear) return(a)
    if (!b$linear) return(b)
    if (is.null(a$terms) || is.null(b$terms)) return(mixed)
    keys <- union(names(a$terms), names(b$terms))
    terms <- lapply(stats::setNames(nm = keys), \(k) list(ref = (a$terms[[k]] %||% b$terms[[k]])$ref,
      coef = ir_ast_simplify(f(a$terms[[k]]$coef %||% 0, b$terms[[k]]$coef %||% 0))))
    yes(ir_ast_simplify(f(a$c0, b$c0)), some(terms), a$ok && b$ok)
  }
  rec <- function(e) {
    if (!reads(e)) return(yes(e, list()))
    key <- \() paste(deparse(e, width.cutoff = 500L), collapse = "")
    if (is.name(e)) return(yes(0, stats::setNames(list(list(ref = e, coef = 1)), key())))
    if (!is.call(e) || !is.name(e[[1L]])) return(no("unknown form", e))
    fn <- as.character(e[[1L]])
    a <- Filter(\(x) !identical(x, quote(expr = )), as.list(e)[-1L])
    hit <- vapply(a, reads, NA)
    n <- length(a)
    if (fn == "(" || (fn == "+" && n == 1L)) return(rec(a[[1L]]))
    if (fn == "-" && n == 1L) return(each(rec(a[[1L]]), \(x) call("-", x)))
    if (fn %in% c("+", "-") && n == 2L) return(join(rec(a[[1L]]), rec(a[[2L]]), \(x, y) call(fn, x, y)))
    if (fn %in% c("*", "%*%", "inprod") && n == 2L) {
      if (all(hit)) return(no("a product of two latent terms", e))
      # 矩陣乘法和內積的係數不是逐列的
      return(each(rec(a[[which(hit)]]), \(x) if (hit[1L]) call(fn, x, a[[2L]]) else call(fn, a[[1L]], x), ok = fn == "*"))
    }
    if (fn == "/" && n == 2L) return(if (hit[2L]) no("a latent denominator", e) else each(rec(a[[1L]]), \(x) call("/", x, a[[2L]])))
    if (fn %in% c("[", ".jc_slice")) {
      if (any(hit[-1L])) return(no("a latent index", e))
      # 切片如 v[i, 1:K]、v[i, ] 一次讀好幾個元素
      if (is.name(e[[2L]])) {
        slice <- n < length(e) - 1L || any(vapply(a[-1L], \(x) is.call(x) && identical(x[[1L]], as.name(":")), NA))
        return(yes(0, stats::setNames(list(list(ref = e, coef = 1)), key()), ok = !slice && fn == "["))
      }
      return(each(rec(e[[2L]]), \(x) if (is_zero(x)) 0 else as.call(c(e[[1L]], x, as.list(e)[-(1:2)])), ok = FALSE))
    }
    if (fn == "ifelse" && n == 3L && !hit[1L]) return(join(rec(a[[2L]]), rec(a[[3L]]), \(x, y) call("ifelse", a[[1L]], x, y)))
    if (fn %in% c("^", "pow") && n == 2L && is.numeric(a[[2L]]) && length(a[[2L]]) == 1L && a[[2L]] %in% 0:1) {
      return(if (a[[2L]] == 1) rec(a[[1L]]) else yes(1, list()))
    }
    # 把元素混在一起的線性函數。.jc_*() 是 jaba.rcpp 逐列求值的寫法
    if (fn == ".jc_rowreduce" && as.character(a[[1L]]) %in% c("sum", "mean")) a <- a[2L]
    else if (!fn %in% c("sum", "mean", "c", ".jc_cbind", ".jc_rows")) return(no("a nonlinear function of a latent term", e))
    for (x in a) if (!(r <- rec(x))$linear) return(r)
    mixed
  }
  r <- rec(expr)
  if (!r$linear) return(c(r, list(degree = NA_integer_, single_elem = FALSE)))
  one <- if (length(r$terms) == 1L) r$terms[[1L]]
  c(r, list(degree = as.integer(!is.null(one) || is.null(r$terms) || length(r$terms) > 0L), single_elem = r$ok && length(r$terms) <= 1L,
    c1 = if (!is.null(one)) one$coef else if (r$ok && length(r$terms) == 0L) 0, ref = one$ref))
}

# 分析常態標準差式子 scale_expr 對變數 var 的冪次關係：
# - kind = "precision"（sd = c / sqrt(var[idx])，即 sd^-2 = c^-2 * var[idx]，Gamma 共軛）
# - kind = "variance" （sd = c * sqrt(var[idx])，即 sd^2  = c^2  * var[idx]，Inv-Gamma 共軛）
ir_scale_trait <- function(scale_expr, var) {
  fail <- list(ok = FALSE, kind = "nonlinear", sd_power = NA_real_, ref = NULL, coef = NULL)
  rec <- function(e) {
    if (!var %in% all.vars(e)) return(list(ok = TRUE, power = 0, ref = NULL, ref_key = NULL, coef = e))
    if (is.name(e)) {
      return(list(ok = TRUE, power = 1, ref = e, ref_key = as.character(e), coef = 1))
    }
    if (!is.call(e)) return(NULL)
    if (identical(e[[1L]], as.name("["))) {
      base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
      idx_args <- as.list(e)[-(1:2)]
      has_var_in_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (var %in% all.vars(a)), logical(1)))
      has_slice <- any(vapply(idx_args, \(a) identical(a, quote(expr = )) || (is.call(a) && identical(a[[1L]], as.name(":"))), logical(1)))
      if (base_v != var || has_var_in_idx || has_slice) return(NULL)
      return(list(ok = TRUE, power = 1, ref = e, ref_key = paste(deparse(e, width.cutoff = 500L), collapse = ""), coef = 1))
    }
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn == "(" || (fn == "+" && length(e) == 2L)) return(rec(e[[2L]]))
    if (fn == "sqrt" && length(e) == 2L) {
      r <- rec(e[[2L]])
      if (is.null(r)) return(NULL)
      return(list(ok = TRUE, power = r$power / 2, ref = r$ref, ref_key = r$ref_key,
        coef = ir_ast_simplify(if (identical(r$coef, 1)) 1 else call("sqrt", r$coef))))
    }
    if (fn %in% c("*", "/") && length(e) == 3L) {
      ra <- rec(e[[2L]])
      rb <- rec(e[[3L]])
      if (is.null(ra) || is.null(rb)) return(NULL)
      if (!is.null(ra$ref_key) && !is.null(rb$ref_key) && ra$ref_key != rb$ref_key) return(NULL)
      sgn <- if (fn == "*") 1 else -1
      return(list(
        ok = TRUE,
        power = ra$power + sgn * rb$power,
        ref = ra$ref %||% rb$ref,
        ref_key = ra$ref_key %||% rb$ref_key,
        coef = ir_ast_simplify(call(fn, ra$coef, rb$coef))
      ))
    }
    if (fn %in% c("^", "pow") && length(e) == 3L && is.numeric(e[[3L]]) && length(e[[3L]]) == 1L) {
      ra <- rec(e[[2L]])
      if (is.null(ra)) return(NULL)
      p <- as.numeric(e[[3L]])
      return(list(ok = TRUE, power = ra$power * p, ref = if (p == 0) NULL else ra$ref,
        ref_key = if (p == 0) NULL else ra$ref_key, coef = ir_ast_simplify(call("^", ra$coef, p))))
    }
    NULL
  }
  r <- rec(scale_expr)
  if (is.null(r)) return(fail)
  if (abs(r$power - (-0.5)) < 1e-12) {
    return(list(ok = TRUE, kind = "precision", sd_power = -2, ref = r$ref, coef = r$coef))
  }
  if (abs(r$power - 0.5) < 1e-12) {
    return(list(ok = TRUE, kind = "variance", sd_power = 2, ref = r$ref, coef = r$coef))
  }
  if (abs(r$power) < 1e-12) {
    return(list(ok = TRUE, kind = "constant", sd_power = 0, ref = NULL, coef = r$coef))
  }
  list(ok = FALSE, kind = if (abs(r$power - 1) < 1e-12) "sd" else "nonlinear", sd_power = r$power, ref = r$ref, coef = r$coef)
}

# NRM dcatlogit(z = Z0 + Z1 * theta) 的靜態參數依賴拆解（即使斜率初值為 0 也能 100% 認出斜率變數）
ir_cat_deps <- function(ir, k, latent_var, est_vars = ir_unknown_vars(ir), templates = ir_determ_templates(ir)$templates) {
  d <- ir$decls[[k]]
  if (!identical(d$dist, "dcatlogit") || isTRUE(d$truncated)) return(NULL)
  z_raw <- ir_dist_args(d)$z
  z <- ir_inline_expr(ir, z_raw, templates = templates, expand_ranges = FALSE)
  # 把向量式 z = sl[item, 1:K] * theta[person] + ic[item, 1:K] 或 c(...) 對 latent_var 拆成 Z0 與 Z1
  split_vec <- function(e) {
    if (!latent_var %in% all.vars(e)) return(list(ok = TRUE, z0 = list(e), z1 = list(), refs = character()))
    if (is.name(e) && as.character(e) == latent_var) {
      return(list(ok = TRUE, z0 = list(), z1 = list(1), refs = latent_var))
    }
    if (!is.call(e)) return(list(ok = FALSE))
    if (identical(e[[1L]], as.name("["))) {
      base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
      idx_args <- as.list(e)[-(1:2)]
      has_lat_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (latent_var %in% all.vars(a)), logical(1)))
      has_slice <- any(vapply(idx_args, \(a) identical(a, quote(expr = )) || (is.call(a) && identical(a[[1L]], as.name(":"))), logical(1)))
      if (base_v == latent_var && !has_lat_idx && !has_slice) {
        return(list(ok = TRUE, z0 = list(), z1 = list(1), refs = paste(deparse(e, width.cutoff = 500L), collapse = "")))
      }
      return(list(ok = FALSE))
    }
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn == "(" || (fn == "+" && length(e) == 2L)) return(split_vec(e[[2L]]))
    if (fn == "-" && length(e) == 2L) {
      r <- split_vec(e[[2L]])
      if (!r$ok) return(r)
      return(list(ok = TRUE, z0 = lapply(r$z0, \(x) call("-", x)), z1 = lapply(r$z1, \(x) call("-", x)), refs = r$refs))
    }
    if (fn %in% c("+", "-", "c") && (fn == "c" || length(e) == 3L)) {
      parts <- lapply(as.list(e)[-1L], split_vec)
      if (!all(vapply(parts, `[[`, logical(1), "ok"))) return(list(ok = FALSE))
      refs <- unique(unlist(lapply(parts, `[[`, "refs")))
      if (length(refs) > 1L) return(list(ok = FALSE))
      return(list(
        ok = TRUE,
        z0 = unlist(lapply(parts, `[[`, "z0"), recursive = FALSE),
        z1 = unlist(lapply(parts, `[[`, "z1"), recursive = FALSE),
        refs = refs
      ))
    }
    if (fn == "*" && length(e) == 3L) {
      a_free <- !(latent_var %in% all.vars(e[[2L]]))
      b_free <- !(latent_var %in% all.vars(e[[3L]]))
      if (a_free) {
        rb <- split_vec(e[[3L]])
        if (!rb$ok) return(rb)
        return(list(ok = TRUE, z0 = lapply(rb$z0, \(x) call("*", e[[2L]], x)),
          z1 = lapply(rb$z1, \(x) call("*", e[[2L]], x)), refs = rb$refs))
      }
      if (b_free) {
        ra <- split_vec(e[[2L]])
        if (!ra$ok) return(ra)
        return(list(ok = TRUE, z0 = lapply(ra$z0, \(x) call("*", x, e[[3L]])),
          z1 = lapply(ra$z1, \(x) call("*", x, e[[3L]])), refs = ra$refs))
      }
      return(list(ok = FALSE))
    }
    if (fn == "/" && length(e) == 3L && !(latent_var %in% all.vars(e[[3L]]))) {
      ra <- split_vec(e[[2L]])
      if (!ra$ok) return(ra)
      return(list(ok = TRUE, z0 = lapply(ra$z0, \(x) call("/", x, e[[3L]])),
        z1 = lapply(ra$z1, \(x) call("/", x, e[[3L]])), refs = ra$refs))
    }
    list(ok = FALSE)
  }
  sp <- split_vec(z)
  if (!sp$ok) return(NULL)
  vars_z0 <- setdiff(unique(unlist(lapply(sp$z0, all.vars))), c(d$index_names, latent_var))
  vars_z1 <- setdiff(unique(unlist(lapply(sp$z1, all.vars))), c(d$index_names, latent_var))
  all_used <- setdiff(all.vars(z), c(d$index_names, latent_var))
  non_est <- setdiff(all_used, est_vars)
  list(
    affine = TRUE,
    z0 = union(non_est, intersect(vars_z0, est_vars)),
    z1 = union(non_est, intersect(vars_z1, est_vars)),
    est_z0 = intersect(vars_z0, est_vars),
    est_z1 = intersect(vars_z1, est_vars)
  )
}

# Rasch / CML 靜態判定：宣告 k 是否為斜率恆等於 1 的 Rasch 家族（初值 a = 1 的 2PL 在符號層即被擋下）
ir_rasch_trait <- function(ir, k, latent_var, any_slope = FALSE, est_vars = ir_unknown_vars(ir),
                           templates = ir_determ_templates(ir)$templates) {
  d <- ir$decls[[k]]
  if (!identical(d$type, "stoch") || isTRUE(d$truncated)) return(list(ok = FALSE, reason = "not untruncated stochastic"))
  a <- lapply(ir_dist_args(d), \(e) ir_inline_expr(ir, e, templates = templates))
  if (identical(d$dist, "dpcm")) {
    pred <- a$eta
    cut <- a$cut
    if (!any_slope && !is.null(a$disc) && !(is.numeric(a$disc) && all(a$disc == 1))) {
      return(list(ok = FALSE, reason = "non-unit disc"))
    }
    if (!is.null(cut) && (latent_var %in% all.vars(cut))) return(list(ok = FALSE, reason = "cut reads latent"))
    if (!is.null(a$disc) && (latent_var %in% all.vars(a$disc))) return(list(ok = FALSE, reason = "disc reads latent"))
  } else if (identical(d$dist, "dbern") && is.call(a$prob) &&
             is.name(a$prob[[1L]]) && as.character(a$prob[[1L]]) %in% c("ilogit", "inv_logit", "plogis", "expit")) {
    pred <- a$prob[[2L]]
    cut <- NULL
  } else {
    return(list(ok = FALSE, reason = "unsupported distribution"))
  }
  lf <- ir_linear_form(pred, latent_var)
  if (!lf$ok || !lf$single_elem || lf$degree != 1L) return(list(ok = FALSE, reason = "not single-element affine"))
  unit_slope <- is.numeric(lf$c1) && length(lf$c1) == 1L && isTRUE(abs(lf$c1 - 1) < 1e-12)
  if (!any_slope && !unit_slope) return(list(ok = FALSE, reason = "slope is not identically 1"))
  list(ok = TRUE, pred = pred, cut = cut, c0 = lf$c0, c1 = lf$c1, ref = lf$ref)
}
