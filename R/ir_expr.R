# Properties of an expression by itself: simplification, expansion of deterministic nodes, linearity, scale, class. Looks
# only at the text, without plugging in values and without looking at each row

# ---- 1. Symbolic AST simplification and expansion of deterministic nodes (does not rewrite the original ir$decls) ----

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

# Safe symbol substitution that skips the head e[[1]] of a call (so that a variable named c / exp does not break the
# function name)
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

# Build the expansion table of deterministic declarations with a single template (piecewise recursive definitions such as
# mu[1] <- 0; mu[t] <- rho * mu[t-1] are marked automatically as not substitutable by one template)
ir_determ_templates <- function(ir) {
  det_ks <- which(vapply(ir$decls, \(d) identical(d$type, "determ"), logical(1)))
  if (length(det_ks) == 0L) return(list(templates = list(), piecewise = character()))
  tgs <- vapply(ir$decls[det_ks], `[[`, character(1), "target")
  counts <- table(tgs)
  templates <- list()
  piecewise <- character()
  # Built in the topological order of ir$order, so that downstream deterministic nodes automatically expand the upstream
  # ones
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

# Expand the deterministic nodes and constant ranges in an expression to an AST of random variables / data only
ir_inline_expr <- function(ir, expr, templates = ir_determ_templates(ir)$templates, expand_ranges = TRUE) {
  out <- ir_expand_determ_ast(expr, templates)
  if (expand_ranges) {
    env <- list2env(ir$inputs %||% list(), parent = baseenv())
    out <- ir_expand_ranges(out, env)
  }
  ir_ast_simplify(out)
}

# ---- 2. Properties of expressions: linearity, precision or variance, dependence on classes, Rasch ----

# Is expr linear in var (one or several variables, taken together): expr = c0 + Σ_m coef_m * ref_m. This is the only copy
# of this decision in the whole family.
# Reads only the expression, without plugging in values. Not linear: both sides of a product read var, var is inside an
# index, or an unknown function contains var
# - linear: is it linear. why: if not, which part is not
# - ok: linear, and every term is "coefficient × one element", so c0 and terms can be used directly
# - terms: the element ref and the coefficient coef of each term. Expressions that mix elements, such as sum() and c(),
#   are linear but cannot be listed, and terms is NULL
ir_linear_form <- function(expr, var, env = NULL) {
  if (!is.null(env)) expr <- ir_expand_ranges(expr, env)
  reads <- \(e) any(all.vars(e) %in% var)
  no <- \(why, e) list(linear = FALSE, ok = FALSE, why = sprintf("%s in `%s`", why, paste(deparse(e, width.cutoff = 500L), collapse = "")))
  yes <- \(c0, terms, ok = TRUE) list(linear = TRUE, ok = ok, c0 = c0, terms = terms)
  mixed <- list(linear = TRUE, ok = FALSE, c0 = NULL, terms = NULL)
  is_zero <- \(x) is.numeric(x) && length(x) == 1L && x == 0
  some <- \(terms) Filter(\(x) !is_zero(x$coef), terms)
  # Replace the coefficients and the constant term together by f(it)
  each <- function(r, f, ok = r$ok) {
    if (!r$linear || is.null(r$terms)) return(r)
    yes(ir_ast_simplify(f(r$c0)), some(lapply(r$terms, \(x) list(ref = x$ref, coef = ir_ast_simplify(f(x$coef))))), ok)
  }
  # Two parts added or subtracted, or the two branches of ifelse()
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
      # The coefficients of a matrix product or an inner product are not row by row
      return(each(rec(a[[which(hit)]]), \(x) if (hit[1L]) call(fn, x, a[[2L]]) else call(fn, a[[1L]], x), ok = fn == "*"))
    }
    if (fn == "/" && n == 2L) return(if (hit[2L]) no("a latent denominator", e) else each(rec(a[[1L]]), \(x) call("/", x, a[[2L]])))
    if (fn %in% c("[", ".jc_slice")) {
      if (any(hit[-1L])) return(no("a latent index", e))
      # Slices such as v[i, 1:K] and v[i, ] read several elements at once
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
    # Linear functions that mix elements. .jc_*() is the notation of jaba.rcpp for row-by-row evaluation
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

# Analyse the power relation between the expression scale_expr of a normal standard deviation and the variable var:
# - kind = "precision" (sd = c / sqrt(var[idx]), i.e. sd^-2 = c^-2 * var[idx], Gamma conjugate)
# - kind = "variance" (sd = c * sqrt(var[idx]), i.e. sd^2 = c^2 * var[idx], Inv-Gamma conjugate)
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

# Static Rasch / CML decision: is declaration k of the Rasch family, with a slope identically equal to 1 (a 2PL with the
# starting value a = 1 is already stopped at the symbolic level)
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
