# Is a rewrite of the unknown variables a symmetry of the model? Shown from the lines of the graph; no value of an
# unknown is ever tried, so a rewrite that cannot be shown is not reported.
#
# A line keeps its density when its arguments keep their value, or when the rewrite moves its target and its arguments
# together. Three rewrites, three arguments:
#   sign      : every reference has a known sign in every row. With the signs put in, the arguments are the same
#               polynomials; a target that changes its sign needs a density that is symmetric about its centre.
#   permute   : every reference reads the same element as before, for every class.
#   procrustes: the derivative of the arguments along a rotation is 0, and a reflection changes nothing.
# The polynomials come from R/graph_origin_algebra.R.

# ---- Expressions as polynomials ----

inv_odd <- c("tanh", "sinh", "sin", "tan", "atan", "asin", "asinh", "atanh")
inv_even <- c("abs", "cos", "cosh", "log_cosh")
inv_centred <- c("normal", "student_t", "logistic", "double_exponential", "cauchy")

inv_is_ref <- function(e) is.name(e) || (is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]]))
inv_text <- function(p) if (length(p) == 0L) "0" else origin_text(p)
inv_first <- function(p) p[order(names(p))][[1L]]

# leaf(e) gives the polynomial of a reference. A function that the algebra does not know is a symbol named by its arguments
inv_poly <- function(o, e, leaf) {
  if (is.numeric(e) || is.logical(e)) return(origin_const(as.numeric(e)))
  if (inv_is_ref(e)) return(leaf(e))
  if (!is.call(e) || !is.name(e[[1L]])) origin_unread("cannot read `%s`", deparse1(e))
  f <- as.character(e[[1L]])
  x <- lapply(Filter(\(a) !identical(a, quote(expr = )), as.list(e)[-1L]), \(a) inv_poly(o, a, leaf))
  if (f == "(") return(x[[1L]])
  if (f %in% c("+", "-") && length(x) == 1L) return(if (f == "+") x[[1L]] else -x[[1L]])
  if (f %in% c("+", "-")) return(origin_sum(x[[1L]], x[[2L]], if (f == "-") -1 else 1))
  if (f == "*") return(origin_product(o, x[[1L]], x[[2L]]))
  if (f == "/" && length(x[[2L]]) > 0L) return(origin_product(o, x[[1L]], origin_power(o, x[[2L]], -1)))
  if (f == "sqrt") {
    f <- "^"
    x[[2L]] <- c("1" = .5)
  }
  if (f %in% c("^", "pow") && length(x[[1L]]) > 0L && identical(names(x[[2L]]), "1")) {
    power <- x[[2L]][[1L]]
    # the root of a negative number stays as it is written
    if (power == round(power) || length(x[[1L]]) > 1L || x[[1L]][[1L]] > 0) return(origin_power(o, x[[1L]], power))
  }
  if (f == "exp") return(origin_exp(o, x[[1L]]))
  if (f %in% c("plogis", "ilogit", "expit", "inv_logit") && length(x[[1L]]) > 0L) return(origin_cdf(o, "plogis", x[[1L]]))
  if (f %in% c("pnorm", "phi", "Phi", "iprobit") && length(x) == 1L && length(x[[1L]]) > 0L) return(origin_cdf(o, "pnorm", x[[1L]]))
  sign <- 1
  if (f %in% c(inv_odd, inv_even) && length(x) == 1L && length(x[[1L]]) > 0L && inv_first(x[[1L]]) < 0) {
    x[[1L]] <- -x[[1L]]
    if (f %in% inv_odd) sign <- -1
  }
  i <- origin_symbol(o, sprintf("%s(%s)", f, paste(vapply(x, inv_text, ""), collapse = ", ")), "fun")
  o$inner[[as.character(i)]] <- x
  sign * origin_one(o, i)
}

inv_same <- function(a, b, sign = 1) length(origin_sum(a, b, -sign)) == 0L

# ---- Lines ----

# The shape of every variable; a vector-valued draw has its length as the last dimension
inv_dims <- function(g) lapply(graph_ir(g)$vars, `[[`, "dims")

# The lines with a density, their `<-` lines put in and their ranges written out
inv_lines <- function(g) {
  env <- list2env(g$data, parent = g$model$env %||% baseenv())
  inline <- graph_inliner(g)
  size <- inv_dims(g)
  lapply(Filter(\(x) x$op == "~", g$nodes), \(x) {
    if (length(x$vars) > 1L) return(list(target = x$vars, dist = "unread"))
    args <- lapply(c(x$args, inv_bounds(x$rhs, x$dist)), \(a) if (is.null(a)) NULL else ir_expand_ranges(inline(a), env))
    heads <- all.names(x$rhs)
    fixed <- if (isTRUE(x$fixed)) inv_fixed(x$rhs, env)
    list(target = x$name, dist = x$dist, args = Filter(Negate(is.null), args), observed = isTRUE(x$observed), dims = as.integer(size[[x$name]]),
      ordered = "ordered" %in% heads, held = isTRUE(x$fixed), fixed = fixed)
  })
}

# lower = and upper = of the distribution, under any mark
inv_bounds <- function(rhs, dist) {
  while (is.call(rhs) && !identical(rhs[[1L]], as.name(dist))) rhs <- rhs[[2L]]
  as.list(rhs)[c("lower", "upper")] |> Filter(f = Negate(is.null))
}

# The numbers of fix(), or NULL when they cannot be read
inv_fixed <- function(rhs, env) {
  while (is.call(rhs) && !identical(rhs[[1L]], as.name("fix"))) rhs <- rhs[[2L]]
  if (is.call(rhs)) tryCatch(as.numeric(eval(rhs[[3L]], env)), error = \(e) NULL)
}

# All references in an expression, the outer ones only
inv_refs <- function(e) {
  if (inv_is_ref(e)) return(list(e))
  if (!is.call(e)) return(list())
  unlist(lapply(Filter(\(a) !identical(a, quote(expr = )), as.list(e)[-1L]), inv_refs), recursive = FALSE)
}
inv_var <- function(ref) if (is.name(ref)) as.character(ref) else as.character(ref[[2L]])

inv_eval <- function(g, e, values) eval(e, list2env(values, parent = list2env(g$data, parent = g$model$env %||% baseenv())))

# The elements that a reference reads, one row for every row of the line: v[person, f] takes one cell for each row, and
# a range or an empty index gives one column for each of its values
inv_read <- function(g, ref, values) {
  x <- if (is.name(ref)) NULL else values[[inv_var(ref)]] %||% g$data[[inv_var(ref)]]
  if (is.null(x)) return(inv_eval(g, ref, values))
  size <- if (is.null(dim(x))) length(x) else dim(x)
  at <- as.list(ref)[-(1:2)]
  if (length(at) != length(size)) origin_unread("`%s` has another number of indexes", deparse1(ref))
  wide <- vapply(at, \(i) identical(i, quote(expr = )) || dsl_is_range(i), NA)
  at <- Map(\(i, n) if (identical(i, quote(expr = ))) seq_len(n) else as.integer(inv_eval(g, i, values)), at, size)
  if (any(unlist(Map(\(i, n) anyNA(i) || any(i < 1L | i > n), at, size)))) origin_unread("an index of `%s` is outside its size", deparse1(ref))
  cells <- if (any(wide)) expand.grid(at[wide]) else data.frame(1L)
  n <- max(1L, lengths(at[!wide]))
  out <- vapply(seq_len(nrow(cells)), \(j) {
    at[wide] <- as.list(cells[j, ])
    as.numeric(x[ir_linear_index(lapply(at, rep_len, n), size)])
  }, numeric(n))
  if (is.matrix(out) && ncol(out) > 1L) out else matrix(out, nrow = n)
}

# What sym_move() does to numbers put in the place of the elements
inv_moved <- function(group, how, vars, dims, number) {
  n <- vapply(dims[vars], prod, 1)
  row <- matrix(unlist(lapply(n, \(k) if (number) seq_len(k) else rep(1, k))), 1L,
    dimnames = list(NULL, unlist(Map(\(v, k) if (k == 1) v else sprintf("%s[%d]", v, seq_len(k)), vars, n))))
  out <- split(as.vector(sym_move(row, group, how)), rep(factor(vars, vars), n))
  Map(\(x, d) if (length(d) > 1L) array(x, d) else x, out, dims[vars])
}

# ---- Signs ----

inv_sign <- function(g, lines, unknown, group, how) {
  dims <- lapply(lines, `[[`, "dims")
  sign <- inv_moved(group, how, unknown, dims, FALSE)
  sign <- Filter(\(s) any(s < 0), sign)
  if (length(sign) == 0L) return(FALSE)
  for (v in names(sign)) {
    x <- lines[[v]]
    if (x$ordered || (x$held && (length(x$fixed) != length(sign[[v]]) || any(x$fixed != 0 & sign[[v]] < 0, na.rm = TRUE)))) return(FALSE)
  }
  all(vapply(lines, \(x) inv_sign_line(g, x, sign), NA))
}

inv_sign_line <- function(g, x, sign) {
  own <- sign[[x$target[1L]]]
  refs <- unique(Filter(\(r) inv_var(r) %in% names(sign), unlist(lapply(x$args, inv_refs), recursive = FALSE)))
  if (is.null(own) && length(refs) == 0L) return(TRUE)
  if (x$dist == "unread") return(FALSE)
  if (!is.null(own) && x$dist %in% c("lkj_corr", "wishart", "inv_wishart", "multi_normal")) return(inv_sign_matrix(g, x, sign, own))
  if (!is.null(own) && x$dist %in% c("ar1", "random_walk")) {
    if (length(unique(as.vector(own))) > 1L) return(FALSE)
  } else if (!is.null(own) && !(x$dist %in% inv_centred && !any(c("lower", "upper") %in% names(x$args)))) {
    return(FALSE)
  }
  # the sign of every reference in every row; a row of a slice has one sign
  by_row <- lapply(refs, \(r) {
    if (is.name(r)) return(as.vector(sign[[inv_var(r)]]))
    s <- inv_read(g, r, sign)
    if (any(s != s[, 1L])) origin_unread("one row reads both signs")
    s[, 1L]
  })
  # data in the line are known numbers: `i1 * eta[person]` is not there in the rows where i1 is 0
  known <- Filter(\(r) all(all.vars(r) %in% names(g$data)), unique(unlist(lapply(x$args, inv_refs), recursive = FALSE)))
  value <- lapply(known, \(r) as.vector(inv_read(g, r, list())))
  n <- max(lengths(c(by_row, value, list(own))))
  if (any(n %% lengths(c(by_row, value)) != 0L)) return(FALSE)
  value <- lapply(value, rep_len, n)
  rows <- c(lapply(by_row, rep_len, n), list(rep_len(as.vector(own %||% 1), n)))
  names(rows) <- c(vapply(refs, deparse1, ""), "")
  names(value) <- vapply(known, deparse1, "")
  same <- do.call(paste, c(rows, lapply(value, \(v) v == 0)))
  all(vapply(split(seq_len(n), same), \(at) {
    o <- origin_new()
    leaf <- \(turn) \(e) {
      text <- deparse1(e)
      v <- value[[text]][at]
      if (length(v) > 0L && all(v == v[1L])) return(origin_const(v[1L]))
      origin_one(o, origin_symbol(o, text, "par")) * (if (turn && text %in% names(rows)) rows[[text]][at[1L]] else 1)
    }
    turned <- rows[[length(rows)]][at[1L]] < 0
    all(vapply(names(x$args), \(a) {
      inv_same(inv_poly(o, x$args[[a]], leaf(TRUE)), inv_poly(o, x$args[[a]], leaf(FALSE)), if (turned && a == "mu") -1 else 1)
    }, NA))
  }, NA))
}

# A vector or a matrix whose columns change their sign: the matrix of its covariances changes with them
inv_sign_matrix <- function(g, x, sign, own) {
  turn <- \(s) outer(s, s)
  square <- x$dist != "multi_normal"
  s <- if (square) own[1L, ] else if (is.matrix(own)) own[1L, ] else as.vector(own)
  if (any(own != (if (square) turn(s) else matrix(s, NROW(own), length(s), byrow = is.matrix(own))))) return(FALSE)
  if (x$dist == "lkj_corr") return(TRUE)
  known <- \(e, by) {
    v <- if (inv_is_ref(e)) inv_var(e)
    if (!is.null(v) && v %in% names(sign)) return(all(inv_eval(g, e, sign) == by))
    M <- tryCatch(inv_eval(g, e, list()), error = \(err) NULL)
    is.numeric(M) && all(M * by == M)
  }
  if (square) return(known(x$args$Sigma, turn(s)))
  unread <- setdiff(names(x$args), c("mu", "cov", "prec", "corr", "sd"))
  length(unread) == 0L && known(x$args$mu, s) && all(vapply(c("cov", "prec", "corr"), \(a) is.null(x$args[[a]]) || known(x$args[[a]], turn(s)), NA)) &&
    (is.null(x$args$sd) || !any(all.vars(x$args$sd) %in% names(sign)))
}

# ---- Labels ----

inv_permute <- function(g, lines, unknown, group, how) {
  if (is.null(group$latent)) return(inv_exchange(lines, group, how))
  z <- group$latent
  dims <- lapply(lines, `[[`, "dims")
  kind <- stats::setNames(vapply(group$members, `[[`, "", "kind"), vapply(group$members, `[[`, "", "var"))
  binary <- kind[[z]] == "binary_flip"
  axes <- names(kind)[kind == "axis"]
  number <- Map(\(d) if (length(d) > 1L) array(seq_len(prod(d)), d) else seq_len(d), dims[axes])
  moved <- if (length(axes) > 0L) inv_moved(group, how, axes, dims, TRUE)
  classes <- names(Filter(\(x) x$dist %in% c("categorical", "bernoulli") && !x$observed, lines))
  levels <- \(v) if (lines[[v]]$dist == "bernoulli") 0:1 else seq_len(inv_levels(g, lines[[v]], dims))
  label <- if (binary) \(c) 1 - c else \(c) how[1L, c]
  # a reference reads the same element for class c as it does for the new label of c
  steady <- function(ref) {
    others <- setdiff(intersect(all.vars(ref), classes), z)
    at <- expand.grid(c(list(levels(z)), lapply(others, levels)))
    all(vapply(seq_len(nrow(at)), \(i) {
      set <- \(first) stats::setNames(Map(\(v, c) rep(c, prod(dims[[v]])), c(z, others), c(first, as.list(at[i, -1L]))), c(z, others))
      identical(inv_read(g, ref, c(number, set(at[i, 1L]))), inv_read(g, ref, c(moved, set(label(at[i, 1L])))))
    }, NA))
  }
  all(vapply(lines, \(x) {
    if (x$dist == "unread") return(!any(names(kind) %in% x$target))
    if (x$target == z) return(inv_class_prior(g, x, kind, number, moved, how, binary, classes, dims, levels))
    if (x$target %in% names(kind)) return(inv_member_prior(g, x, kind[[x$target]], number, moved))
    refs <- unlist(lapply(x$args, inv_refs), recursive = FALSE)
    touched <- Filter(\(r) any(all.vars(r) %in% names(kind)), refs)
    all(vapply(touched, \(r) inv_var(r) %in% axes && steady(r), NA))
  }, NA))
}

inv_levels <- function(g, x, dims) {
  p <- x$args$p %||% x$args$logit
  if (inv_is_ref(p) && inv_var(p) %in% names(dims)) return(utils::tail(dims[[inv_var(p)]], 1L))
  length(inv_eval(g, p, list())) 
}

# The class itself: its probabilities move with the labels
inv_class_prior <- function(g, x, kind, number, moved, how, binary, classes, dims, levels) {
  p <- x$args$p %||% x$args$logit %||% x$args$probit
  used <- intersect(all.vars(p), names(kind))
  if (binary) return(inv_is_ref(p) && inv_var(p) %in% names(kind)[kind %in% c("complement", "negate")])
  if (length(used) == 0L) {
    value <- tryCatch(inv_eval(g, p, list()), error = \(e) NULL)
    if (is.null(value)) return(FALSE)
    value <- matrix(value, ncol = ncol(how), byrow = !is.matrix(value))
    return(all(value[, how[1L, ], drop = FALSE] == value))
  }
  if (!inv_is_ref(p) || !inv_var(p) %in% names(number)) return(FALSE)
  others <- intersect(all.vars(p), classes)
  at <- if (length(others) > 0L) expand.grid(lapply(others, levels)) else data.frame(none = 1)
  all(vapply(seq_len(nrow(at)), \(i) {
    set <- if (length(others) > 0L) stats::setNames(Map(\(v, c) rep(c, prod(dims[[v]])), others, as.list(at[i, ])), others) else list()
    read <- \(ids) matrix(as.numeric(inv_eval(g, p, c(ids, set))), ncol = ncol(how), byrow = length(dims[[inv_var(p)]]) == 1L)
    identical(read(moved)[, how[1L, ], drop = FALSE], read(number))
  }, NA))
}

# The prior of a variable with one slice per class: element e now holds what element from[e] held, so the two need the
# same prior
inv_member_prior <- function(g, x, kind, number, moved) {
  value <- \(e) tryCatch(as.numeric(inv_eval(g, e, list())), error = \(err) NULL)
  if (kind != "axis") {
    plain <- !x$ordered && !x$held && !any(c("lower", "upper") %in% names(x$args))
    if (kind == "complement") return(plain && x$dist == "beta" && isTRUE(all(value(x$args$alpha) == value(x$args$beta))))
    return(plain && x$dist %in% inv_centred && isTRUE(all(value(x$args$mu) == 0)))
  }
  from <- as.vector(moved[[x$target]])
  if (x$ordered || (x$held && !identical(x$fixed[from], x$fixed))) return(FALSE)
  if (!x$dist %in% c(inv_elementwise, "dirichlet")) return(FALSE)
  n <- length(from)
  spread <- function(a) {
    if (x$dist == "dirichlet" && length(x$dims) == 2L && length(a) == x$dims[2L]) a <- rep(a, each = x$dims[1L])
    if (n %% length(a) != 0L) origin_unread("the size of an argument does not fit")
    rep_len(a, n)
  }
  all(vapply(x$args, \(a) {
    if (!all(all.names(a, functions = TRUE) %in% c(all.vars(a), inv_by_element))) {
      fixed <- value(a)
      return(!is.null(fixed) && identical(spread(fixed)[from], spread(fixed)))
    }
    all(vapply(inv_refs(a), \(r) {
      v <- inv_var(r)
      if (v %in% names(number)) return(identical(as.numeric(spread(as.vector(inv_eval(g, r, moved)))), as.numeric(spread(as.vector(inv_eval(g, r, number))))[from]))
      ids <- tryCatch(as.vector(inv_eval(g, r, inv_numbers(g))), error = \(err) NULL)
      !is.null(ids) && identical(spread(ids)[from], spread(ids))
    }, NA))
  }, NA))
}

inv_elementwise <- c(inv_centred, "lognormal", "half_normal", "half_t", "half_cauchy", "exponential", "gamma", "inv_gamma", "beta", "beta_proportion",
  "uniform", "weibull", "pc_sd", "pc_prec", "flat", "half_flat", "asymmetric_laplace", "shash")
inv_by_element <- c("(", "+", "-", "*", "/", "^", "[", ":", "exp", "log", "sqrt", "abs", "plogis", "qlogis", "pnorm", "qnorm", "tanh", "log1p", "expm1")

# Every unknown variable holds the numbers of its elements
inv_numbers <- function(g) lapply(inv_dims(g)[graph_unknown(g)], \(d) if (length(d) > 1L) array(seq_len(prod(d)), d) else seq_len(d))

# Variables that trade places: every line must turn into the line of its new target
inv_exchange <- function(lines, group, how) {
  to <- unlist(lapply(group$members, \(m) stats::setNames(m$vars[how[1L, ]], m$vars)))
  rename <- function(e) {
    if (is.name(e) && as.character(e) %in% names(to)) return(as.name(to[[as.character(e)]]))
    if (is.call(e)) for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- rename(e[[i]])
    e
  }
  all(vapply(lines, \(x) {
    if (x$dist == "unread") return(!any(x$target %in% names(to)))
    y <- lines[[if (x$target %in% names(to)) to[[x$target]] else x$target]]
    if (!identical(x[c("dist", "ordered", "held", "fixed", "dims")], y[c("dist", "ordered", "held", "fixed", "dims")]) || !setequal(names(x$args), names(y$args))) return(FALSE)
    o <- origin_new()
    leaf <- \(e) origin_one(o, origin_symbol(o, deparse1(e), "par"))
    all(vapply(names(x$args), \(a) inv_same(inv_poly(o, rename(x$args[[a]]), leaf), inv_poly(o, y$args[[a]], leaf)), NA))
  }, NA))
}

# ---- Rotations ----

inv_rotation <- function(g, lines, group) {
  pair <- c(group$anchors, group$latents)
  D <- group$D
  all(vapply(lines, \(x) {
    if (x$dist == "unread") return(!any(x$target %in% pair))
    if (x$target %in% pair) return(inv_round_prior(g, x, D, pair))
    if (!any(unlist(lapply(x$args, all.vars)) %in% pair)) return(TRUE)
    all(vapply(x$args, \(a) inv_round(a, pair, D), NA))
  }, NA))
}

# The density of a row depends on its length only
inv_round_prior <- function(g, x, D, pair) {
  value <- \(e) tryCatch(inv_eval(g, e, list()), error = \(err) NULL)
  if (x$ordered || x$held || any(unlist(lapply(x$args, all.vars)) %in% pair) || !isTRUE(all(value(x$args$mu) == 0))) return(FALSE)
  if (x$dist == "multi_normal") {
    M <- value(x$args$cov %||% x$args$prec)
    return(setequal(names(x$args), c("mu", if (is.null(x$args$cov)) "prec" else "cov")) && is.numeric(M) && all(M == M[1L] * diag(D)))
  }
  if (x$dist != "normal" || length(x$args) != 2L) return(FALSE)
  s <- x$args$sigma
  # the SD may differ between rows, not between columns
  all(vapply(inv_refs(s), \(r) {
    ids <- tryCatch(as.vector(inv_eval(g, r, inv_numbers(g))), error = \(err) NULL)
    if (is.null(ids) || prod(x$dims) %% length(ids) != 0L) return(FALSE)
    ids <- matrix(ids, x$dims[1L], D)
    all(ids == ids[, 1L])
  }, NA)) && all(setdiff(all.names(s), all.vars(s)) %in% inv_by_element)
}

inv_round <- function(e, pair, D) {
  o <- origin_new()
  at <- list()
  entry <- \(ref, d) {
    ref[[4L]] <- d
    origin_symbol(o, deparse1(ref), "par")
  }
  leaf <- function(ref) {
    if (inv_var(ref) %in% pair) {
      if (!is.call(ref) || length(ref) != 4L || !is.numeric(ref[[4L]]) || any(all.vars(ref[[3L]]) %in% pair)) origin_unread("a column of `%s` is not named", inv_var(ref))
      i <- entry(ref, as.integer(ref[[4L]]))
      at[[as.character(i)]] <<- ref
      return(origin_one(o, i))
    }
    if (any(all.vars(ref) %in% pair)) origin_unread("an index reads `%s`", pair[1L])
    origin_one(o, origin_symbol(o, deparse1(ref), "held"))
  }
  p <- inv_poly(o, e, leaf)
  # the derivative when columns a and b turn into each other
  still <- function(p, a, b) {
    inner <- o$inner[intersect(names(o$inner), as.character(inv_ids(o, p)))]
    if (!all(vapply(unlist(inner, recursive = FALSE), still, NA, a = a, b = b))) return(FALSE)
    d <- origin_grad(o, p)
    total <- numeric()
    for (i in names(d)) {
      col <- as.integer(at[[i]][[4L]])
      if (!col %in% c(a, b)) next
      other <- origin_one(o, entry(at[[i]], if (col == a) b else a)) * (if (col == a) 1 else -1)
      total <- origin_sum(total, origin_product(o, d[[i]], other))
    }
    length(total) == 0L || length(origin_clear(o, list(total))) == 0L
  }
  turns <- utils::combn(D, 2L)
  if (!all(apply(turns, 2L, \(ab) still(p, ab[1L], ab[2L])))) return(FALSE)
  mirror <- \(ref) leaf(ref) * (if (inv_var(ref) %in% pair && as.integer(ref[[4L]]) == 1L) -1 else 1)
  inv_same(inv_poly(o, e, mirror), p)
}

# The symbols of a polynomial, those inside its functions too
inv_ids <- function(o, p) {
  seen <- integer()
  new <- origin_ids(o, names(p))
  while (length(new) > 0L) {
    seen <- c(seen, new)
    new <- setdiff(unlist(lapply(o$arg[new], \(a) origin_ids(o, names(a$p)))), seen)
  }
  seen
}
