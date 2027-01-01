# The derivative of each row with respect to the latent variable of "its own person". Carries (value, derivative) down
# the graph with the chain rule of the expressions, without differences.
# One direction at a time: the same latent element of all persons gets + 1 together. Each row reads the latent variable
# of only one person, so the result is the derivative for that person.
# A value is a vector of length n, or an n x K matrix (one set of thresholds per row)

slope_unread <- function(...) stop(structure(class = c("jaba_slope_unread", "error", "condition"), list(message = sprintf(...), call = NULL)))

# Derivatives of functions of one argument
slope_rules <- list(
  exp = \(x) exp(x), log = \(x) 1 / x, sqrt = \(x) 0.5 / sqrt(x), abs = \(x) sign(x), tanh = \(x) 1 - tanh(x)^2, atanh = \(x) 1 / (1 - x^2),
  expit = \(x) stats::dlogis(x), ilogit = \(x) stats::dlogis(x), logit = \(x) 1 / (x * (1 - x)),
  phi = \(x) stats::dnorm(x), iprobit = \(x) stats::dnorm(x), pnorm = \(x) stats::dnorm(x), probit = \(x) 1 / stats::dnorm(stats::qnorm(x)),
  icloglog = \(x) exp(x - exp(x)), cloglog = \(x) -1 / ((1 - x) * log1p(-x))
)

# The value and derivative of expression e on n rows. env holds the values of the variables, dot the variables that have
# a derivative
slope_eval <- function(e, index, n, env, dot) {
  if (!any(all.vars(e) %in% names(dot))) return(list(v = slope_plain(e, index, n, env), d = 0))
  if (is.name(e)) {
    v <- as.character(e)
    if (length(env[[v]]) != 1L) slope_unread("`%s` is read as a whole", v)
    return(list(v = as.vector(env[[v]]), d = as.vector(dot[[v]])))
  }
  f <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  if (f == "[") {
    if (!is.name(e[[2L]]) || any(all.vars(e)[-1L] %in% names(dot))) slope_unread("the index in `%s` cannot be read", deparse1(e))
    x <- as.character(e[[2L]])
    return(list(v = slope_cells(env[[x]], e, index, n, env), d = slope_cells(dot[[x]], e, index, n, env)))
  }
  a <- lapply(as.list(e)[-1L], slope_eval, index, n, env, dot)
  v <- lapply(a, `[[`, "v")
  d <- lapply(a, `[[`, "d")
  if (f == "(") return(a[[1L]])
  if (f %in% c("+", "-") && length(a) == 1L) return(if (f == "-") list(v = -v[[1L]], d = -d[[1L]]) else a[[1L]])
  if (f == "+") return(list(v = v[[1L]] + v[[2L]], d = d[[1L]] + d[[2L]]))
  if (f == "-") return(list(v = v[[1L]] - v[[2L]], d = d[[1L]] - d[[2L]]))
  if (f == "*") return(list(v = v[[1L]] * v[[2L]], d = d[[1L]] * v[[2L]] + v[[1L]] * d[[2L]]))
  if (f == "/") return(list(v = v[[1L]] / v[[2L]], d = (d[[1L]] - v[[1L]] / v[[2L]] * d[[2L]]) / v[[2L]]))
  if (f %in% c("^", "pow") && identical(d[[2L]], 0)) return(list(v = v[[1L]]^v[[2L]], d = v[[2L]] * v[[1L]]^(v[[2L]] - 1) * d[[1L]]))
  if (f == "ifelse" && identical(d[[1L]], 0)) {
    full <- \(x) if (length(x) == length(v[[1L]])) x else rep_len(x, length(v[[1L]]))
    return(list(v = ifelse(v[[1L]], full(v[[2L]]), full(v[[3L]])), d = ifelse(v[[1L]], full(d[[2L]]), full(d[[3L]]))))
  }
  if (f == "sum" && length(a) == 1L && is.matrix(v[[1L]])) return(list(v = rowSums(v[[1L]]), d = rowSums(d[[1L]] + 0 * v[[1L]])))
  if (length(a) == 1L && !is.null(slope_rules[[f]])) return(list(v = slope_plain(call(f, quote(x)), list(x = v[[1L]]), n, env), d = slope_rules[[f]](v[[1L]]) * d[[1L]]))
  slope_unread("the derivative of `%s` is not known", deparse1(e, width.cutoff = 60L))
}

# Expressions without a derivative: compute the whole group at once if possible, otherwise row by row
slope_plain <- function(e, index, n, env) {
  if (is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && any(vapply(as.list(e)[-(1:2)], identical, NA, quote(expr = )))) {
    return(slope_cells(env[[as.character(e[[2L]])]], e, index, n, env))
  }
  if (sim_vectorises(e)) return(as.vector(eval(sim_by_element(e), index, env)))
  if (length(index) == 0L || !any(all.vars(e) %in% names(index))) {
    x <- as.vector(eval(e, index, env))
    return(if (length(x) == 1L) x else matrix(x, n, length(x), byrow = TRUE))
  }
  rows <- lapply(seq_len(n), \(i) as.vector(eval(e, lapply(index, \(z) if (is.matrix(z)) z[i, ] else rep_len(z, n)[i]), env)))
  if (length(unique(lengths(rows))) != 1L) slope_unread("`%s` has a different length in each row", deparse1(e, width.cutoff = 60L))
  if (length(rows[[1L]]) == 1L) unlist(rows) else do.call(rbind, rows)
}

# x[i, ]: takes a whole row for each row, a matrix. x[i] or x[i, k]: one value per row
slope_cells <- function(x, e, index, n, env) {
  at <- as.list(e)[-(1:2)]
  empty <- vapply(at, identical, NA, quote(expr = ))
  value <- \(i) rep_len(as.vector(eval(sim_by_element(i), index, env)), n)
  if (!any(empty)) {
    if (!all(vapply(at, sim_vectorises, NA))) slope_unread("the index in `%s` cannot be read", deparse1(e))
    i <- lapply(at, value)
    return(as.vector(if (length(i) == 1L) x[i[[1L]]] else x[do.call(cbind, i)]))
  }
  if (length(at) != 2L || sum(empty) != 1L || length(dim(x)) != 2L) slope_unread("`%s` is not one row or one column", deparse1(e))
  if (empty[2L]) x[value(at[[1L]]), , drop = FALSE] else t(x[, value(at[[2L]]), drop = FALSE])
}

# The distribution arguments of every declaration of the observed variable v: value and derivative. values holds the
# values of all unknown variables, cells the elements that get + 1 in this direction (variable name -> positions)
slope_rows <- function(ir, plan, values, given, cells, targets, funs_env) {
  funs <- ir_fun_env()
  parent.env(funs) <- funs_env
  env <- list2env(c(ir$inputs[setdiff(names(ir$inputs), names(values))], values), parent = funs)
  dot <- lapply(stats::setNames(nm = names(cells)), \(v) {
    x <- values[[v]] * 0
    x[cells[[v]]] <- 1
    x
  })
  out <- list()
  for (rows in plan$groups) {
    k <- ir$row_decl[rows[1L]]
    d <- ir$decls[[k]]
    v <- d$target
    if (v %in% given || (d$type != "determ" && !v %in% targets)) next
    n <- length(rows)
    grid <- as.list(as.data.frame(d$grid[rows - ir$gid0[k], , drop = FALSE]))
    full <- \(x) if (is.matrix(x)) x else rep_len(as.vector(x), n)
    if (d$type == "determ") {
      a <- slope_eval(d$rhs, grid, n, env, dot)
      at <- plan$elems[rows]
      if (length(unique(lengths(at))) != 1L) slope_unread("`%s` has a different length in each row", v)
      at <- do.call(rbind, at)
      x <- env[[v]]
      if (is.null(x)) x <- array(NA_real_, ir$vars[[v]]$dims)
      x[at] <- if (is.matrix(a$v)) a$v else rep_len(a$v, length(at))
      assign(v, x, envir = env)
      if (!identical(a$d, 0) || v %in% names(dot)) {
        s <- dot[[v]] %||% (x * 0)
        s[at] <- if (is.matrix(a$d)) a$d else rep_len(a$d, length(at))
        dot[[v]] <- s
      }
      next
    }
    if (length(intersect(names(d$rhs), c("lower_", "upper_"))) > 0L) slope_unread("`%s` is truncated or censored", v)
    a <- lapply(ir_dist_args(d), slope_eval, grid, n, env, dot)
    out[[length(out) + 1L]] <- list(target = v, dist = d$dist, elems = unlist(plan$elems[rows]), rows = rows,
      v = lapply(a, \(x) full(x$v)), d = lapply(a, \(x) if (is.matrix(x$v)) x$v * 0 + x$d else rep_len(x$d, n)))
  }
  out
}

# Categorical observations: the probability p of each category (n x K) and its derivative dp. The first value of the
# categories is from
slope_categories <- list(
  dbern = \(v, d) list(from = 0, p = cbind(1 - v$prob, v$prob), dp = cbind(-d$prob, d$prob)),
  dcat = \(v, d) {
    p <- v$prob / rowSums(v$prob)
    list(from = 1, p = p, dp = d$prob / rowSums(v$prob) - p * rowSums(d$prob) / rowSums(v$prob))
  },
  dordlogit = \(v, d) slope_steps(stats::plogis, stats::dlogis, v, d),
  dordprobit = \(v, d) slope_steps(stats::pnorm, stats::dnorm, v, d),
  dpcm = \(v, d) slope_partial(v, d),
  dtppcm = \(v, d) slope_partial(v, d),
  dcatlogit = \(v, d) slope_softmax(v$z, d$z)
)

slope_steps <- function(cum, dens, v, d) {
  z <- v$cut - v$eta
  dz <- (d$cut - d$eta) * dens(z)
  F <- cbind(0, cum(z), 1)
  D <- cbind(0, dz, 0)
  K <- ncol(F)
  list(from = 1, p = F[, -1L, drop = FALSE] - F[, -K, drop = FALSE], dp = D[, -1L, drop = FALSE] - D[, -K, drop = FALSE])
}

slope_partial <- function(v, d) {
  disc <- v$disc %||% 1
  step <- disc * (v$eta - v$cut)
  dstep <- (d$disc %||% 0) * (v$eta - v$cut) + disc * (d$eta - d$cut)
  add <- \(x) {
    x <- as.matrix(x)
    cbind(0, t(apply(x, 1L, cumsum)) |> matrix(nrow(x)))
  }
  slope_softmax(add(step), add(dstep))
}

slope_softmax <- function(z, dz) {
  top <- z[cbind(seq_len(nrow(z)), max.col(z, "first"))]
  p <- exp(z - top)
  p <- p / rowSums(p)
  list(from = 1, p = p, dp = p * (dz - rowSums(p * dz)))
}
