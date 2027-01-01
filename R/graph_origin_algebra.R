# The algebra of the origin check (see R/graph_origin.R). Unknowns are symbols only and never get a value.
#
# There are three kinds of value:
#   data: a numeric vector without names, of length 1 or the number of rows of the group
#   polynomial: a named numeric vector; a name is a monomial "id^power id^power", and the constant term is named "1"
#   several values (a range, a matrix): a list; a matrix has dim
# o is the environment of one check. Symbol table:
#   name; type: "par" an element of a parameter, "z" a standardized latent variable, "dat" data that differ between rows,
#     "fun" a function;
#   z: whether it contains z; vary: whether it contains data that differ between rows; value: the values of dat;
#   grad: the derivative for each parameter;
#   poly: the expansion when fun is a sum (needed for a common denominator); arg: list(f, p), fun is f(p)

origin_new <- function() {
  o <- new.env(parent = emptyenv())
  o$name <- o$type <- character()
  o$z <- o$vary <- logical()
  o$value <- o$grad <- o$poly <- o$arg <- list()
  o$id <- new.env(hash = TRUE)
  o$parts <- new.env(hash = TRUE)
  o$times <- new.env(hash = TRUE)
  o
}

# Cannot be read: stop this line, no guessing
origin_unread <- function(...) stop(structure(class = c("origin_unread", "error", "condition"), list(message = sprintf(...), call = NULL)))

# The rows of this group must be split further: rows with the same key go together
origin_split <- function(key) stop(structure(class = c("origin_split", "condition"), list(message = "split", call = NULL, key = key)))

origin_symbol <- function(o, name, type, z = FALSE, vary = FALSE, value = NULL, grad = NULL, poly = NULL, arg = NULL) {
  i <- o$id[[name]]
  if (!is.null(i)) return(i)
  i <- length(o$name) + 1L
  o$id[[name]] <- i
  o$name[i] <- name
  o$type[i] <- type
  o$z[i] <- z
  o$vary[i] <- vary
  o$value[i] <- list(value)
  o$grad[i] <- list(grad)
  o$poly[i] <- list(poly)
  o$arg[i] <- list(arg)
  i
}

# ---- Monomials ----

origin_parts <- function(o, key) {
  if (key == "1") return(list(i = integer(), e = numeric()))
  o$parts[[key]]
}

origin_key <- function(o, i, e) {
  keep <- abs(e) > 1e-9
  if (!any(keep)) return("1")
  i <- i[keep]
  e <- e[keep]
  if (length(i) > 1L) {
    at <- order(i)
    i <- i[at]
    e <- e[at]
  }
  key <- paste(i, round(e, 9), sep = "^", collapse = " ")
  if (is.null(o$parts[[key]])) o$parts[[key]] <- list(i = i, e = e)
  key
}

origin_key_times <- function(o, a, b) {
  if (a == "1") return(b)
  if (b == "1") return(a)
  name <- paste0(a, "|", b)
  out <- o$times[[name]]
  if (is.null(out)) {
    p <- origin_parts(o, a)
    q <- origin_parts(o, b)
    i <- unique(c(p$i, q$i))
    e <- numeric(length(i))
    e[match(p$i, i)] <- p$e
    at <- match(q$i, i)
    e[at] <- e[at] + q$e
    o$times[[name]] <- out <- origin_key(o, i, e)
  }
  out
}

# The power of symbol i in each term
origin_power_of <- function(o, keys, i) vapply(keys, \(k) {
  q <- origin_parts(o, k)
  at <- match(i, q$i)
  if (is.na(at)) 0 else q$e[at]
}, 1, USE.NAMES = FALSE)

origin_ids <- function(o, keys) unique(unlist(lapply(unique(keys), \(k) origin_parts(o, k)$i)))

# ---- Polynomials ----

origin_is_data <- function(x) is.numeric(x) && is.null(names(x))
origin_one <- function(o, i, e = 1) stats::setNames(1, origin_key(o, i, e))
origin_const <- function(x) if (x == 0) numeric() else c("1" = x)

# Turn back into data when only the constant term is left
origin_plain <- function(p) if (length(p) == 0L) 0 else if (length(p) == 1L && identical(names(p), "1")) unname(p) else p

# Turn data into a polynomial. When it differs by row it is a dat symbol, and equal content uses the same one
origin_poly <- function(o, x) {
  if (!origin_is_data(x)) return(x)
  if (length(x) == 0L || anyNA(x) || any(!is.finite(x))) origin_unread("a value is missing or not finite")
  if (length(x) == 1L || all(x == x[1L])) return(origin_const(x[1L]))
  for (i in o$dat) if (identical(o$value[[i]], x)) return(origin_one(o, i))
  i <- origin_symbol(o, paste("dat", length(o$name)), "dat", vary = TRUE, value = x)
  o$dat <- c(o$dat, i)
  origin_one(o, i)
}

origin_sum <- function(a, b, sign = 1) {
  if (length(b) == 0L) return(a)
  b <- b * sign
  if (length(a) == 0L) return(b)
  at <- match(names(b), names(a))
  both <- !is.na(at)
  if (!any(both)) return(c(a, b))
  old <- a[at[both]]
  a[at[both]] <- old + b[both]
  zero <- abs(a[at[both]]) <= 1e-10 * (abs(old) + abs(b[both]))
  out <- c(a, b[!both])
  if (any(zero)) out[-at[both][zero]] else out
}

origin_product <- function(o, a, b) {
  if (length(a) == 0L || length(b) == 0L) return(numeric())
  if (length(a) > length(b)) {
    swap <- a
    a <- b
    b <- swap
  }
  if (length(a) * length(b) > 20000) origin_unread("the expression has too many terms")
  out <- numeric()
  for (j in seq_along(a)) {
    term <- b * a[[j]]
    if (names(a)[j] != "1") names(term) <- vapply(names(b), \(k) origin_key_times(o, names(a)[j], k), "", USE.NAMES = FALSE)
    out <- origin_sum(out, term)
  }
  out
}

# The derivative with respect to each parameter element: a list, named by the id of the parameter, whose values are
# polynomials
origin_grad <- function(o, p) {
  out <- list()
  for (j in seq_along(p)) {
    q <- origin_parts(o, names(p)[j])
    for (h in seq_along(q$i)) {
      g <- origin_symbol_grad(o, q$i[h])
      if (length(g) == 0L) next
      e <- q$e
      e[h] <- e[h] - 1
      outer <- stats::setNames(p[[j]] * q$e[h], origin_key(o, q$i, e))
      for (v in names(g)) out[[v]] <- origin_sum(out[[v]] %||% numeric(), origin_product(o, outer, g[[v]]))
    }
  }
  Filter(length, out)
}

origin_symbol_grad <- function(o, i) {
  if (o$type[i] == "par") return(stats::setNames(list(c("1" = 1)), i))
  g <- o$grad[[i]]
  if (is.function(g)) o$grad[i] <- list(g <- g(i))
  g
}

origin_scale_grad <- function(o, g, p) Filter(length, lapply(g, \(x) origin_product(o, x, p)))

# ---- Functions. The symbol of a function is named by its content, so equal expressions are the same symbol ----

origin_text <- function(p) {
  p <- p[order(names(p))]
  paste(signif(p, 12), names(p), collapse = " + ")
}

origin_fun <- function(o, f, p, grad, poly = NULL) {
  ids <- origin_ids(o, names(p))
  origin_symbol(o, sprintf("%s(%s)", f, origin_text(p)), "fun", z = any(o$z[ids]), vary = any(o$vary[ids]), grad = grad, poly = poly, arg = list(f = f, p = p))
}

# Take out the common coefficient and monomial: p = c * key * rest
origin_pull <- function(o, p, skip = character()) {
  q <- lapply(names(p), \(k) origin_parts(o, k))
  i <- unlist(lapply(q, `[[`, "i"))
  e <- unlist(lapply(q, `[[`, "e"))
  ids <- unique(i)
  at <- match(i, ids)
  # For a symbol that some terms do not have, the lowest power is 0 or negative
  low <- vapply(split(e, factor(at, seq_along(ids))), min, 1, USE.NAMES = FALSE)
  some <- tabulate(at, length(ids)) < length(p)
  low[some] <- pmin(low[some], 0)
  low[o$type[ids] %in% skip] <- 0
  key <- origin_key(o, ids, low)
  rest <- if (key == "1") p else origin_product(o, p, stats::setNames(1, origin_key(o, ids, -low)))
  rest <- rest[order(names(rest))]
  list(c = rest[[1L]], key = key, p = rest / rest[[1L]])
}

origin_power <- function(o, p, e) {
  if (e == 0) return(c("1" = 1))
  if (e == round(e) && e > 0 && e < 9) return(Reduce(\(a, b) origin_product(o, a, b), rep(list(p), e)))
  if (length(p) == 1L) {
    q <- origin_parts(o, names(p))
    sign <- if (p[[1L]] < 0 && e %% 2 == 1) -1 else 1
    return(stats::setNames(sign * abs(p[[1L]])^e, origin_key(o, q$i, q$e * e)))
  }
  u <- origin_pull(o, p)
  if (u$c < 0 && e != round(e)) {
    u$c <- -u$c
    u$p <- -u$p
  }
  base <- origin_fun(o, "sum", u$p, \(i) origin_grad(o, u$p), poly = u$p)
  out <- origin_one(o, base, e) * (if (u$c < 0) (if (e %% 2 == 1) -1 else 1) * abs(u$c)^e else u$c^e)
  if (u$key == "1") out else origin_product(o, out, origin_power(o, stats::setNames(1, u$key), e))
}

origin_exp <- function(o, p) {
  out <- c("1" = 1)
  for (j in seq_along(p)) {
    key <- names(p)[j]
    if (key == "1") {
      out <- out * exp(p[[j]])
      next
    }
    q <- origin_parts(o, key)
    inner <- if (length(q$i) == 1L && q$e == 1) o$arg[[q$i]]
    term <- if (identical(inner$f, "log")) origin_power(o, inner$p, p[[j]]) else origin_one(o, origin_exp_one(o, stats::setNames(1, key)), p[[j]])
    out <- origin_product(o, out, term)
  }
  out
}

# exp() of one term and log() of one symbol are functions of their own, so that the derivative does not read a later
# value of the loop
origin_exp_one <- function(o, p) origin_fun(o, "exp", p, \(i) origin_scale_grad(o, origin_grad(o, p), origin_one(o, i)))

origin_log_one <- function(o, h) {
  p <- origin_one(o, h)
  origin_one(o, origin_fun(o, "log", p, \(i) origin_scale_grad(o, origin_grad(o, p), origin_one(o, h, -1))))
}

origin_log <- function(o, p) {
  if (length(p) > 1L) {
    u <- origin_pull(o, p)
    base <- origin_fun(o, "sum", u$p, \(i) origin_grad(o, u$p), poly = u$p)
    out <- origin_log(o, origin_one(o, base))
    if (u$key != "1") out <- origin_sum(out, origin_log(o, stats::setNames(1, u$key)))
    return(origin_sum(out, origin_const(log(abs(u$c)))))
  }
  q <- origin_parts(o, names(p))
  out <- origin_const(log(abs(p[[1L]])))
  for (h in seq_along(q$i)) {
    inner <- o$arg[[q$i[h]]]
    term <- if (identical(inner$f, "exp")) inner$p else origin_log_one(o, q$i[h])
    out <- origin_sum(out, term, q$e[h])
  }
  out
}

# Smooth function of one argument. Its derivative is another symbol, which does not affect the decision
origin_smooth <- function(o, f, p) {
  origin_one(o, origin_fun(o, f, p, \(i) origin_scale_grad(o, origin_grad(o, p), origin_one(o, origin_fun(o, paste0("d", f), p, NULL)))))
}

# Distribution functions: f(-p) is written as 1 - f(p), so that the same value has only one notation
origin_cdf <- function(o, f, p) {
  first <- p[order(names(p))][[1L]]
  if (first < 0) return(origin_sum(c("1" = 1), origin_cdf(o, f, -p), -1))
  if (f == "pnorm") return(origin_smooth(o, f, p))
  origin_one(o, origin_fun(o, f, p, \(i) origin_scale_grad(o, origin_grad(o, p), origin_sum(origin_one(o, i), origin_one(o, i, 2), -1))))
}

# Functions allowed in expressions: data for data, poly for polynomials
origin_functions <- list(
  exp = list(data = exp, poly = origin_exp),
  log = list(data = log, poly = origin_log),
  sqrt = list(data = sqrt, poly = \(o, p) origin_power(o, p, .5)),
  ilogit = list(data = stats::plogis, poly = \(o, p) origin_cdf(o, "plogis", p)),
  iprobit = list(data = stats::pnorm, poly = \(o, p) origin_cdf(o, "pnorm", p)),
  icloglog = list(data = \(x) -expm1(-exp(x)), poly = \(o, p) origin_sum(c("1" = 1), origin_exp(o, -origin_exp(o, p)), -1)),
  logit = list(data = stats::qlogis, poly = \(o, p) origin_inverse_cdf(o, "plogis", p)),
  probit = list(data = stats::qnorm, poly = \(o, p) origin_inverse_cdf(o, "pnorm", p)),
  log1p = list(data = log1p, poly = \(o, p) origin_log(o, origin_sum(p, c("1" = 1)))),
  expm1 = list(data = expm1, poly = \(o, p) origin_sum(origin_exp(o, p), c("1" = -1))),
  tanh = list(data = tanh, poly = \(o, p) origin_smooth(o, "tanh", p)),
  sin = list(data = sin, poly = \(o, p) origin_smooth(o, "sin", p)),
  cos = list(data = cos, poly = \(o, p) origin_smooth(o, "cos", p)),
  atan = list(data = atan, poly = \(o, p) origin_smooth(o, "atan", p))
)
origin_functions[c("expit", "plogis")] <- origin_functions["ilogit"]
origin_functions[c("phi", "pnorm")] <- origin_functions["iprobit"]
origin_functions$qlogis <- origin_functions$logit
origin_functions$qnorm <- origin_functions$probit

origin_inverse_cdf <- function(o, f, p) {
  if (length(p) == 1L && p[[1L]] == 1) {
    q <- origin_parts(o, names(p))
    inner <- if (length(q$i) == 1L && q$e == 1) o$arg[[q$i]]
    if (identical(inner$f, f)) return(inner$p)
  }
  if (f != "plogis") return(origin_smooth(o, "qnorm", p))
  rest <- origin_plain(origin_sum(c("1" = 1), p, -1))
  origin_sum(origin_log(o, p), if (origin_is_data(rest)) origin_const(log(rest)) else origin_log(o, rest), -1)
}

# ---- Equations. An equation is a list: id of the parameter -> coefficient (polynomial); the sum must be 0 ----

# Clear denominators: multiply away negative powers, expand powers of sums
origin_clear <- function(o, g) {
  for (round in 1:12) {
    ids <- origin_ids(o, unlist(lapply(g, names)))
    ids <- ids[!vapply(o$poly[ids], is.null, NA)]
    done <- TRUE
    for (i in ids) {
      e <- unlist(lapply(g, \(p) origin_power_of(o, names(p), i)))
      low <- min(e)
      if (low == 0 && max(e) < 1) next
      done <- FALSE
      g <- lapply(g, \(p) {
        out <- numeric()
        power <- origin_power_of(o, names(p), i) - low
        for (j in seq_along(p)) {
          whole <- floor(power[j] + 1e-9)
          key <- origin_key_times(o, names(p)[j], origin_key(o, i, -low - whole))
          out <- origin_sum(out, origin_product(o, stats::setNames(p[[j]], key), if (whole > 0) origin_power(o, o$poly[[i]], whole) else c("1" = 1)))
        }
        out
      })
    }
    if (done) return(Filter(length, g))
  }
  origin_unread("the fractions in this line are too deep")
}

# Split every term into two parts: the symbols chosen by pick, and the others. Returns a list named by the chosen part,
# whose values are equations
origin_separate <- function(o, g, pick) {
  out <- list()
  for (v in names(g)) {
    p <- g[[v]]
    for (j in seq_along(p)) {
      q <- origin_parts(o, names(p)[j])
      w <- pick(q$i)
      key <- origin_key(o, q$i[w], q$e[w])
      if (is.null(out[[key]])) out[[key]] <- list()
      out[[key]][[v]] <- origin_sum(out[[key]][[v]] %||% numeric(), stats::setNames(p[[j]], origin_key(o, q$i[!w], q$e[!w])))
    }
  }
  Filter(length, lapply(out, \(r) Filter(length, r)))
}

# Cancel the factors that every term has. Data are not cancelled, because they are 0 in some rows
origin_tidy <- function(o, g) {
  g <- Filter(length, g)
  if (length(g) == 0L) return(g)
  big <- max(abs(unlist(g)))
  g <- Filter(length, lapply(g, \(p) p[abs(p) > 1e-10 * big] / big))
  keys <- unique(unlist(lapply(g, names)))
  f <- origin_pull(o, stats::setNames(rep(1, length(keys)), keys), skip = "dat")$key
  if (f != "1") {
    q <- origin_parts(o, f)
    back <- stats::setNames(1, origin_key(o, q$i, -q$e))
    g <- lapply(g, \(p) origin_product(o, back, p))
  }
  origin_common_sum(o, g)
}

# Also cancel when every term has the same sum (for example 1 - g[1]); otherwise the number of terms keeps growing during
# the elimination
origin_common_sum <- function(o, g) {
  n <- lengths(g)
  if (min(n) == 1L || min(n) > 40L) return(g)
  by <- origin_pull(o, g[[which.min(n)]])$p
  if (any(o$type[origin_ids(o, names(by))] == "dat")) return(g)
  out <- list()
  for (v in names(g)) {
    q <- origin_divide(o, g[[v]], by)
    if (is.null(q)) return(g)
    out[[v]] <- q
  }
  out
}

# Long division of polynomials; returns NULL if it does not divide exactly
origin_divide <- function(o, p, by) {
  first <- origin_first(o, by)
  q <- origin_parts(o, names(first))
  inverse <- stats::setNames(1 / first[[1L]], origin_key(o, q$i, -q$e))
  out <- numeric()
  for (step in seq_len(length(p) + 1L)) {
    if (length(p) == 0L) return(out)
    w <- origin_product(o, origin_first(o, p), inverse)
    out <- origin_sum(out, w)
    p <- origin_sum(p, origin_product(o, w, by), -1)
  }
  NULL
}

# The first term in lexicographic order
origin_first <- function(o, p) {
  for (i in sort(origin_ids(o, names(p)))) {
    e <- origin_power_of(o, names(p), i)
    p <- p[e == max(e)]
    if (length(p) == 1L) break
  }
  p
}

# A quantity p that must not change: for every row and every power of z it must stay the same separately. Returns a list
# of equations whose coefficients contain only parameter symbols.
# Rows of one group differ only in the data values, so take the data columns as a matrix and use its row space, instead
# of computing row by row
origin_equations <- function(o, p) {
  if (origin_is_data(p)) return(list())
  by_z <- origin_separate(o, origin_clear(o, origin_grad(o, p)), \(i) o$z[i])
  unlist(lapply(unname(by_z), \(g) {
    g <- origin_tidy(o, g)
    ids <- origin_ids(o, unlist(lapply(g, names)))
    mixed <- ids[o$type[ids] == "fun" & o$vary[ids]]
    # A function contains data that differ by row and cannot be cancelled: note it first; origin_line() computes separately
    # by the data values
    if (length(mixed) > 0L) {
      o$mixed <- union(o$mixed, mixed)
      o$bound <- c(o$bound, unname(origin_separate(o, g, \(i) o$type[i] == "dat" | o$vary[i])))
      return(list())
    }
    if (!any(o$type[ids] == "dat")) return(list(g))
    by_data <- origin_separate(o, g, \(i) o$type[i] == "dat")
    V <- vapply(names(by_data), \(k) {
      q <- origin_parts(o, k)
      out <- rep(1, o$n)
      for (h in seq_along(q$i)) out <- out * o$value[[q$i[h]]]^q$e[h]
      out
    }, numeric(o$n))
    big <- apply(abs(V), 2L, max)
    V <- V / rep(big, each = o$n)
    dec <- qr(V, tol = 1e-8)
    rank <- seq_len(dec$rank)
    if (dec$rank == ncol(V)) return(unname(by_data))
    R <- qr.R(dec)[rank, , drop = FALSE]
    B <- solve(R[, rank, drop = FALSE], R)
    B[abs(B) < 1e-9] <- 0
    lapply(rank, \(r) {
      out <- list()
      for (m in which(B[r, ] != 0)) {
        at <- dec$pivot[m]
        for (v in names(by_data[[at]])) out[[v]] <- origin_sum(out[[v]] %||% numeric(), by_data[[at]][[v]] * B[r, m] * big[[at]])
      }
      Filter(length, out)
    })
  }), recursive = FALSE)
}

# The data used by these symbols; rows with equal values are one group
origin_value_key <- function(o, ids) {
  dat <- integer()
  walk <- function(ids) for (i in ids) if (o$type[i] == "dat") dat <<- c(dat, i) else if (o$vary[i]) walk(origin_ids(o, names(o$arg[[i]]$p)))
  walk(ids)
  key <- do.call(paste, lapply(o$value[unique(dat)], \(x) match(x, unique(x))))
  match(key, unique(key))
}

# ---- Solve: eliminate one by one ----
# The names of o$pivot are the eliminated parameters, the values are list(order, lead, rest):
# lead * d[col] + sum(rest * d) = 0

origin_reduce <- function(o, g) {
  repeat {
    hit <- intersect(names(g), names(o$pivot))
    if (length(hit) == 0L) return(g)
    # Those already completely fixed are simply removed
    known <- vapply(o$pivot[hit], \(x) length(x$rest) == 0L, NA)
    if (any(known)) {
      g[hit[known]] <- NULL
      hit <- hit[!known]
      if (length(hit) == 0L) return(origin_tidy(o, g))
    }
    col <- hit[which.min(vapply(o$pivot[hit], `[[`, 1L, "order"))]
    p <- o$pivot[[col]]
    w <- g[[col]]
    g[[col]] <- NULL
    if (!is.null(p$lead)) g <- lapply(g, \(x) origin_product(o, x, p$lead))
    for (v in names(p$rest)) g[[v]] <- origin_sum(g[[v]] %||% numeric(), origin_product(o, w, p$rest[[v]]), -1)
    g <- Filter(length, g)
    if (length(g) == 0L) return(g)
    if (sum(lengths(g)) > 3000L) origin_unread("the equations have too many terms")
    g <- origin_tidy(o, origin_clear(o, g))
  }
}

origin_push <- function(o, g) {
  o$seen <- union(o$seen, names(g))
  g <- origin_reduce(o, g)
  if (length(g) == 0L) return(invisible())
  # Eliminate the one with the simplest coefficient first. Among equally simple ones eliminate the newest; otherwise each
  # item is attached behind the previous item, and the chain gets longer and longer
  constant <- vapply(g, \(p) identical(names(p), "1"), NA)
  at <- order(!constant, lengths(g), -as.integer(names(g)))[1L]
  col <- names(g)[at]
  lead <- g[[at]]
  rest <- g[-at]
  if (length(lead) == 1L) {
    q <- origin_parts(o, names(lead))
    rest <- lapply(rest, \(p) origin_product(o, p, stats::setNames(1 / lead[[1L]], origin_key(o, q$i, -q$e))))
    lead <- NULL
  }
  o$pivot[[col]] <- list(order = length(o$pivot) + 1L, lead = lead, rest = rest)
}

# When the parameter free moves a little, how the other parameters move with it
origin_direction <- function(o, free) {
  d <- stats::setNames(list(c("1" = 1)), free)
  for (col in rev(names(o$pivot))) {
    p <- o$pivot[[col]]
    move <- numeric()
    for (v in intersect(names(p$rest), names(d))) move <- origin_sum(move, origin_product(o, p$rest[[v]], d[[v]]), -1)
    if (length(move) == 0L) next
    d[[col]] <- move
    if (is.null(p$lead)) next
    d[names(d) != col] <- lapply(d[names(d) != col], \(x) origin_product(o, x, p$lead))
    d <- origin_tidy(o, origin_clear(o, d))
  }
  origin_tidy(o, origin_clear(o, d))
}

# How much the polynomial p moves along the direction d
origin_move <- function(o, p, d) {
  if (origin_is_data(p)) return(numeric())
  g <- origin_grad(o, p)
  out <- numeric()
  for (v in intersect(names(g), names(d))) out <- origin_sum(out, origin_product(o, g[[v]], d[[v]]))
  if (length(out) == 0L) return(out)
  origin_clear(o, list(out)) |> (\(x) if (length(x) == 0L) numeric() else x[[1L]])()
}
