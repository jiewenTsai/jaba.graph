# Person fit: compare the responses of this person with responses simulated from the model, to see how unlike they are.
# One p value for each person and each observed variable

#' Which persons answer unlike the model
#'
#' Compares the answers of every person with answers simulated from the model at values drawn from the posterior of that
#' person. The statistic is the log-likelihood of the answers minus its expected value. The part that only says how high the
#' latent variable is, is taken out, and the rest is divided by its SD. `p` is the share of simulated data sets that are at
#' least as unlike the model as the answers of the person. A small `p` says that the answers fit badly. It does not say why.
#'
#' With few answers per person a misfitting person is rarely found. The `p` values are not corrected for the number of persons.
#' Every observed variable has its own rows, so answers and response times are tested apart. The person of a row is read from the
#' model, so the outcomes can have different index columns. A normal outcome on the log
#' scale and a lognormal one give the same result.
#'
#' `p` is `NA`, with the reason in `note`, when a person has no answers or when nothing is left to test after the latent
#' variable is taken out, for example with one binary item.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param by The index of the persons, such as `"person"`. Needed when nothing was integrated out.
#' @param draws Number of simulated data sets per person. After a sampler at most the number of its draws.
#' @param seed Seed for [set.seed()].
#' @param ... Not used.
#' @return A data frame with one row per person and outcome: the person, `outcome`, `n` (answers), `statistic` (the average over
#'   the draws), `p` and `note`.
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' person_fit(f, seed = 1)
#' }
#' @export
person_fit <- function(object, by = NULL, draws = 1000, seed = NULL, ...) UseMethod("person_fit")

#' @rdname person_fit
#' @export
person_fit.jaba_graph_fit <- function(object, by = NULL, draws = 1000, seed = NULL, ...) {
  if (...length() > 0L) stop("person_fit(): only `by`, `draws` and `seed` can be given", call. = FALSE)
  if (!is.numeric(draws) || length(draws) != 1L || !isTRUE(draws >= 100)) stop("person_fit(): `draws` must be one number, 100 or more", call. = FALSE)
  g <- graph_of(object)
  sim_check(object, "person_fit()")
  by <- graph_unit(g, by, "person_fit")
  cols <- graph_columns(g)
  removed <- graph_with(g, "integrate_out")
  given <- graph_unknown(g)
  own <- Filter(\(v) by %in% cols[[v]] && !isTRUE(g$nodes[[v]]$observed), given)
  if (length(own) == 0L) stop("person_fit() needs a latent variable for each person, and this model has none.", call. = FALSE)
  if (any(vapply(own, \(v) dist_is_discrete(g$nodes[[v]]$dist), NA))) {
    stop("person_fit() is not available yet for latent classes", call. = FALSE)
  }
  check_converged(object, "person_fit()")
  linked <- if (fit_maximises(object)) setdiff(removed, own)
  if (length(linked) > 0L) {
    graph_stop(sprintf("person_fit() needs joint draws of `%s` and `%s`, because `%s` links the persons.", own[1L], linked[1L], linked[1L]),
      sprintf("person_fit(fit(%s, gibbs()), by = \"%s\")", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions)), by))
  }
  ir <- graph_ir(g)
  who <- fit_rows(g, ir, by, own)
  if (!is.null(seed)) set.seed(seed)
  worlds <- fit_worlds(object)
  plan <- sim_plan(ir)
  if (length(who$rows) == 0L) stop(sprintf("person_fit(): no observed variable has one value of `%s` per row", by), call. = FALSE)
  units <- who$units
  N <- length(units)
  message(sprintf("Persons: %s (%d)", by, N))
  # Which set of values each person uses in each draw
  if (is.null(worlds$weight)) {
    R <- min(draws, worlds$n)
    use <- unique(round(seq(1, worlds$n, length.out = R)))
    R <- length(use)
    if (R < draws) message(sprintf("Uses %d draws of the fit, not %d.", R, draws))
    pick <- NULL
  } else {
    R <- as.integer(draws)
    at <- fit_weight_rows(ir, who, worlds, units)
    pick <- t(vapply(seq_len(N), \(i) sample.int(worlds$n, R, replace = TRUE, prob = worlds$weight[at[i], ]), integer(R)))
    use <- seq_len(worlds$n)
  }
  lost <- setdiff(given, names(worlds$values(1L)))
  if (length(lost) > 0L) {
    graph_stop(sprintf("person_fit() needs draws of `%s`, and it was integrated out before the draws.", lost[1L]),
      graph_without(object, lost, sprintf("person_fit(%%s, by = \"%s\")", by)))
  }
  dirs <- fit_directions(g, ir, own, by)
  cut <- unlist(lapply(g$actions, \(a) if (a$do == "cut_from") a$from))
  table <- lapply(names(who$rows), \(y) {
    bad <- \(why) data.frame(unit = units, outcome = y, n = tabulate(match(who$rows[[y]]$unit, units), N), statistic = NA_real_, p = NA_real_, note = why)
    if (y %in% cut) return(bad("the latent variable was drawn without it"))
    if (!is.null(graph_censor(g, y, 1L))) return(bad("only categorical, normal and lognormal outcomes without censoring"))
    tryCatch(fit_outcome(ir, plan, worlds, given, y, who$rows[[y]], units, dirs, use, pick, R, g$model$env %||% baseenv()),
      jaba_slope_unread = \(e) bad(conditionMessage(e)))
  })
  out <- do.call(rbind, table)
  if (all(is.na(out$p)) && length(unique(out$note)) >= 1L && !any(out$note %in% c("no answers", "nothing left to test"))) {
    graph_stop(sprintf("person_fit() is not available for `%s`: %s.", names(who$rows)[1L], out$note[1L]), more = "No method gives this for this model.")
  }
  # Turn the numbers back into the labels in the data
  raw <- g$data[[by]]
  if (is.factor(raw) || is.character(raw)) {
    label <- as.character(raw)[match(out$unit, as.vector(graph_data(g)[[by]]))]
    out$unit <- ifelse(is.na(label), as.character(out$unit), label)
  }
  names(out)[1L] <- by
  rownames(out) <- NULL
  structure(out, class = c("jaba_person_fit", "data.frame"))
}

# Which column is the person: the index column shared by the integrated variables, or the by that the user wrote
graph_unit <- function(g, by, what) {
  cols <- graph_columns(g)
  index <- unique(unlist(cols))
  if (!is.null(by)) {
    if (!is.character(by) || length(by) != 1L || !by %in% index) {
      stop(sprintf("%s(): `by` must be an index of the model: %s", what, paste(index, collapse = ", ")), call. = FALSE)
    }
    return(by)
  }
  removed <- graph_with(g, "integrate_out")
  held <- Filter(length, cols[removed])
  by <- if (length(held) > 0L) Reduce(intersect, held)
  if (length(by) == 1L) return(by)
  why <- if (length(removed) == 0L) "nothing was integrated out" else if (length(removed) == 1L) {
    sprintf("`%s` was integrated out over several indexes", removed)
  } else sprintf("%s were integrated out over different indexes", paste(sprintf("`%s`", removed), collapse = " and "))
  graph_stop(sprintf("%s() cannot tell which index is the person: %s.", what, why), sprintf("%s(f, by = \"%s\")", what, index))
}

# For each observed variable: the elements with a response, and whom they belong to. That is read from the graph: which
# person the latent variable read upward from this entry belongs to,
# so each observed variable can have its own index column. Only rows that read no latent variable use the column by
fit_rows <- function(g, ir, by, own) {
  data <- graph_data(g)
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  person <- as.vector(data[[by]])
  unit <- lapply(stats::setNames(nm = own), \(v) {
    d <- ir$vars[[v]]$dims
    axis <- if (length(d) > 1L) graph_axis(g, v, by) else 1L
    if (length(axis) != 1L) stop(sprintf("person_fit(): the person index of `%s` cannot be read", v), call. = FALSE)
    arrayInd(seq_len(prod(d)), d)[, axis]
  })
  rows <- lapply(stats::setNames(nm = seen), \(y) {
    who <- fit_who(ir, y, list(unit = unit))
    if (length(person) == length(data[[y]])) who[is.na(who)] <- person[is.na(who)]
    e <- which(!is.na(data[[y]]) & !is.na(who))
    list(elem = e, unit = who[e], y = as.vector(data[[y]])[e])
  })
  rows <- Filter(\(r) length(r$elem) > 0L, rows)
  list(rows = rows, units = sort(unique(c(person, unlist(lapply(rows, `[[`, "unit"))))))
}

# Which row of the weights each person uses
fit_weight_rows <- function(ir, who, worlds, units) {
  first <- who$rows[[1L]]
  at <- rep(NA_integer_, length(units))
  for (y in names(who$rows)) {
    row <- fit_who(ir, y, worlds)[who$rows[[y]]$elem]
    i <- match(who$rows[[y]]$unit, units)
    at[i[!is.na(row)]] <- row[!is.na(row)]
  }
  # For persons whose rows read no latent variable, the weights do not affect the result
  at[is.na(at)] <- 1L
  at
}

# Each direction: one cell of the own latent variable, with + 1 for all persons at the same time
fit_directions <- function(g, ir, own, by) {
  unlist(lapply(own, \(v) {
    d <- ir$vars[[v]]$dims
    if (length(d) == 1L) return(list(stats::setNames(list(seq_len(d)), v)))
    axis <- graph_axis(g, v, by)
    if (length(axis) != 1L) slope_unread("the person index of `%s` cannot be read", v)
    x <- array(seq_len(prod(d)), d)
    lapply(apply(x, setdiff(seq_along(d), axis), c, simplify = FALSE), \(i) stats::setNames(list(i), v))
  }), recursive = FALSE)
}

# The table of one observed variable
fit_outcome <- function(ir, plan, worlds, given, y, seen, units, dirs, use, pick, R, funs_env) {
  N <- length(units)
  q <- length(dirs)
  code <- match(seen$unit, units)
  place <- match(seq_len(length(ir$def[[y]])), seen$elem)
  n <- tabulate(code, N)
  above <- total <- done <- numeric(N)
  empty <- rep(TRUE, N)
  for (s in use) {
    values <- ir$values
    now <- worlds$values(s)
    for (v in given) values[[v]][] <- as.numeric(now[[v]])
    parts <- lapply(dirs, \(cells) slope_rows(ir, plan, values, given, cells, y, funs_env))
    # The quantities of each response at this set of values
    line <- lapply(seq_along(parts[[1L]]), \(b) fit_lines(parts[[1L]][[b]], lapply(parts, `[[`, b), place, seen$y))
    who <- code[unlist(lapply(line, `[[`, "row"))]
    each <- \(what) unlist(lapply(line, `[[`, what))
    # Persons without responses get 0
    here <- sort(unique(who))
    sums <- \(x) replace(numeric(N), here, rowsum(x, who, reorder = TRUE)[, 1L])
    wide <- \(what) do.call(rbind, lapply(line, `[[`, what))
    V <- sums(each("var"))
    B <- vapply(seq_len(q), \(j) sums(wide("cov")[, j]), numeric(N)) |> matrix(N)
    I <- array(vapply(seq_len(q * q), \(j) sums(wide("info")[, j]), numeric(N)), c(N, q, q))
    # Remove the part that is due to the level of the ability: B' I^-
    H <- fit_project(B, I)
    left <- V - rowSums(H * B)
    ok <- n > 0L & left >= 1e-6 * V & V > 0
    empty[ok] <- FALSE
    stat <- \(w, S) (sums(w) - rowSums(H * (vapply(seq_len(q), \(j) sums(S[, j]), numeric(N)) |> matrix(N)))) / sqrt(pmax(left, .Machine$double.xmin))
    obs <- stat(each("w"), wide("s"))
    # How many times each person has drawn this set of values
    times <- if (is.null(pick)) rep(1L, N) else rowSums(pick == s)
    total <- total + ifelse(ok, obs * times, 0)
    for (r in seq_len(max(times))) {
      go <- times >= r
      sim <- lapply(line, \(b) b$draw())
      new <- stat(unlist(lapply(sim, `[[`, "w")), do.call(rbind, lapply(sim, `[[`, "s")))
      hit <- go & ok
      above[hit] <- above[hit] + (new[hit] <= obs[hit] + 1e-9)
      done[hit] <- done[hit] + 1
    }
  }
  p <- ifelse(empty, NA_real_, (1 + above) / (done + 1))
  data.frame(unit = units, outcome = y, n = n, statistic = ifelse(empty, NA_real_, total / pmax(done, 1)), p = p,
    note = ifelse(n == 0L, "no answers", ifelse(empty, "nothing left to test", "")))
}

# Generalized inverse: directions smaller than 1e-8 times the largest eigenvalue are removed
fit_project <- function(B, I) {
  q <- ncol(B)
  if (q == 1L) return(ifelse(I[, 1L, 1L] > 0, B / I[, 1L, 1L], 0) |> matrix(nrow(B)))
  t(vapply(seq_len(nrow(B)), \(i) {
    m <- eigen(matrix(I[i, , ], q), symmetric = TRUE)
    keep <- m$values > 1e-8 * max(m$values, 0) & m$values > 0
    if (!any(keep)) return(numeric(q))
    U <- m$vectors[, keep, drop = FALSE]
    as.vector(U %*% (crossprod(U, B[i, ]) / m$values[keep]))
  }, numeric(q)))
}

# For each response of one declaration: w - E(w), s - E(s), Var(w), Cov(w, s), Var(s), and a function that draws a new set
# of responses
fit_lines <- function(b, all, place, y) {
  row <- place[b$elems]
  keep <- which(!is.na(row))
  row <- row[keep]
  y <- y[row]
  cut <- \(x) lapply(x, \(a) if (is.matrix(a)) a[keep, , drop = FALSE] else a[keep])
  v <- cut(b$v)
  d <- lapply(all, \(x) cut(x$d))
  q <- length(d)
  pair <- expand.grid(i = seq_len(q), j = seq_len(q))
  m <- length(keep)
  if (b$dist %in% c("dnorm", "dlnorm")) {
    at <- if (b$dist == "dnorm") c("mean", "sd") else c("meanlog", "sdlog")
    if (b$dist == "dlnorm") y <- log(y)
    up <- vapply(d, \(x) x[[at[1L]]] / v[[at[2L]]], numeric(m)) |> matrix(m)
    out <- vapply(d, \(x) x[[at[2L]]] / v[[at[2L]]], numeric(m)) |> matrix(m)
    z <- (y - v[[at[1L]]]) / v[[at[2L]]]
    parts <- \(z) list(w = 0.5 - z^2 / 2, s = z * up + (z^2 - 1) * out)
    return(c(list(row = row, var = rep(0.5, m), cov = -out, info = up[, pair$i, drop = FALSE] * up[, pair$j, drop = FALSE] +
      2 * out[, pair$i, drop = FALSE] * out[, pair$j, drop = FALSE], draw = \() parts(stats::rnorm(m))), parts(z)))
  }
  rule <- slope_categories[[b$dist]]
  if (is.null(rule)) slope_unread("only categorical, normal and lognormal outcomes without censoring")
  at <- lapply(d, \(x) rule(v, x))
  p <- pmax(at[[1L]]$p, 0)
  L <- ifelse(p > 0, log(p), 0)
  S <- lapply(at, \(x) ifelse(p > 0, x$dp / p, 0))
  mean_w <- rowSums(p * L)
  mean_s <- lapply(S, \(x) rowSums(p * x))
  W <- L - mean_w
  S <- Map(`-`, S, mean_s)
  take <- \(k) list(w = W[cbind(seq_len(m), k)], s = vapply(S, \(x) x[cbind(seq_len(m), k)], numeric(m)) |> matrix(m))
  C <- t(apply(p, 1L, cumsum)) |> matrix(m)
  K <- ncol(p)
  c(list(row = row, var = rowSums(p * W^2), cov = vapply(S, \(x) rowSums(p * W * x), numeric(m)) |> matrix(m),
    info = vapply(seq_len(nrow(pair)), \(j) rowSums(p * S[[pair$i[j]]] * S[[pair$j[j]]]), numeric(m)) |> matrix(m),
    draw = \() take(pmin(rowSums(stats::runif(m) * C[, K] > C) + 1L, K))), take(as.integer(y - at[[1L]]$from + 1)))
}

#' @export
print.jaba_person_fit <- function(x, ...) {
  for (y in unique(x$outcome)) {
    t <- x[x$outcome == y, ]
    seen <- !is.na(t$p)
    cat(sprintf("%s: %d tested, %d with p < .05 (about 5%% or fewer expected if everybody fits)\n", y, sum(seen), sum(t$p[seen] < .05)))
    if (any(!seen)) for (why in unique(t$note[!seen])) cat(sprintf("  NA: %d, %s\n", sum(t$note == why & !seen), why))
    if (any(seen)) {
      low <- t[seen, ][order(t$p[seen], t$statistic[seen]), c(names(x)[1L], "n", "statistic", "p")]
      print.data.frame(utils::head(low, 10), row.names = FALSE, digits = 3)
    }
  }
  invisible(x)
}
