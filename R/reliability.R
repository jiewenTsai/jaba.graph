# Reliability: the variance of the posterior means, as a share of itself plus the mean posterior variance

#' Reliability of the person estimates
#'
#' For each latent variable `var(mean) / (var(mean) + mean(sd^2))`, where `mean` and `sd` are the posterior mean and SD of each
#' person, as in `predict(f, type = "theta")`. Differences between persons that come from covariates or groups count as
#' true variance. Persons without any answers are left out.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param by The index of the persons, such as `"person"`. Needed when nothing was integrated out.
#' @param ... Not used.
#' @return A named vector with one value per latent variable. A variable with several values per person has one value for
#'   each of them.
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' reliability(f)
#' }
#' @export
reliability <- function(object, by = NULL, ...) UseMethod("reliability")

#' @rdname reliability
#' @export
reliability.jaba_graph_fit <- function(object, by = NULL, ...) {
  if (...length() > 0L) stop("reliability(): only `by` can be given", call. = FALSE)
  g <- graph_of(object)
  sim_check(object, "reliability()")
  cols <- graph_columns(g)
  removed <- graph_with(g, "integrate_out")
  by <- graph_unit(g, by, "reliability")
  from <- if (fit_maximises(object)) removed else graph_unknown(g)
  vars <- Filter(\(v) by %in% cols[[v]] && !dist_is_discrete(g$nodes[[v]]$dist), from)
  if (length(vars) == 0L) stop(sprintf("reliability(): no variable has one value for each %s", by), call. = FALSE)
  # Values with no data below them have only the prior and do not count
  ir <- graph_ir(g)
  below <- ir_ancestors(ir, unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), \(x) lapply(x$vars, \(y) {
    row <- ir$def[[y]]
    row[!is.na(row) & !is.na(as.vector(ir$values[[y]]))]
  })), use.names = FALSE))
  out <- lapply(stats::setNames(nm = vars), \(v) {
    s <- predict(object, type = v)
    d <- graph_ir(g)$vars[[v]]$dims
    axis <- if (length(d) > 1L) graph_axis(g, v, by)
    if (length(axis) != 1L) axis <- 1L
    # With several values per person, one result for each cell of the other axis
    x <- array(seq_len(nrow(s)), d)
    cell <- if (length(d) == 1L) list(x) else apply(x, setdiff(seq_along(d), axis), c, simplify = FALSE)
    has <- as.vector(ir$def[[v]]) %in% below
    used <- vapply(cell, \(i) sum(has[i]), 1L)
    left <- max(lengths(cell) - used)
    message(sprintf("`%s`: one value for each %s (%d).%s", v, by, max(used), if (left > 0L) sprintf(" Left out: %d without data.", left) else ""))
    cell <- lapply(cell, \(i) i[has[i]])
    r <- vapply(cell, \(i) stats::var(s$mean[i]) / (stats::var(s$mean[i]) + mean(s$sd[i]^2)), 1)
    if (length(r) > 1L) stats::setNames(r, sprintf("[%s]", names(cell) %||% seq_along(r))) else unname(r)
  })
  r <- unlist(out)
  names(r) <- sub(".[", "[", names(r), fixed = TRUE)
  r
}
