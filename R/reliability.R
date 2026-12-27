# 信度：後驗平均的變異數，佔它加上平均後驗變異數的比例

#' Reliability of the person estimates
#'
#' For each latent variable `var(mean) / (var(mean) + mean(sd^2))`, where `mean` and `sd` are the posterior mean and SD of each
#' person, as in `predict(f, type = "theta")`. Differences between persons that come from covariates or groups count as
#' true variance.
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
  index <- unique(unlist(cols))
  if (is.null(by)) {
    held <- Filter(length, cols[removed])
    by <- if (length(held) > 0L) Reduce(intersect, held)
    if (length(by) != 1L) {
      why <- if (length(removed) == 0L) "nothing was integrated out" else if (length(removed) == 1L) sprintf("`%s` was integrated out over several indexes", removed) else
        sprintf("%s were integrated out over different indexes", paste(sprintf("`%s`", removed), collapse = " and "))
      graph_stop(sprintf("reliability() cannot tell which index is the person: %s.", why), sprintf("reliability(f, by = \"%s\")", index))
    }
  } else if (!is.character(by) || length(by) != 1L || !by %in% index) {
    stop(sprintf("reliability(): `by` must be an index of the model: %s", paste(index, collapse = ", ")), call. = FALSE)
  }
  from <- if (fit_maximises(object)) removed else graph_unknown(g)
  vars <- Filter(\(v) by %in% cols[[v]] && !g$nodes[[v]]$dist %in% dsl_discrete, from)
  if (length(vars) == 0L) stop(sprintf("reliability(): no variable has one value for each %s", by), call. = FALSE)
  message(sprintf("One value for each %s (%d).", by, length(unique(as.vector(graph_data(g)[[by]])))))
  out <- lapply(stats::setNames(nm = vars), \(v) {
    s <- predict(object, type = v)
    d <- graph_ir(g)$vars[[v]]$dims
    axis <- if (length(d) > 1L) graph_axis(g, v, by)
    if (length(axis) != 1L) axis <- 1L
    # 每人好幾個值時，另一軸的每一格各算一個
    x <- array(seq_len(nrow(s)), d)
    cell <- if (length(d) == 1L) list(x) else apply(x, setdiff(seq_along(d), axis), c, simplify = FALSE)
    r <- vapply(cell, \(i) stats::var(s$mean[i]) / (stats::var(s$mean[i]) + mean(s$sd[i]^2)), 1)
    if (length(r) > 1L) stats::setNames(r, sprintf("[%s]", names(cell) %||% seq_along(r))) else unname(r)
  })
  r <- unlist(out)
  names(r) <- sub(".[", "[", names(r), fixed = TRUE)
  r
}
