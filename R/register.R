# 登記的分配：每一筆是 list(args, logd(x, a), rand(n, a), support, center(a))，a 是引數的 list。
# 名稱是 IR 的名稱 d_<名稱>。語法、ir_logjoint()、simulate() 和引擎都從這裡讀
registered <- new.env(parent = emptyenv())

#' Add a distribution to the model language
#'
#' After `register_distribution("gumbel", c("mu", "beta"), log_prob = ...)` a model can say
#' `y ~ gumbel(mu, beta) |> manifest()` or `b ~ gumbel(0, 1, dim = J)`. A distribution is for one number per row, with
#' arguments that are one number per row. The registration lasts for the R session.
#'
#' `half_t(df, scale)`, a prior for a standard deviation, and `half_t_var(df, scale)`, the same prior written for the
#' variance, are always there: `v ~ half_t_var(3, 1)` says that `sqrt(v)` is half-t with 3 degrees of freedom and scale 1.
#'
#' `jaba.rcpp` updates a variable with a registered prior by Metropolis-Hastings in `gibbs()` and by a numerical Newton
#' step in `ecm()`. `jaba.torch` needs the density in Python, and stops at a name that it does not know.
#'
#' @param name The name in the model: letters, digits and `_`.
#' @param args Names of the arguments, in order.
#' @param log_prob `function(x, ...)` with the arguments in `args`: the log density, for vectors, with every term that
#'   depends on the arguments.
#' @param random `function(n, ...)`: `n` draws, for [simulate()][simulate.jaba_graph_fit].
#' @param support `c(lower, upper)` of `x`.
#' @param init `function(...)`: a typical value, the start of a search. By default the mean of 200 draws, or a point of
#'   the support.
#' @return The name, invisibly. `registered_distributions()` gives a list with one element per distribution, named
#'   `d_<name>`, for engine packages.
#' @examples
#' register_distribution("gumbel", c("mu", "beta"),
#'   log_prob = \(x, mu, beta) -(x - mu) / beta - exp(-(x - mu) / beta) - log(beta),
#'   random = \(n, mu, beta) mu - beta * log(-log(runif(n))))
#' m <- jaba_model({
#'   mu ~ normal(0, 5)
#'   y  ~ gumbel(mu, 1) |> manifest()
#' })
#' @export
register_distribution <- function(name, args, log_prob, random = NULL, support = c(-Inf, Inf), init = NULL) {
  if (!is.character(name) || length(name) != 1L || !grepl("^[A-Za-z][A-Za-z0-9_]*$", name)) {
    stop("register_distribution: `name` must be one name made of letters, digits and _", call. = FALSE)
  }
  if (name %in% names(dsl_dists)) stop(sprintf("register_distribution: %s() is built in", name), call. = FALSE)
  args <- as.character(args)
  takes <- \(f) "..." %in% names(formals(f)) || all(args %in% names(formals(f)))
  if (!is.function(log_prob) || !takes(log_prob)) {
    stop(sprintf("register_distribution: `log_prob` must be function(x, %s)", paste(args, collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(support) || length(support) != 2L || !(support[1L] < support[2L])) {
    stop("register_distribution: `support` must be c(lower, upper)", call. = FALSE)
  }
  with_args <- function(f, first, a) do.call(f, c(first, if (takes(f)) a[args] else unname(a[args])))
  assign(paste0("d_", name), list(
    args = args,
    logd = function(x, a) {
      out <- with_args(log_prob, list(x), a)
      if (length(out) != length(x)) {
        stop(sprintf("the log density of %s() returned %d values for %d rows", name, length(out), length(x)), call. = FALSE)
      }
      out
    },
    rand = function(n, a) {
      if (is.null(random)) stop(sprintf("%s() was registered without `random`, so it cannot be simulated", name), call. = FALSE)
      with_args(random, list(n), a)
    },
    support = as.numeric(support),
    center = if (!is.null(init)) \(a) with_args(init, list(), a) else if (is.null(random)) \(a) {
      if (all(is.finite(support))) mean(support) else if (is.finite(support[1L])) support[1L] + 1 else if (is.finite(support[2L])) support[2L] - 1 else 0
    }
  ), envir = registered)
  invisible(name)
}

#' @rdname register_distribution
#' @export
registered_distributions <- function() mget(ls(registered), envir = registered)

# 值一定是正的（登記的分配看它的範圍）。名稱是模型語法裡的
dist_is_positive <- function(dist) {
  dist %in% c("lognormal", "exponential", "gamma", "inv_gamma", "weibull", "half_normal", "half_flat", "pc_sd", "pc_prec") |
    vapply(dist, \(d) isTRUE(registered[[paste0("d_", d)]]$support[1L] >= 0), NA)
}

# 內建登記：half_t_var(df, scale) 是 v = s^2、s ~ half_t(df, scale) 的密度，p(v) = 2 dt(sqrt(v) / A, df) / A / (2 sqrt(v))
register_distribution("half_t", c("df", "scale"),
  log_prob = \(x, df, scale) ifelse(x >= 0, log(2) + stats::dt(x / scale, df, log = TRUE) - log(scale), -Inf),
  random = \(n, df, scale) scale * abs(stats::rt(n, df)), support = c(0, Inf), init = \(df, scale) scale)
register_distribution("half_t_var", c("df", "scale"),
  log_prob = \(x, df, scale) ifelse(x > 0, stats::dt(sqrt(pmax(x, 0)) / scale, df, log = TRUE) - log(scale) - log(pmax(x, 0)) / 2, -Inf),
  random = \(n, df, scale) (scale * stats::rt(n, df))^2, support = c(0, Inf), init = \(df, scale) scale^2)
