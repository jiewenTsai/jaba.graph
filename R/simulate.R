# 順著圖抽一組資料，三個引擎共用。不經過引擎，照 IR 的計算順序抽。
# 計畫：所有列依拓撲層級分組，同一層、同一個宣告的列彼此不相依。式子只用逐元素的運算時整組一次算
# （x[a, b] 改成 x[cbind(a, b)]），其他逐列算

# 每個分布怎麼抽：n 個，參數是已經求值的清單（長度 1 或 n）
sim_dists <- list(
  dnorm = \(n, a) stats::rnorm(n, a$mean, a$sd),
  dlnorm = \(n, a) stats::rlnorm(n, a$meanlog, a$sdlog),
  dbern = \(n, a) stats::rbinom(n, 1, a$prob),
  dbern_3pl = \(n, a) stats::rbinom(n, 1, a$g + (1 - a$g) * stats::plogis(a$eta)),
  dbin = \(n, a) stats::rbinom(n, a$size, a$prob),
  dpois = \(n, a) stats::rpois(n, a$lambda),
  dexp = \(n, a) stats::rexp(n, a$rate),
  dgamma = \(n, a) stats::rgamma(n, a$shape, scale = a$scale),
  dbeta = \(n, a) stats::rbeta(n, a$shape1, a$shape2),
  dunif = \(n, a) stats::runif(n, a$min, a$max),
  dlogis = \(n, a) stats::rlogis(n, a$location, a$scale),
  dt = \(n, a) a$mu + a$sigma * stats::rt(n, a$df),
  dweib = \(n, a) stats::rweibull(n, a$shape, a$scale),
  dnegbin = \(n, a) stats::rnbinom(n, size = a$size, prob = a$prob),
  dnegbin_log = \(n, a) stats::rnbinom(n, size = a$size, mu = exp(a$log_mu)),
  # SHASHo：sinh(tau * asinh((x - mu) / sigma) - nu) ~ N(0, 1)
  dshash = \(n, a) a$mu + a$sigma * sinh((asinh(stats::rnorm(n)) + a$nu) / a$tau),
  # 非對稱 Laplace：(x - mu) / sigma 有 1 - tau 的機率是 Exp(tau)，其他是 -Exp(1 - tau)
  dald = \(n, a) {
    tau <- rep_len(a$tau, n)
    a$mu + a$sigma * ifelse(stats::runif(n) > tau, stats::rexp(n, tau), -stats::rexp(n, 1 - tau))
  },
  # 1 / x ~ Gamma(shape, rate = 1 / rate)
  dinvgamma = \(n, a) 1 / stats::rgamma(n, a$shape, rate = 1 / a$rate),
  dzipois = \(n, a) ifelse(stats::runif(n) < a$zi, 0L, stats::rpois(n, a$lambda)),
  dzipois_logit = \(n, a) ifelse(stats::runif(n) < stats::plogis(a$logit_zi), 0L, stats::rpois(n, exp(a$log_lambda))),
  dzinb = \(n, a) ifelse(stats::runif(n) < a$zi, 0L, stats::rnbinom(n, size = a$size, prob = a$prob)),
  # sd ~ Exp(rate)，精準度是 1 / sd^2
  dpc_sd = \(n, a) stats::rexp(n, -log(a$alpha) / a$u),
  dpc_prec = \(n, a) 1 / stats::rexp(n, -log(a$alpha) / a$u)^2
)

# 一列一個向量或矩陣：回傳這一列左邊的所有元素（行優先）
sim_dists_row <- list(
  dmnorm = \(a) as.vector(a$mean + t(chol(as.matrix(a$cov))) %*% stats::rnorm(length(a$mean))),
  ddirch = \(a) {
    x <- stats::rgamma(length(a$alpha), a$alpha)
    x / sum(x)
  },
  dwish = \(a) as.vector(stats::rWishart(1, a$df, as.matrix(a$scale))[, , 1]),
  dinvwish = \(a) as.vector(solve(stats::rWishart(1, a$df, solve(as.matrix(a$scale)))[, , 1])),
  # 設限代碼：0 是 t <= c[1]，k 是 c[k] < t <= c[k + 1]
  dinterval = \(a) findInterval(a$t, a$c, left.open = TRUE),
  # 類別 1 到 K
  dcat = \(a) sample.int(length(a$prob), 1L, prob = as.numeric(a$prob)),
  dordlogit = \(a) 1L + sum(a$eta + stats::rlogis(1) > a$cut),
  dordprobit = \(a) 1L + sum(a$eta + stats::rnorm(1) > a$cut),
  dpcm = \(a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
  dtppcm = \(a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
  dcatlogit = \(a) sim_category(as.numeric(a$z))
)

sim_category <- function(z) sample.int(length(z), 1L, prob = exp(z - max(z)))

sim_elementwise <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "expit", "ilogit", "logit", "icloglog", "cloglog", "phi",
  "iprobit", "probit", "pow", "lgamma", "gamma", "abs", "pnorm", "tanh", "atanh", "step", "sign", "ifelse")

# 整組一次算得出來：只有逐元素的函數，索引沒有整軸或範圍
sim_vectorises <- function(e) {
  if (!is.call(e)) return(TRUE)
  if (identical(e[[1L]], as.name("["))) {
    return(all(vapply(as.list(e)[-(1:2)], \(i) !identical(i, quote(expr = )) && !(is.call(i) && identical(i[[1L]], as.name(":"))) && sim_vectorises(i), NA)))
  }
  is.name(e[[1L]]) && as.character(e[[1L]]) %in% sim_elementwise && all(vapply(as.list(e)[-1L], sim_vectorises, NA))
}

# x[a, b] 改成 x[cbind(a, b)]，才是逐元素而不是子矩陣
sim_by_element <- function(e) {
  if (!is.call(e)) return(e)
  args <- lapply(as.list(e)[-1L], sim_by_element)
  if (identical(e[[1L]], as.name("[")) && length(args) > 2L) return(call("[", args[[1L]], as.call(c(list(as.name("cbind")), args[-1L]))))
  as.call(c(list(e[[1L]]), args))
}

sim_plan <- function(ir) {
  row <- seq_len(ir_n_rows(ir))
  level <- ir_row_levels(ir, row)
  o <- order(level, ir$row_decl)
  key <- paste(level, ir$row_decl)[o]
  elems <- vector("list", length(row))
  for (d in ir$def) {
    e <- which(!is.na(d))
    parts <- split(e, d[e])
    elems[as.integer(names(parts))] <- parts
  }
  list(groups = unname(split(o, factor(key, unique(key)))), elems = elems, targets = unique(vapply(ir$decls, `[[`, "", "target")),
    whole = vapply(ir$decls, \(d) all(vapply(if (d$type == "determ") list(d$rhs) else as.list(d$rhs)[-1L], sim_vectorises, NA)), NA))
}

# 超出界線的重抽
sim_within <- function(draw, n, lower, upper, v) {
  x <- draw(seq_len(n))
  for (i in 1:10000) {
    out <- which(x < lower | x > upper)
    if (length(out) == 0L) return(x)
    x[out] <- draw(out)
  }
  stop(sprintf("simulate(): no draw of `%s` falls inside its bounds", v), call. = FALSE)
}

# 順著圖走一次。values 是各變數現在的值，given 是不抽也不重算的變數。
# draw：每個分布放什麼值。抽樣用 sim_draws，預測用 sim_means
sim_draws <- function(dist, v) {
  own <- registered[[dist]]
  if (!is.null(own)) return(list(run = own$rand, whole = TRUE))
  if (!is.null(sim_dists[[dist]])) return(list(run = sim_dists[[dist]], whole = TRUE))
  if (!is.null(sim_dists_row[[dist]])) return(list(run = \(n, a) sim_dists_row[[dist]](a), whole = FALSE))
  stop(sprintf("simulate() is not available for `%s`: there is no way to draw from its distribution.", v), call. = FALSE)
}

# keep：觀察到的變數，算出來的另外交回，別的式子讀到的還是資料裡的值。
# ordered：抽完後沿 axis 排序的變數，正好是限制在遞增集合上的先驗
sim_once <- function(ir, plan, values, given, funs_env = baseenv(), table = sim_draws, keep = character(), ordered = list()) {
  # 模型裡用到的使用者函數在模型所在的環境找
  funs <- ir_fun_env()
  parent.env(funs) <- funs_env
  env <- list2env(c(ir$inputs[setdiff(names(ir$inputs), names(values))], values), parent = funs)
  made <- list()
  for (rows in plan$groups) {
    k <- ir$row_decl[rows[1L]]
    d <- ir$decls[[k]]
    v <- d$target
    if (v %in% given && !v %in% keep) next
    at <- plan$elems[rows]
    put <- if (d$type != "determ") table(d$dist, v)
    whole <- plan$whole[k] && all(lengths(at) == 1L) && (is.null(put) || put$whole)
    grid <- as.data.frame(d$grid[rows - ir$gid0[k], , drop = FALSE])
    x <- made[[v]] %||% env[[v]]
    for (i in if (whole) list(seq_along(rows)) else as.list(seq_along(rows))) {
      index <- lapply(grid, `[`, i)
      value <- \(e) if (whole) as.vector(eval(sim_by_element(e), index, env)) else eval(e, index, env)
      cell <- unlist(at[i])
      x[cell] <- if (is.null(put)) rep_len(as.vector(value(d$rhs)), length(cell)) else {
        a <- lapply(ir_dist_args(d), value)
        limits <- lapply(as.list(d$rhs)[intersect(names(d$rhs), c("lower_", "upper_"))], value)
        n <- length(cell)
        draw <- \(j) put$run(length(j), if (put$whole) lapply(a, \(p) if (length(p) == n) p[j] else p) else a)
        if (length(limits) == 0L) draw(seq_len(n)) else if (!is.null(put$inside)) put$inside(n, a, limits$lower_ %||% -Inf, limits$upper_ %||% Inf) else
          sim_within(draw, n, rep_len(limits$lower_ %||% -Inf, n), rep_len(limits$upper_ %||% Inf, n), v)
      }
    }
    if (v %in% names(ordered)) x <- sim_sort(x, ordered[[v]]$axis)
    if (v %in% keep) made[[v]] <- x else assign(v, x, envir = env)
  }
  utils::modifyList(mget(union(names(values), plan$targets), envir = env), made)
}

# 先驗在 axis 這一軸上都相同（式子沒有讀那一軸的索引，也沒有固定的元素）：獨立抽再排序才是限制在遞增集合上的先驗
sim_can_sort <- function(ir, v, axis = NULL) {
  d <- Filter(\(d) d$target == v, ir$decls)
  if (length(d) != 1L || !is.null(ir$held[[v]]) || !is.call(d[[1L]]$lhs)) return(FALSE)
  at <- as.list(d[[1L]]$lhs)[-(1:2)]
  !any(all.vars(at[[axis %||% length(at)]]) %in% all.vars(d[[1L]]$rhs))
}

sim_sort <- function(x, axis = NULL) {
  dims <- dim(x) %||% length(x)
  axis <- axis %||% length(dims)
  at <- arrayInd(seq_along(x), dims)
  other <- lapply(setdiff(seq_along(dims), axis), \(k) at[, k])
  x[do.call(order, c(other, list(at[, axis])))] <- x[do.call(order, c(other, list(as.vector(x))))]
  x
}

#' Simulate data from a fit
#'
#' Draws new data sets from a fit of a graph. Variables that were integrated out are drawn again from their distribution, so
#' the data have new persons. All other variables keep their estimates. After a sampler every data set uses one draw of
#' them, so the data include the uncertainty of the parameters. The first line says which variables are drawn again.
#'
#' Elements that are missing in the data stay missing, and elements held by `fix()` keep their value. An observed variable with
#' `censor()` gets the limit when the new value is beyond it. An observed variable that reads another one reads its new value.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param nsim Number of data sets.
#' @param seed Seed for [set.seed()].
#' @param ... Not used.
#' @return A list of `nsim` data lists. Each one goes to [jaba_graph()] with the same model. The attribute `truth` has the
#'   values that produced it.
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' new <- simulate(f, nsim = 100, seed = 1)
#' refit <- lapply(new, \(d) fit(jaba_graph(model, d) |> integrate_out(theta), ecm()))
#' }
#' @exportS3Method stats::simulate
simulate.jaba_graph_fit <- function(object, nsim = 1, seed = NULL, ...) {
  if (...length() > 0L) stop("simulate(): only `nsim` and `seed` can be given", call. = FALSE)
  g <- graph_of(object)
  sim_check(object, "simulate()")
  if (!is.null(seed)) set.seed(seed)
  ir <- graph_ir(g)
  new <- graph_with(g, "integrate_out")
  observed <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  # 觀察變數缺了幾個值、又被別的節點讀到時也是未知，還是要整個重抽
  kept <- setdiff(graph_unknown(g), c(new, observed))
  sim_says(g, new, kept)
  plan <- sim_plan(ir)
  lapply(fit_values(object, nsim), \(at) {
    lost <- setdiff(kept, names(at))
    if (length(lost) > 0L) stop(sprintf("simulate(): the fit has no values of `%s`", lost[1L]), call. = FALSE)
    values <- ir$values
    for (v in kept) values[[v]][] <- as.numeric(at[[v]])
    now <- sim_once(ir, plan, values, kept, g$model$env %||% baseenv())
    data <- sim_fill(g, now, observed)
    # 用 fix() 固定的元素放回原來的值
    for (v in new) if (any(ir$observed[[v]])) now[[v]][ir$observed[[v]]] <- ir$values[[v]][ir$observed[[v]]]
    structure(data, truth = now[graph_unknown(g)])
  })
}

#' Simulate data from a model
#'
#' Draws data sets from a graph before any fit, for planning a study or checking a model. `at` gives the true values. An
#' unknown that is not in `at` is drawn from its prior, so every data set has new persons and new values.
#'
#' The graph needs the response in its data, because its length is the number of rows. The values are not used:
#' `y = rep(NA, n)` is enough. When only some are missing, these stay missing.
#'
#' @param object A graph from [jaba_graph()].
#' @param nsim Number of data sets.
#' @param seed Seed for [set.seed()].
#' @param at Named list of true values. One number is used for every element.
#' @param ... Not used.
#' @return A list of `nsim` data lists. Each one goes to [jaba_graph()] with the same model. The attribute `truth` has the
#'   values that produced it.
#' @examples
#' m <- jaba_model({
#'   b     ~ normal(0, 1, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> latent()
#'   y     ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
#' })
#' design <- list(N = 50, J = 3, person = rep(1:50, 3), item = rep(1:3, each = 50), y = rep(NA, 150))
#' d <- simulate(jaba_graph(m, design), nsim = 2, seed = 1, at = list(b = c(-1, 0, 1)))
#' str(d[[1]]$y)
#' attr(d[[1]], "truth")$b
#' @exportS3Method stats::simulate
simulate.jaba_graph <- function(object, nsim = 1, seed = NULL, at = list(), ...) {
  if (...length() > 0L) stop("simulate(): only `nsim`, `seed` and `at` can be given", call. = FALSE)
  ir <- graph_ir(object)
  observed <- unlist(lapply(Filter(\(x) isTRUE(x$observed), object$nodes), `[[`, "vars"), use.names = FALSE)
  unknown <- setdiff(graph_unknown(object), observed)
  if (!is.list(at) || length(at) > 0L && (is.null(names(at)) || any(!nzchar(names(at))))) {
    stop("simulate(): `at` must be a named list, like list(b = c(-1, 0, 1))", call. = FALSE)
  }
  bad <- setdiff(names(at), unknown)
  if (length(bad) > 0L) {
    stop(sprintf("simulate(): the model has no unknown `%s`. The unknowns are %s", bad[1L], paste0("`", unknown, "`", collapse = ", ")), call. = FALSE)
  }
  values <- ir$values
  for (v in names(at)) {
    n <- length(values[[v]])
    if (!is.numeric(at[[v]]) || anyNA(at[[v]]) || !length(at[[v]]) %in% c(1L, n)) {
      stop(sprintf("simulate(): `at$%s` must have 1 or %d numbers, without NA", v, n), call. = FALSE)
    }
    values[[v]][] <- as.numeric(at[[v]])
  }
  ordered <- object$cache$translated$ordered
  for (v in setdiff(names(ordered), names(at))) if (!sim_can_sort(ir, v, ordered[[v]]$axis)) {
    stop(sprintf("simulate(): the elements of `%s` have different priors or fixed values, and ordered() then has no simple way to draw them. Give their values in `at`", v), call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)
  plan <- sim_plan(ir)
  lapply(seq_len(nsim), \(i) {
    now <- sim_once(ir, plan, values, names(at), object$model$env %||% baseenv(), ordered = ordered)
    lost <- Filter(\(v) any(!is.finite(now[[v]])), c(unknown, observed))
    if (length(lost) > 0L) {
      stop(sprintf("simulate(): a draw of `%s` is not finite; its prior is too wide. Give values in `at`", lost[1L]), call. = FALSE)
    }
    data <- sim_fill(object, now, observed)
    structure(data, truth = now[unknown])
  })
}

# 抽出的反應放進資料。資料裡缺的留著缺，整個都缺的是還沒有資料。超出 censor() 界限的記成界限
sim_fill <- function(g, now, observed) {
  data <- g$data
  for (v in observed) {
    made <- now[[v]]
    limits <- graph_censor(g, v, length(made))
    if (!is.null(limits)) made <- pmin(pmax(made, limits$lower), limits$upper)
    keep <- !is.na(g$data[[v]])
    if (!any(keep)) keep[] <- TRUE
    data[[v]][keep] <- made[keep]
  }
  data
}

#' Values of a fit, for the packages of the engines
#'
#' @param f A fit.
#' @param n Number of sets of values.
#' @return A list of `n` named lists with the value of every variable that was not integrated out. After a maximum they are
#'   all the same, after a sampler they are `n` draws.
#' @keywords internal
#' @export
fit_values <- function(f, n = 1) UseMethod("fit_values")

#' @exportS3Method
fit_values.jaba_graph_fit <- function(f, n = 1) NextMethod()

#' @exportS3Method
fit_values.default <- function(f, n = 1) stop(sprintf("%s() does not give values for simulate() yet", method_of(f)$name), call. = FALSE)

# profiled：每人一個值的變數取最大時也不行
sim_check <- function(f, what, profiled = TRUE) {
  g <- graph_of(f)
  if (fit_maximises(f) && quantile_outcome(g)) {
    drop <- c("integrate_out", "profile_out")
    graph_stop(sprintf("%s after %s() is not available for asymmetric_laplace(): it is a working likelihood.", what, method_of(f)$name),
      sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% drop, g$actions))))
  }
  out <- graph_with(g, "condition_out")
  if (length(out) > 0L) {
    graph_stop(sprintf("`%s` was conditioned out, so %s is not available: its distribution was not estimated.", out[1L], what),
      refit_lines(g, method_of(f), "map", drop = c("condition_out", "profile_out")))
  }
  for (x in g$nodes) if (isTRUE(x$observed) && x$dist %in% c("loglik", "mixture")) {
    graph_stop(sprintf("%s is not available for `%s`: its rows are written with %s().", what, x$name, x$dist),
      more = "Register the density with register_distribution(), and use its name in the model.")
  }
  if (profiled && fit_maximises(f) && isTRUE(graph_overfit(g)$rule %in% c("unit", "discrete", "nothing"))) check_overfit(f, what)
}

# censor() 的界限，每個值一個。沒有設限時是 NULL
graph_censor <- function(g, v, n) {
  own <- g$nodes[[v]]$censor
  if (is.null(own)) return(NULL)
  at <- \(e, none) if (is.null(e)) rep(none, n) else rep_len(eval(e, g$data, g$model$env %||% baseenv()), n)
  list(lower = at(own$lower, -Inf), upper = at(own$upper, Inf))
}

sim_says <- function(g, new, kept) {
  cols <- graph_columns(g)
  read <- \(v) unique(unlist(cols[v]))
  unit <- if (length(new) > 0L) Reduce(intersect, Filter(length, cols[new])) else character()
  if (length(new) > 0L) {
    message(sprintf("New data: `%s` %s drawn again%s; the other variables keep their values from the fit.", paste(new, collapse = "`, `"),
      if (length(new) > 1L) "are" else "is", if (length(unit) == 1L) sprintf(", so every %s is new", unit) else ""))
  } else {
    message("New data for the same units: every variable keeps its values from the fit.")
  }
}
