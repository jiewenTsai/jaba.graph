# 預測：把擬合寫成幾組「所有變數的值」加上權重，在每一組下順著圖算平均，再加權。
# ecm() 的一組是一個積分節點，權重每個人不同；抽樣的一組是一次抽樣，權重相同

# 每個分布的平均：n 個，參數是已經求值的清單
mean_dists <- list(
  dnorm = \(n, a) a$mean, dlnorm = \(n, a) exp(a$meanlog + a$sdlog^2 / 2), dbern = \(n, a) a$prob,
  dbern_3pl = \(n, a) a$g + (1 - a$g) * stats::plogis(a$eta), dbin = \(n, a) a$size * a$prob, dpois = \(n, a) a$lambda,
  dexp = \(n, a) 1 / a$rate, dgamma = \(n, a) a$shape * a$scale, dbeta = \(n, a) a$shape1 / (a$shape1 + a$shape2),
  dunif = \(n, a) (a$min + a$max) / 2, dlogis = \(n, a) a$location, dt = \(n, a) ifelse(a$df > 1, a$mu, NaN),
  dweib = \(n, a) a$scale * gamma(1 + 1 / a$shape), dnegbin = \(n, a) a$size * (1 - a$prob) / a$prob, dnegbin_log = \(n, a) exp(a$log_mu),
  dald = \(n, a) a$mu + a$sigma * ((1 - a$tau) / a$tau - a$tau / (1 - a$tau)),
  dinvgamma = \(n, a) ifelse(a$shape > 1, 1 / (a$rate * (a$shape - 1)), Inf), dzipois = \(n, a) (1 - a$zi) * a$lambda,
  dzipois_logit = \(n, a) stats::plogis(-a$logit_zi) * exp(a$log_lambda), dzinb = \(n, a) (1 - a$zi) * a$size * (1 - a$prob) / a$prob
)

# 類別 1 到 K：每一類的機率
mean_dists_row <- list(
  dcat = \(a) as.numeric(a$prob) / sum(a$prob),
  dordlogit = \(a) diff(c(0, stats::plogis(a$cut - a$eta), 1)),
  dordprobit = \(a) diff(c(0, stats::pnorm(a$cut - a$eta), 1)),
  dpcm = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut)))),
  dtppcm = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut)))),
  dcatlogit = \(a) mean_softmax(as.numeric(a$z))
)

mean_softmax <- function(z) exp(z - max(z)) / sum(exp(z - max(z)))

sim_means <- function(dist, v) {
  if (!is.null(mean_dists[[dist]])) return(list(run = \(n, a) rep_len(mean_dists[[dist]](n, a), n), whole = TRUE))
  if (!is.null(mean_dists_row[[dist]])) return(list(run = \(n, a) sum(seq_along(p <- mean_dists_row[[dist]](a)) * p), whole = FALSE))
  if (dist == "dmnorm") return(list(run = \(n, a) as.vector(a$mean), whole = FALSE))
  stop(sprintf("predict() is not available for `%s`: the mean of its distribution is not known.", v), call. = FALSE)
}

#' Predictions of a fit
#'
#' `type = "response"` gives the expected value of every answer, averaged over the posterior of each person. The name of a
#' variable gives its posterior mean and SD: `predict(f, type = "theta")` are the scores of the persons.
#'
#' After [fit()] with a maximum the parameters are held at their estimates, so `sd` does not include their uncertainty. After
#' a sampler it does. A variable that was maximised has no SD. For an ordered or unordered answer the expected value is the
#' mean of the category numbers. An answer that is missing in the data also gets a prediction.
#'
#' `newdata` holds the columns that the model reads, for the persons and items of the fit. For new persons use [simulate()].
#'
#' @param object A fit from `fit(graph, method)`.
#' @param newdata Named list or data frame with new rows, or `NULL` for the rows of the data.
#' @param type `"response"`, or the name of a variable of the model.
#' @param ... Not used.
#' @return For `"response"` a vector, or a named list of them when the model has several observed variables. For a variable a
#'   data frame with one row per value: `mean` and `sd`, or the probability of each class when it is a class (`p1`, `p2`, ...).
#' @examples
#' \dontrun{
#' f <- fit(g |> integrate_out(theta), ecm())
#' predict(f, type = "theta")
#' predict(f, newdata = list(person = c(1, 1), item = c(3, 4)))
#' }
#' @export
predict.jaba_graph_fit <- function(object, newdata = NULL, type = "response", ...) {
  if (...length() > 0L) stop("predict(): only `newdata` and `type` can be given", call. = FALSE)
  g <- graph_of(object)
  sim_check(object, "predict()", profiled = type != "response" || !is.null(newdata))
  known <- names(g$nodes)
  if (!is.character(type) || length(type) != 1L || !type %in% c("response", known)) {
    stop(sprintf("predict(): `type` must be \"response\" or a variable of the model: %s", paste(known, collapse = ", ")), call. = FALSE)
  }
  if (type != "response" && isTRUE(g$nodes[[type]]$observed)) stop(sprintf("predict(): `%s` is observed; use type = \"response\"", type), call. = FALSE)
  worlds <- fit_worlds(object)
  if (!is.null(newdata)) g <- predict_graph(g, newdata)
  ir <- graph_ir(g)
  plan <- sim_plan(ir)
  given <- intersect(graph_unknown(graph_of(object)), names(g$nodes))
  out <- if (type == "response") unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE) else type
  lost <- setdiff(given, names(worlds$values(1L)))
  if (length(lost) > 0L) stop(sprintf("predict(): the fit has no values of `%s`", lost[1L]), call. = FALSE)
  # 值直接從擬合來，不用順著圖算
  direct <- type %in% given
  table <- if (type == "response") sim_means else \(dist, v) list(run = \(n, a) rep(NA_real_, n), whole = FALSE)
  at <- \(s) {
    now <- worlds$values(s)
    if (direct) return(now[out])
    values <- ir$values
    for (v in given) values[[v]][] <- as.numeric(now[[v]])
    sim_once(ir, plan, values, given, g$model$env %||% baseenv(), table)[out]
  }
  first <- at(1L)
  if (direct && g$nodes[[type]]$dist %in% c("categorical", "categorical_logit", "markov")) return(predict_classes(g, type, worlds))
  weight <- lapply(stats::setNames(nm = out), \(v) predict_weight(ir, v, worlds))
  total <- square <- lapply(first, \(x) x * 0)
  for (s in seq_len(worlds$n)) {
    now <- if (s == 1L) first else at(s)
    for (v in out) {
      w <- if (is.matrix(weight[[v]])) weight[[v]][, s] else weight[[v]][s]
      total[[v]] <- total[[v]] + w * now[[v]]
      square[[v]] <- square[[v]] + w * now[[v]]^2
    }
  }
  if (type == "response") return(if (length(out) == 1L) as.vector(total[[1L]]) else lapply(total, as.vector))
  m <- total[[1L]]
  sd <- sqrt(pmax(square[[1L]] - m^2, 0))
  moves <- if (fit_maximises(object)) any(c(type, graph_all_roots(g, type)) %in% graph_with(g, "integrate_out")) && !is.null(dim(weight[[1L]])) else TRUE
  data.frame(mean = as.vector(m), sd = if (moves) as.vector(sd) else NA_real_, row.names = predict_names(ir, type, length(m)))
}

# 類別變數的平均沒有意義，給每一類的機率
predict_classes <- function(g, v, worlds) {
  first <- worlds$values(1L)[[v]]
  weight <- predict_weight(graph_ir(g), v, worlds)
  sets <- lapply(seq_len(worlds$n), \(s) as.vector(worlds$values(s)[[v]]))
  p <- matrix(0, length(first), max(unlist(sets)))
  for (s in seq_len(worlds$n)) {
    at <- cbind(seq_along(first), sets[[s]])
    p[at] <- p[at] + if (is.matrix(weight)) weight[, s] else weight[s]
  }
  colnames(p) <- paste0("p", seq_len(ncol(p)))
  data.frame(p, row.names = predict_names(graph_ir(g), v, length(first)))
}

predict_names <- function(ir, v, n) {
  d <- ir$vars[[v]]$dims
  if (n == 1L) return(v)
  sprintf("%s[%s]", v, if (length(d) > 1L) apply(arrayInd(seq_len(n), d), 1L, paste, collapse = ", ") else seq_len(n))
}

# 每個值用哪一個人的權重。抽樣時大家相同。ecm() 時從圖讀：每一列往上讀到的積掉的元素屬於哪一個人。
# worlds$unit：每個積掉的變數，每個元素是權重的第幾列
predict_weight <- function(ir, v, worlds) {
  if (is.null(worlds$weight)) return(rep(1 / worlds$n, worlds$n))
  at <- fit_who(ir, v, worlds)
  out <- worlds$weight[at, , drop = FALSE]
  # 和積掉的變數無關：每一組都相同
  out[is.na(at), ] <- 0
  out[is.na(at), 1L] <- 1
  out
}

# 變數 v 的每個元素屬於權重的第幾列。和積掉的變數無關時是 NA
fit_who <- function(ir, v, worlds) {
  who <- rep(NA_integer_, ir_n_rows(ir))
  for (u in names(worlds$unit)) who[ir$def[[u]]] <- worlds$unit[[u]]
  own <- ir$def[[v]]
  open <- !ir$row_stoch
  open[own] <- is.na(who[own])
  link <- ir$edges[open[ir$edges$to], ]
  repeat {
    go <- !is.na(who[link$from]) & is.na(who[link$to])
    if (!any(go)) break
    who[link$to[go]] <- who[link$from[go]]
  }
  both <- !is.na(who[link$from]) & who[link$from] != who[link$to]
  if (any(both)) {
    # 只在意 v 自己和它上游的列
    up <- c(own, ir_ancestors(ir, own))
    if (any(link$to[both] %in% up)) stop(sprintf("predict(): a value of `%s` depends on several units that were integrated out one by one. Use gibbs()", v), call. = FALSE)
  }
  who[own]
}

# 節點 v 的第幾軸用索引欄 col 讀。沒有直接用它讀時是 integer(0)
graph_axis <- function(g, v, col) {
  hit <- unlist(lapply(g$nodes, \(x) lapply(Filter(\(r) r$var == v, x$reads), \(r) as.integer(names(r$cols)[r$cols == col]))), use.names = FALSE)
  unique(hit)
}

# 換上新的列。大小（N、J）和人、題的編號照原來的
predict_graph <- function(g, newdata) {
  if (!is.list(newdata) || is.null(names(newdata))) stop("predict(): `newdata` must be a data frame or a list with names", call. = FALSE)
  seen <- unlist(lapply(Filter(\(x) isTRUE(x$observed), g$nodes), `[[`, "vars"), use.names = FALSE)
  n <- unique(lengths(g$data[seen]))
  if (length(n) != 1L || any(vapply(g$data[seen], \(y) length(dim(y)) > 1L, NA))) {
    stop("predict(): `newdata` needs a model in which all observed variables have the same rows", call. = FALSE)
  }
  reads <- unique(unlist(lapply(g$nodes, \(x) c(all.vars(x$rhs), all.vars(x$lhs)))))
  by_row <- setdiff(intersect(names(Filter(\(x) NROW(x) == n, g$data)), reads), seen)
  # 每人一個值的欄（長度剛好等於列數）分不出來時，看有沒有拿來當索引或和觀察的那一行一起用
  lost <- setdiff(by_row, names(newdata))
  if (length(lost) > 0L) stop(sprintf("predict(): `newdata` has no column `%s`, which the model reads for every row", lost[1L]), call. = FALSE)
  m <- unique(vapply(newdata[by_row], NROW, 1L))
  if (length(m) != 1L) stop("predict(): the columns of `newdata` must have the same number of rows", call. = FALSE)
  data <- g$data
  index <- unique(unlist(lapply(g$nodes, \(x) lapply(x$reads, `[[`, "cols")), use.names = FALSE))
  for (v in by_row) {
    if (v %in% index) {
      new <- setdiff(unique(as.vector(newdata[[v]])), unique(as.vector(g$data[[v]])))
      if (length(new) > 0L) {
        if (any(seen %in% names(newdata)) && any(!is.na(unlist(newdata[intersect(seen, names(newdata))])))) {
          graph_stop(sprintf("`newdata` has answers of new units (%s = %s), and predict() would ignore them.", v, new[1L]),
            more = sprintf("Fit the model to data that include %s %s.", v, new[1L]))
        }
        graph_stop(sprintf("`newdata` has %s = %s, which is not in the fit.", v, new[1L]), more = "For new units use simulate().")
      }
    }
    data[[v]] <- newdata[[v]]
  }
  # 作答不會用到，只是要有合法的值才能建圖
  for (y in seen) data[[y]] <- rep_len(g$data[[y]][!is.na(g$data[[y]])], m)
  out <- jaba_graph(g$model, data, g$coords)
  out$actions <- g$actions
  out
}

#' @rdname fit_values
#' @details `fit_worlds()` gives the fit as sets of values of all variables: a list with `n`, the function `values(s)` for
#'   set `s`, and `weight`, a matrix with one row per person and one column per set, or `NULL` when all sets have the same
#'   weight for everybody. `unit` is a named list: for every variable that was integrated out, the row of `weight` that each of
#'   its elements uses.
#' @export
fit_worlds <- function(f) UseMethod("fit_worlds")

#' @exportS3Method
fit_worlds.jaba_graph_fit <- function(f) NextMethod()

#' @exportS3Method
fit_worlds.default <- function(f) stop(sprintf("predict() is not available for %s() yet", method_of(f)$name), call. = FALSE)
