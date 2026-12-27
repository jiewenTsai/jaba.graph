# fit() 的結果記得自己的圖和方法。讀結果的函數先查這張圖能不能給這種結果，能就交給引擎，不能就停下，
# 印出可以跑的那幾行。規則只看圖和索引欄，不看數字

graph_fit_result <- function(fit, g, method) {
  if (is.null(fit)) return(fit)
  attr(fit, "jaba_graph") <- g
  attr(fit, "jaba_method") <- method
  class(fit) <- c("jaba_graph_fit", class(fit))
  fit
}

#' Results of a fit of a graph
#'
#' A fit from [fit()] keeps its graph. These methods first check that the result means what its name says for this graph,
#' and then call the method of the engine. When it does not, they stop and print the lines you can run instead.
#'
#' @param object A fit from `fit(graph, method)`.
#' @param ... More fits, or arguments for the method of the engine.
#' @param k Penalty for each parameter.
#' @param parm,level As in [stats::confint()].
#' @return As the method of the engine.
#' @name graph_results
NULL

graph_of <- function(f) attr(f, "jaba_graph")
method_of <- function(f) attr(f, "jaba_method")
fit_maximises <- function(f) method_of(f)$name %in% c("ecm", "direct_max")

# 方法寫成使用者會打的程式。換一項時其他引數照抄
method_code <- function(method, ..., name = method$name) {
  call <- if (name == method$name) method$call
  args <- as.list(call)[-1L]
  new <- list(...)
  args[names(new)] <- new
  args <- Filter(Negate(is.null), args)
  if (identical(args$objective, "map") && is.null(new$objective)) args$objective <- NULL
  sprintf("%s(%s)", name, paste(names(args), vapply(args, deparse1, ""), sep = " = ", collapse = ", "))
}

# 重新擬合的寫法，每一行都先查過圖和方法合不合。從原本的動作拿掉 drop，補上忘了積掉的
refit_lines <- function(g, method, objective = "ml", drop = c("profile_out", "cut_from"), name = "ecm") {
  new <- if (method$name %in% c("ecm", "direct_max")) method$name else name
  base <- Filter(\(a) !a$do %in% drop, g$actions)
  start <- g
  start$actions <- list()
  start$cache <- list2env(mget(intersect("size", names(g$cache)), envir = g$cache), parent = emptyenv())
  start <- Reduce(\(h, a) graph_act(h, a$do, a$vars, a$from), base, start)
  removed <- graph_with(start, c("integrate_out", "condition_out"))
  open <- graph_undeclared(start, names(graph_treated(start)), removed)$node
  try_ <- function(v) {
    h <- start
    while (length(v) > 0L) {
      h <- graph_act(h, "integrate_out", v)
      v <- graph_undeclared(h)$node
    }
    for (o in unique(c(objective, "map"))) {
      ok <- tryCatch({
        suppressMessages(graph_check_fit(h, graph_method(new, o)))
        TRUE
      }, error = \(e) FALSE)
      if (ok) return(sprintf("fit(%s, %s)", graph_code(h$actions), method_code(method, objective = o, name = new)))
    }
  }
  sets <- if (length(removed) == 0L && length(open) > 0L) as.list(open) else list(open)
  unique(unlist(lapply(sets, try_)))
}

result_stop <- function(why, runs, wrap = "%s", more = character()) {
  if (length(runs) == 0L) graph_stop(why, more = c("No method gives this for this model.", more))
  graph_stop(why, sprintf(wrap, runs), more)
}

# 取最大的變數裡，讓 AIC 和標準誤不能用的（規格的第 1 到 3 條）
graph_overfit <- function(g) {
  treated <- graph_treated(g)
  removed <- names(treated)[treated %in% c("integrate_out", "condition_out")]
  cols <- graph_columns(g)
  maximised <- setdiff(graph_unknown(g), removed)
  discrete <- Filter(\(v) g$nodes[[v]]$dist %in% c(dsl_discrete, "ar1", "random_walk", "markov"), maximised)
  if (length(discrete) > 0L) return(list(rule = "discrete", vars = discrete))
  with_cols <- Filter(\(v) length(cols[[v]]) > 0L, maximised)
  if (length(removed) == 0L) {
    if (length(unique(lapply(cols[with_cols], sort))) > 1L) return(list(rule = "nothing", vars = with_cols, cols = cols[with_cols]))
    return(NULL)
  }
  unit <- graph_unit_of(g)
  held <- lapply(Filter(length, cols[removed]), unit)
  if (length(held) == 0L) return(NULL)
  bad <- Filter(\(v) any(vapply(held, \(h) all(h %in% unit(cols[[v]])), NA)), with_cols)
  if (length(bad) == 0L) return(NULL)
  same <- length(Reduce(intersect, held)) == 0L && any(vapply(held, setequal, NA, unit(cols[[bad[1L]]])))
  list(rule = if (same) "same" else "unit", vars = bad, cols = cols[bad], partner = if (same) names(held)[vapply(held, setequal, NA, unit(cols[[bad[1L]]]))][1L])
}

check_overfit <- function(f, what) {
  g <- graph_of(f)
  bad <- graph_overfit(g)
  if (is.null(bad)) return(invisible())
  likelihood <- !what %in% c("vcov()", "confint()")
  method <- method_of(f)
  wrap <- sub("()", "(%s)", what, fixed = TRUE)
  runs <- refit_lines(g, method, if (likelihood) "ml" else method$objective)
  v <- bad$vars[1L]
  if (bad$rule == "discrete") result_stop(sprintf("%s is not valid here: `%s` is discrete and was maximised.", what, v), runs, wrap)
  if (bad$rule == "same") {
    # 概似：改成 b 也取最大，兩個都是題目參數
    if (likelihood) {
      h <- g
      h$actions <- lapply(h$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, bad$partner))))
      h$actions <- Filter(\(a) length(a$vars) > 0L, h$actions)
      runs <- refit_lines(h, method)
    } else {
      runs <- sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions)))
    }
    result_stop(sprintf("%s cannot tell whether `%s` has enough data per value: `%s` has the same index and was integrated out.", what, v, bad$partner), runs, wrap)
  }
  if (bad$rule == "nothing") {
    each <- paste(sprintf("`%s` (index %s)", bad$vars, vapply(bad$cols, paste, "", collapse = ", ")), collapse = " and ")
    result_stop(sprintf("%s is not valid here: %s were both maximised.\n  Integrate out the variable that has one value per person. Run one of these:", what, each),
      runs, wrap, "If both are fixed group effects, write them as X %*% beta in the model.")
  }
  result_stop(sprintf("%s is not valid here: `%s` has one value for each %s and was maximised.", what, v, paste(bad$cols[[1L]], collapse = " and ")), runs, wrap)
}

# 有分位數迴歸的觀察變數
quantile_outcome <- function(g) {
  hit <- Filter(\(x) isTRUE(x$observed) && identical(x$dist, "asymmetric_laplace"), g$nodes)
  length(hit) > 0L
}

check_likelihood <- function(f, what, ml_only = FALSE) {
  g <- graph_of(f)
  method <- method_of(f)
  wrap <- sub("()", "(%s)", what, fixed = TRUE)
  if (quantile_outcome(g)) result_stop(sprintf("%s is not available for asymmetric_laplace(): it is a working likelihood.", what), NULL)
  cut <- Filter(\(a) a$do == "cut_from", g$actions)
  if (length(cut) > 0L) {
    result_stop(sprintf("%s is not the likelihood of the model here: `%s` was drawn without `%s`.\n  For the model without the cut:", what, cut[[1L]]$vars, cut[[1L]]$from), refit_lines(g, method), wrap)
  }
  if (!fit_maximises(f)) result_stop(sprintf("%s needs a maximum, and %s() does not give one.", what, method$name), refit_lines(g, method), wrap)
  check_overfit(f, what)
  if (ml_only && method$objective != "ml") {
    runs <- grep("objective = \"ml\"", refit_lines(g, method, "ml", drop = character()), value = TRUE, fixed = TRUE)
    result_stop(sprintf("%s needs the maximum of the likelihood; the fit is a posterior mode.", what), runs, wrap)
  }
  invisible(TRUE)
}

#' @rdname graph_results
#' @export
logLik.jaba_graph_fit <- function(object, ...) {
  check_likelihood(object, "logLik()")
  NextMethod()
}

#' @rdname graph_results
#' @export
AIC.jaba_graph_fit <- function(object, ..., k = 2) {
  check_information(object, ..., what = "AIC()")
  NextMethod()
}

#' @rdname graph_results
#' @export
BIC.jaba_graph_fit <- function(object, ...) {
  check_information(object, ..., what = "BIC()")
  NextMethod()
}

check_information <- function(object, ..., what) {
  fits <- Filter(\(f) inherits(f, "jaba_graph_fit"), list(object, ...))
  for (f in fits) check_likelihood(f, what)
  if (method_of(object)$objective == "map") message(sprintf("%s at the posterior mode: the log-likelihood does not include the priors.", what))
  for (f in fits[-1L]) check_comparison(object, f, what)
  for (f in fits) graph_note_maximised(graph_of(f), what)
}

#' @rdname graph_results
#' @export
anova.jaba_graph_fit <- function(object, ...) {
  fits <- Filter(\(f) inherits(f, "jaba_graph_fit"), list(object, ...))
  for (f in fits) check_likelihood(f, "anova()", ml_only = TRUE)
  for (f in fits[-1L]) check_comparison(object, f, "anova()")
  NextMethod()
}

#' @rdname graph_results
#' @export
vcov.jaba_graph_fit <- function(object, ...) {
  check_errors(object, "vcov()")
  NextMethod()
}

#' @rdname graph_results
#' @export
confint.jaba_graph_fit <- function(object, parm, level = 0.95, ...) {
  check_errors(object, "confint()")
  NextMethod()
}

check_errors <- function(f, what) {
  if (!fit_maximises(f)) return(invisible())
  if (quantile_outcome(graph_of(f))) {
    drop <- c("integrate_out", "profile_out")
    result_stop(sprintf("%s() has no standard errors for asymmetric_laplace(): the kink makes the curvature unusable.", method_of(f)$name),
      sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% drop, graph_of(f)$actions))), sub("()", "(%s)", what, fixed = TRUE))
  }
  check_overfit(f, what)
}

estfun.jaba_graph_fit <- function(x, ...) {
  check_likelihood(x, "estfun()", ml_only = TRUE)
  NextMethod()
}

bread.jaba_graph_fit <- function(x, ...) {
  check_likelihood(x, "bread()", ml_only = TRUE)
  NextMethod()
}

# 兩個擬合的目標和資料要相同，才能比 AIC 或做概似比檢定
check_comparison <- function(f0, f1, what) {
  g <- list(graph_of(f0), graph_of(f1))
  m <- list(method_of(f0), method_of(f1))
  if (m[[1L]]$objective != m[[2L]]$objective) {
    graph_stop(sprintf("One fit used objective = \"%s\" and the other \"%s\", so their %s cannot be compared.", m[[1L]]$objective, m[[2L]]$objective, sub("()", "", what, fixed = TRUE)),
      more = "Fit both with the same objective.")
  }
  seen <- lapply(g, \(h) Filter(\(x) isTRUE(x$observed), h$nodes))
  plain <- \(x) if (is.numeric(x) || is.logical(x)) as.numeric(x) else as.vector(x)
  y <- lapply(1:2, \(i) lapply(stats::setNames(nm = names(seen[[i]])), \(v) plain(graph_data(g[[i]])[[v]])))
  if (!identical(y[[1L]][order(names(y[[1L]]))], y[[2L]][order(names(y[[2L]]))])) {
    graph_stop("The two fits use different data, or the same rows in a different order.", more = "Fit both models to the same rows in the same order.")
  }
  treated <- lapply(g, graph_treated)
  by <- \(i, do) names(treated[[i]])[treated[[i]] == do]
  if (!setequal(by(1L, "condition_out"), by(2L, "condition_out"))) {
    v <- c(setdiff(by(1L, "condition_out"), by(2L, "condition_out")), setdiff(by(2L, "condition_out"), by(1L, "condition_out")))[1L]
    graph_stop(sprintf("The two fits have different targets: `%s` is conditioned out in only one of them.", v), more = "Treat it in the same way in both graphs.")
  }
  both <- intersect(graph_unknown(g[[1L]]), graph_unknown(g[[2L]]))
  for (v in both) if (xor(v %in% by(1L, "integrate_out"), v %in% by(2L, "integrate_out"))) {
    graph_stop(sprintf("`%s` was maximised in one fit and integrated out in the other, so their %s cannot be compared.", v, sub("()", "", what, fixed = TRUE)),
      more = "Treat it in the same way in both graphs.")
  }
  lap <- lapply(1:2, \(i) Filter(\(v) identical(graph_integrals(g[[i]], m[[i]]$integral)[[v]]$name, "laplace"), intersect(both, by(i, "integrate_out"))))
  if (!setequal(lap[[1L]], lap[[2L]])) {
    v <- c(setdiff(lap[[1L]], lap[[2L]]), setdiff(lap[[2L]], lap[[1L]]))[1L]
    graph_stop(sprintf("One fit used laplace() for `%s` and the other did not. The Laplace error changes %s.", v, sub("()", "", what, fixed = TRUE)), more = "Use the same integration method in both fits.")
  }
}
