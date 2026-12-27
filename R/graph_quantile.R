# 分位數迴歸加上潛在變數，分位數不是 .5 時：
#   能力另外由別的作答測量，它在分位數那一行的斜率有偏誤，停下
#   例外：那一行另有一個只有它讀的每人變數，直接加進平均，前面是固定的數字，標準差要估，
#         而且能力的係數所有題目共用一個。這時照跑，印警告
#   個人變數前面是每題要估的係數時也停下
# 分位數相同的好幾行當成同一行

graph_check_quantile <- function(g) {
  graph_note_loglik(g)
  lines <- Filter(\(x) isTRUE(x$observed) && identical(x$dist, "asymmetric_laplace"), g$nodes)
  if (length(lines) == 0L) return(invisible())
  p <- vapply(lines, \(x) graph_number(g, x$args$p), 1)
  for (q in unique(p[is.na(p) | p != .5])) graph_check_quantile_at(g, names(lines)[p %in% q], q)
}

# 每列的機率是使用者自己寫的：說出沒有檢查什麼
graph_note_loglik <- function(g) {
  for (x in Filter(\(x) isTRUE(x$observed) && identical(x$dist, "loglik"), g$nodes)) {
    y <- (x$vars %||% x$name)[1L]
    held <- Filter(\(v) length(graph_columns(g)[[v]]) > 0L && !g$nodes[[v]]$dist %in% dsl_discrete, graph_with(g, c("integrate_out", "condition_out")))
    warning(sprintf("Each row probability of `%s` is written by hand with loglik(). It was not checked.", y),
      if (length(intersect(graph_roots(g, x$rhs), held)) > 0L) "\n  If it is an asymmetric Laplace density, the slopes can be biased, and this was not checked.", call. = FALSE)
  }
}

# 式子的值。含未知數，或每列不同時是 NA
graph_number <- function(g, e) {
  if (is.null(e) || length(graph_roots(g, e)) > 0L) return(NA_real_)
  v <- tryCatch(unique(as.numeric(eval(graph_unfold(g, e), graph_data(g), g$model$env))), error = \(e) NA_real_)
  if (length(v) == 1L) v else NA_real_
}

graph_check_quantile_at <- function(g, lines, p) {
  cols <- graph_columns(g)
  unknown <- graph_unknown(g)
  # 每人（每組）一個值的連續變數：有自己的分布、用索引欄讀。題目參數也有索引欄，所以只看積掉的，都沒積掉時全部看
  held <- graph_with(g, c("integrate_out", "condition_out"))
  latent <- Filter(\(v) length(cols[[v]]) > 0L && !g$nodes[[v]]$dist %in% dsl_discrete && (length(held) == 0L || v %in% held), unknown)
  terms <- unlist(lapply(lines, \(y) graph_products(graph_unfold(g, g$nodes[[y]]$args$mu))), recursive = FALSE, use.names = FALSE)
  reads <- lapply(terms, \(f) lapply(f, \(e) unique(graph_roots(g, e))))
  here <- intersect(unique(unlist(reads)), latent)
  # 隨機截距的分布讀到能力，也算這一行讀到能力
  above <- lapply(stats::setNames(nm = here), \(v) intersect(graph_all_roots(g, v), latent))
  others <- Filter(\(x) x$op == "~" && isTRUE(x$observed) && !x$name %in% lines, g$nodes)
  elsewhere <- unique(unlist(lapply(others, \(x) graph_roots(g, x$rhs))))
  elsewhere <- intersect(unique(c(elsewhere, unlist(lapply(elsewhere, \(v) graph_all_roots(g, v))))), latent)
  ability <- intersect(unique(c(here, unlist(above))), elsewhere)
  own <- setdiff(here, elsewhere)
  y <- lines[1L]
  at <- if (is.na(p)) "a quantile other than 0.5" else sprintf("quantile %s", format(p))
  other_way <- "Change the quantile in asymmetric_laplace() to 0.5, or model the mean of `%s`."
  # 每一項裡，v 以外的因子
  beside <- function(v) {
    k <- which(vapply(reads, \(r) v %in% unlist(r), NA))
    lapply(k, \(i) terms[[i]][!vapply(reads[[i]], \(r) v %in% r, NA)])
  }
  indexed <- \(fs) any(vapply(unlist(fs, recursive = FALSE), \(e) any(vapply(graph_roots(g, e), \(w) length(cols[[w]]) > 0L, NA)), NA))
  unit_of <- graph_unit_of(g)
  same_unit <- \(v, a) length(cols[[v]]) > 0L && all(unit_of(cols[[a]]) %in% unit_of(cols[[v]]))
  # 沒有積掉任何變數時，每題的係數看起來也像每人的變數。乘在能力前面的是斜率，不是個人變數
  slope <- \(v) length(ability) > 0L && !any(vapply(ability, \(a) same_unit(v, a), NA))
  loaded <- Filter(\(v) !slope(v) && indexed(beside(v)), own)
  if (length(loaded) > 1L) {
    # 兩個互乘的，標準差要估的那一個是個人變數
    free <- Filter(\(v) length(graph_scale_of(g, v)) > 0L, loaded)
    if (length(free) != 1L) {
      graph_stop(sprintf("`%s` has a product of `%s` and `%s` at %s: their size and their ratios are biased.", y, loaded[1L], loaded[2L], at),
        more = "Change the quantile to 0.5, or put a fixed number in front of the variable that has one value per person and estimate its SD.")
    }
    loaded <- free
  }
  for (v in loaded) {
    graph_stop(sprintf("The coefficients of `%s` in `%s` are biased at %s: their size and their ratios are wrong.", v, y, at),
      more = sprintf("Change the quantile to 0.5, or put a fixed number in front of `%s` and estimate its SD.", v))
  }
  if (length(ability) > 0L) {
    # 能力是有個人變數同一個單位的那一個，沒有時是第一個
    near <- lapply(stats::setNames(nm = ability), \(a) Filter(\(v) same_unit(v, a), own))
    a <- ability[order(lengths(near) == 0L)[1L]]
    own <- unique(unlist(near, use.names = FALSE))
    if (length(own) == 0L) {
      graph_stop(sprintf("The slope of `%s` in `%s` is biased at %s, because `%s` is measured by other outcomes.", a, y, at, a), more = sprintf(other_way, y))
    }
    plain <- \(v) all(vapply(unlist(beside(v), recursive = FALSE), \(e) !is.na(graph_number(g, e)), NA))
    takes_up <- Filter(\(v) plain(v) && length(setdiff(graph_scale_of(g, v), character())) > 0L, own)
    if (length(takes_up) == 0L) {
      z <- own[1L]
      graph_stop(sprintf("The slope of `%s` in `%s` is biased at %s, because the person effect `%s` does not take up the misfit.", a, y, at, z),
        more = sprintf("Add `%s` to the location with a fixed number in front and estimate its SD, or change the quantile to 0.5.", z))
    }
    if (any(vapply(ability, \(v) indexed(beside(v)), NA))) {
      graph_stop(sprintf("The slopes of `%s` in `%s` differ too much between items at %s.", a, y, at),
        more = sprintf("Change the quantile to 0.5, use one slope for all items, or model the mean of `%s`.", y))
    }
    own <- takes_up
  }
  if (length(own) > 0L) {
    warning(sprintf(paste0("`%s` is modelled at %s with the person effect `%s`.\n  The SD of `%s` can be too large, most of all with few rows of `%s` per person.\n",
      "  If the spread of `%s` changes with a predictor, its slope is pulled toward the slope of the mean.\n",
      "  With one row per person, slopes at different quantiles come out nearly the same, even when they differ."), y, at, own[1L], own[1L], y, y), call. = FALSE)
  }
}

# 一個變數的分布往上讀到的所有隨機節點
graph_all_roots <- function(g, v) {
  seen <- character()
  walk <- function(v) for (w in graph_roots(g, g$nodes[[v]]$rhs)) if (!w %in% seen) {
    seen <<- c(seen, w)
    walk(w)
  }
  walk(v)
  seen
}
