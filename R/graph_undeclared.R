# 哪些未知數還沒說要怎麼處理（積掉、取最大、取條件）。只看結構和索引欄的名稱，不比個數、不代值。
# 規則（2026-12-27 定）：符合任何一項就列出來
#   1. 離散，或一個接一個的鏈，或有好幾個元素而且先驗的平均或標準差未知。寫在外面的 sr * r[rater] 也算
#   2. 什麼都還沒處理，而它用索引欄讀，例如 theta[person]、b[item]。X %*% beta 和 beta[1] 不算
#   3. 和已經積掉的變數屬於同一個人：含有所有積掉的變數共同的索引欄
# 現在只列清單。fit() 要用它來停下（階段 5）

# handled：已經處理的節點。預設是圖上寫的
graph_undeclared <- function(g, handled = graph_handled(g), integrated = intersect(handled, setdiff(handled, graph_with(g, "profile_out")))) {
  size <- graph_size(g)
  open <- setdiff(graph_unknown(g), handled)
  many <- function(v) prod(size[[v]]$dim) > 1
  cols <- graph_columns(g)
  outside <- graph_outer_scale(g, cols, handled)
  same <- graph_unit_of(g)
  unit <- if (length(integrated) > 0L) {
    held <- Filter(length, cols[integrated])
    if (length(held) > 0L) Reduce(intersect, lapply(held, same))
  }
  why <- lapply(stats::setNames(open, open), \(v) {
    x <- g$nodes[[v]]
    c(if (x$dist %in% dsl_discrete) "discrete", if (isTRUE(dsl_dists[[x$dist]]$out %in% c("series", "markov"))) "a chain",
      if (many(v) && length(intersect(graph_roots(g, x$rhs), graph_unknown(g))) > 0L) "its prior has unknown parameters",
      if (v %in% outside) "it is multiplied by an unknown scale",
      if (length(handled) == 0L && length(cols[[v]]) > 0L) sprintf("it is read by %s", paste(cols[[v]], collapse = ", ")),
      if (length(unit) > 0L && all(unit %in% same(cols[[v]]))) sprintf("it belongs to the same %s", paste(unit, collapse = ", ")))
  })
  why <- Filter(length, why)
  data.frame(node = names(why) %||% character(), index = vapply(names(why), \(v) paste(cols[[v]], collapse = ", "), "", USE.NAMES = FALSE),
    why = vapply(why, paste, "", collapse = "; ", USE.NAMES = FALSE))
}

graph_handled <- function(g) graph_with(g, c("integrate_out", "profile_out", "condition_out"))

# 還不知道的隨機節點：沒有全部觀察到。作答缺了幾個值、又沒有別的節點讀它時，那幾列只是拿掉，不算未知
graph_unknown <- function(g) {
  size <- graph_size(g)
  read <- unlist(lapply(g$nodes, \(x) vapply(x$reads, `[[`, "", "var")), use.names = FALSE)
  names(g$nodes)[vapply(g$nodes, \(x) x$op == "~" && size[[x$name]]$observed < prod(size[[x$name]]$dim) && (!x$observed || x$name %in% read), NA)]
}

# 式子讀到的隨機節點，經過算出來的節點也算
graph_roots <- function(g, e) {
  out <- character()
  seen <- character()
  walk <- function(e) for (r in graph_reads(e, names(g$nodes))) {
    if (r$var %in% seen) next
    seen <<- c(seen, r$var)
    x <- g$nodes[[r$var]]
    if (x$op == "~") out <<- c(out, r$var) else walk(x$rhs)
  }
  walk(e)
  out
}

# 每個節點用哪些索引欄讀。沒有索引、整個被別的節點讀時（rr <- sr * r，或 u 在 theta 的先驗裡），跟著那個節點的欄走。
# 只對應到那個節點的一軸時（theta 每人一個，alpha 每人每個屬性一個），只拿那一軸的欄
graph_columns <- function(g) {
  dims <- lapply(graph_size(g), `[[`, "dim")
  add <- function(old, new) {
    all <- c(old, new)
    all[!duplicated(paste(names(all), all))]
  }
  follow <- function(v, x) {
    if (prod(dims[[v]]) == 1) return(character())
    if (graph_same_size(g, v, x)) return(cols[[x]])
    axis <- which(dims[[x]] == prod(dims[[v]]))
    if (length(axis) != 1L) return(character())
    on <- cols[[x]][names(cols[[x]]) == axis]
    stats::setNames(on, rep("1", length(on)))
  }
  cols <- lapply(g$nodes, \(x) character())
  repeat {
    old <- cols
    for (x in g$nodes) for (r in x$reads) {
      cols[[r$var]] <- add(cols[[r$var]], if (length(r$index) > 0L) r$cols else follow(r$var, x$name))
    }
    if (identical(old, cols)) return(lapply(cols, \(x) unique(unname(x))))
  }
}

# 讀同一個變數同一軸的欄是同一種單位（theta[person] 和 theta[p2]）。回傳一個函數，把欄名換成那一組的第一個
graph_unit_of <- function(g) {
  sets <- list()
  for (v in names(g$nodes)) for (x in g$nodes) {
    for (r in x$reads) if (r$var == v) for (a in names(r$cols)) {
      key <- paste(v, a)
      sets[[key]] <- union(sets[[key]], r$cols[[a]])
    }
  }
  first <- character()
  for (s in Filter(\(s) length(s) > 1L, sets)) {
    to <- ifelse(s %in% names(first), first[s], s)
    first[s] <- to[1L]
    first[first %in% to] <- to[1L]
  }
  function(cols) unname(unique(ifelse(cols %in% names(first), first[cols], cols)))
}

# 和 vars 屬於同一個單位的變數
graph_same_unit <- function(g, vars) {
  cols <- lapply(graph_columns(g), graph_unit_of(g))
  held <- Filter(length, cols[vars])
  unit <- if (length(held) > 0L) Reduce(intersect, held)
  if (length(unit) == 0L) return(names(cols))
  names(Filter(\(x) all(unit %in% x), cols))
}

graph_same_size <- function(g, a, b) identical(prod(graph_size(g)[[a]]$dim), prod(graph_size(g)[[b]]$dim))

# 被未知的尺度乘的節點，寫在先驗外面也算：某一項是 v 乘上別的未知數，而別的未知數的索引欄都在 v 的裡面、比 v 少。
# 那一項不含已經處理的節點，乘數也沒有在別的地方乘已經處理的節點（a * (theta - b) 的 a 是 theta 的單位）
graph_outer_scale <- function(g, cols, handled) {
  unknown <- graph_unknown(g)
  terms <- unlist(lapply(g$nodes, \(x) graph_products(graph_unfold(g, x$rhs))), recursive = FALSE, use.names = FALSE)
  with_handled <- character()
  pairs <- list()
  for (factors in terms) {
    reads <- lapply(factors, \(f) Filter(\(r) r$var %in% unknown, graph_reads(f, names(g$nodes))))
    vars <- unique(unlist(lapply(reads, \(rs) vapply(rs, `[[`, "", "var"))))
    if (any(vars %in% handled)) {
      with_handled <- union(with_handled, vars)
      next
    }
    for (i in seq_along(factors)) for (v in reads[[i]]) {
      vc <- if (length(v$index) > 0L) v$cols else cols[[v$var]]
      if (length(vc) == 0L) next
      for (j in setdiff(seq_along(factors), i)) for (w in reads[[j]]) {
        wc <- if (length(w$index) > 0L) w$cols else cols[[w$var]]
        if (w$var != v$var && all(wc %in% vc) && length(wc) < length(vc)) pairs[[length(pairs) + 1L]] <- c(v$var, w$var)
      }
    }
  }
  pairs <- unique(Filter(\(p) !any(p %in% with_handled), pairs))
  v <- vapply(pairs, `[`, "", 1L)
  # by：每個變數的尺度是哪一個
  structure(unique(v), by = split(vapply(pairs, `[`, "", 2L), factor(v, unique(v))))
}

# 算出來的節點換成它的式子。帶索引讀的（rr[rater]）保留裡面節點的索引欄：把那個索引加到沒有索引的參考上
graph_unfold <- function(g, e, depth = 0L) {
  if (missing(e) || is.null(e) || depth > 20L) return(e)
  ref <- is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]])
  v <- if (is.name(e)) as.character(e) else if (ref) as.character(e[[2L]]) else ""
  if (v %in% names(g$nodes)) {
    x <- g$nodes[[v]]
    if (x$op == "~") return(e)
    inner <- graph_unfold(g, x$rhs, depth + 1L)
    if (!ref) return(inner)
    return(graph_index(g, inner, as.list(e)[-(1:2)], v))
  }
  if (is.call(e)) for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- graph_unfold(g, e[[i]], depth)
  e
}

graph_index <- function(g, e, index, of) {
  if (is.name(e) && as.character(e) %in% names(g$nodes)) {
    return(if (graph_same_size(g, as.character(e), of)) as.call(c(list(as.name("["), e), index)) else e)
  }
  if (is.call(e) && !identical(e[[1L]], as.name("["))) {
    for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- graph_index(g, e[[i]], index, of)
  }
  e
}

# 式子裡每一個乘積項的因子：加減展開，乘法分配進去，函數裡面另外算
graph_products <- function(e) {
  out <- list()
  expand <- function(e) {
    if (is.call(e) && is.name(e[[1L]])) {
      op <- as.character(e[[1L]])
      if (op == "(") return(expand(e[[2L]]))
      if (op %in% c("+", "-")) return(unlist(lapply(as.list(e)[-1L], expand), recursive = FALSE))
      if (op == "*" && length(e) == 3L) {
        a <- expand(e[[2L]])
        b <- expand(e[[3L]])
        return(unlist(lapply(a, \(x) lapply(b, \(y) c(x, y))), recursive = FALSE))
      }
      if (op == "/" && length(e) == 3L) return(lapply(expand(e[[2L]]), \(x) c(x, list(e[[3L]]))))
    }
    list(list(e))
  }
  walk <- function(e) {
    if (missing(e) || !is.call(e)) return()
    if (is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("(", "+", "-", "*", "/")) {
      terms <- expand(e)
      out <<- c(out, terms)
      for (t in terms) for (f in t) walk(f)
    } else {
      for (p in as.list(e)[-1L]) if (!missing(p)) walk(p)
    }
  }
  walk(e)
  out
}
