# condition_out() 的原點檢查。條件化的變數（theta）沒有分布，每個值都可以自己平移，尺度是 1。
# 題目參數一起平移、每一行都能由 theta 接住時，它們的原點沒有定住。方程式和解法見 R/graph_origin.R

# 回傳 list(loose = 跟著 v 動的節點，沒有就是定住了；line = 讀不懂的那一行)
#
# 改圖的時候別的變數還沒說要怎麼處理，先驗有未知參數的（評分者 r ~ normal(0, sr)）當成會積掉
graph_origin_free_of <- function(g, v) {
  size <- graph_size(g)
  open <- setdiff(graph_unknown(g), graph_handled(g))
  random <- Filter(\(u) prod(size[[u]]$dim) > 1 && length(intersect(graph_roots(g, g$nodes[[u]]$rhs), graph_unknown(g))) > 0L, open)
  o <- origin_of_graph(g, c(graph_with(g, "integrate_out"), random))
  if (length(o$unread) > 0L) return(list(line = o$unread[[1L]]))
  for (f in origin_free(o)) {
    m <- origin_describe(o, f)
    if (v %in% m$moves$node) return(list(loose = unique(c(setdiff(m$moves$node, v), m$latent))))
  }
  list()
}

# v 的元素分成塊，同一塊用同一個平移：兩個人各有一列，除了 v 以外讀到的都相同（同一題），平移就一定相同。
# 所以完整的資料只有一塊，不必一個人一個未知數。回傳每個元素在第幾塊
origin_blocks <- function(o, v, rows) {
  ir <- o$ir
  id <- origin_row_id(o, rows, v)
  from <- seq_along(rows)
  at <- rows
  link <- list()
  # 每一列讀到 v 的哪些元素，經過算出來的節點
  while (length(at) > 0L) {
    up <- ir_neighbours(ir, at, "up", with_from = TRUE)
    from <- rep(from, up$n)
    el <- match(up$to, ir$def[[v]])
    link <- c(link, list(cbind(from, el)[!is.na(el), , drop = FALSE]))
    on <- is.na(el) & !ir$row_stoch[up$to]
    from <- from[on]
    at <- up$to[on]
  }
  link <- do.call(rbind, link)
  n <- length(ir$def[[v]])
  root <- graph_groups_of(n + max(id), link[, 2L], n + id[link[, 1L]])[seq_len(n)]
  match(root, unique(root))
}

# 列的編號：除了 v 以外讀到的都相同的列，編號相同
origin_row_id <- function(o, rows, v) {
  ir <- o$ir
  number <- \(x) match(x, unique(x))
  known <- list()
  of_decl <- function(k) {
    name <- as.character(k)
    if (!is.null(known[[name]])) return(known[[name]])
    d <- ir$decls[[k]]
    use <- origin_used(o, k)
    cols <- lapply(use$refs, \(r) {
      if (r$var == v || r$bare) return(NULL)
      axes <- lapply(r$axes, \(a) if (is.list(a)) a$which else a %||% seq_len(d$n_rows))
      if (any(vapply(r$axes, \(a) is.null(a) || is.list(a), NA))) return(do.call(paste, axes))
      el <- ir_linear_index(axes, ir$vars[[r$var]]$dims)
      def <- ir$def[[r$var]]
      if (is.null(def)) return(if (ir$vars[[r$var]]$data) ir$inputs[[r$var]][el] else el)
      up <- def[el]
      if (anyNA(up) || any(ir$row_stoch[up])) return(el)
      out <- character(length(up))
      for (j in unique(ir$row_decl[up])) {
        w <- ir$row_decl[up] == j
        out[w] <- paste(j, of_decl(j)[up[w] - ir$gid0[j]])
      }
      out
    })
    cols <- c(Filter(Negate(is.null), cols), lapply(use$index, \(i) d$grid[, i]))
    out <- if (length(cols) == 0L) rep(1L, d$n_rows) else number(do.call(paste, cols))
    known[[name]] <<- out
    out
  }
  out <- character(length(rows))
  for (k in unique(ir$row_decl[rows])) {
    w <- ir$row_decl[rows] == k
    out[w] <- paste(k, of_decl(k)[rows[w] - ir$gid0[k]])
  }
  number(out)
}

# 一個宣告的式子真的用到的參考和列編號。索引已經算好的，裡面的參考（theta[person[n]] 的 person[n]）不算
origin_used <- function(o, k) {
  d <- o$ir$decls[[k]]
  code <- origin_code(o, k)
  refs <- attr(code, "refs")
  at <- integer()
  index <- character()
  walk <- function(e) {
    if (is.name(e)) index <<- union(index, intersect(as.character(e), d$index_names))
    if (!is.call(e)) return()
    if (!identical(e[[1L]], as.name(".ref"))) {
      for (x in as.list(e)[-1L]) if (!identical(x, quote(expr = ))) walk(x)
      return()
    }
    at <<- union(at, e[[2L]])
    for (a in seq_along(refs[[e[[2L]]]]$axes)) {
      x <- e[[a + 2L]]
      if (is.null(refs[[e[[2L]]]]$axes[[a]]) && !identical(x, quote(expr = ))) walk(x)
    }
  }
  for (e in code) walk(e)
  list(refs = refs[at], index = index)
}

# v 的元素在式子裡是它那一塊的符號
origin_block_of <- function(o, v, el) {
  block <- o$block[[v]][el]
  if (any(block != block[1L])) origin_split(block)
  o$touched <- TRUE
  i <- origin_symbol(o, sprintf("%s in block %d", v, block[1L]), "par")
  o$place[[as.character(i)]] <- list(v = v, el = block[1L])
  origin_one(o, i)
}

# 一塊用一個符號，只在 v 前面是固定的數字、而且不是 0 時才對（condition_out() 也只收這種）
origin_check_conditioned <- function(o, eqs) {
  own <- names(Filter(\(p) p$v %in% o$conditioned, o$place))
  if (isTRUE(o$touched) && !any(own %in% unlist(lapply(eqs, names)))) origin_unread("`%s` is multiplied by 0", o$conditioned[1L])
  for (g in eqs) {
    slope <- g[intersect(names(g), own)]
    if (any(as.integer(own) %in% origin_ids(o, unlist(lapply(g, names)))) || !all(vapply(slope, \(p) identical(names(p), "1"), NA))) {
      origin_unread("the coefficient of `%s` is not a fixed number", o$conditioned[1L])
    }
  }
}
