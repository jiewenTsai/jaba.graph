# 圖的結構：盤、每個因子讀到什麼、資料按哪一欄分組。只從敘述和索引欄得到，不展開成每一列的圖。
# 算過就留在 g$cache，圖改了就是新的 cache

# 盤：一個索引欄和它索引的軸。索引同一個變數同一軸的欄是同一個盤（兩個評分者 r[r1]、r[r2]）。
#   column：欄（式子也可以，例如 first[person]），plate：盤的名稱（盤裡第一個欄），size：軸的長度，nodes：用這一欄讀的節點
graph_plates <- function(g) {
  graph_keep(g, "plates", {
    size <- lapply(graph_size(g), `[[`, "dim")
    use <- unlist(lapply(g$nodes, \(x) lapply(x$reads, \(r) if (length(r$cols) > 0L) {
      data.frame(column = unname(r$cols), node = r$var, axis = as.integer(names(r$cols)))
    })), recursive = FALSE)
    use <- unique(do.call(rbind, Filter(Negate(is.null), use)))
    if (is.null(use)) return(data.frame(column = character(), plate = character(), size = integer(), nodes = character()))
    columns <- unique(use$column)
    axes <- paste(use$node, use$axis)
    # 欄和軸連起來的塊
    root <- graph_groups_of(length(columns) + length(unique(axes)), match(use$column, columns),
      length(columns) + match(axes, unique(axes)))[seq_along(columns)]
    data.frame(column = columns, plate = columns[match(root, root)],
      size = vapply(columns, \(k) {
        at <- which(use$column == k)[1L]
        as.integer(size[[use$node[at]]][use$axis[at]])
      }, 1L, USE.NAMES = FALSE),
      nodes = vapply(columns, \(k) paste(unique(use$node[use$column == k]), collapse = ", "), "", USE.NAMES = FALSE))
  })
}

# 每個因子（每個 ~）一筆。算出來的節點先換成它的式子，所以看得到真正讀的東西。
#   rows：幾筆，index：密度跟哪些索引欄有關，data：另外用到哪些資料，unknown：讀到哪些未知數
graph_factors <- function(g) {
  graph_keep(g, "factors", {
    size <- graph_size(g)
    unknown <- graph_unknown(g)
    stochastic <- Filter(\(x) x$op == "~", g$nodes)
    lapply(stochastic, \(x) {
      e <- graph_unfold(g, x$rhs)
      reads <- graph_reads(e, names(g$nodes))
      vars <- vapply(reads, `[[`, "", "var")
      index <- unique(unlist(lapply(reads, `[[`, "cols"), use.names = FALSE))
      # 索引裡的欄不算另外用到的資料
      free <- intersect(all.vars(graph_drop_index(e, names(g$nodes))), names(g$data))
      list(node = x$name, dist = x$dist, rows = prod(size[[x$name]]$dim), index = as.character(index),
        data = setdiff(free, names(g$nodes)), unknown = intersect(unique(vars), unknown))
    })
  })
}

# 拿掉索引，只留節點的名稱
graph_drop_index <- function(e, nodes) {
  if (!is.call(e)) return(e)
  if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% nodes) return(e[[2L]])
  as.call(lapply(as.list(e), \(p) if (missing(p)) quote(expr = ) else graph_drop_index(p, nodes)))
}

# 資料按一個索引欄排好：order 是列的順序，start 是每一組從第幾個開始（多一個，結尾）。
# 第 k 組的列是 order[start[k]:(start[k + 1] - 1)]，沒有資料的組 start 相同。原來的順序在組裡不變
graph_groups <- function(g, column) {
  graph_keep(g, paste("groups", column), {
    plates <- graph_plates(g)
    at <- match(column, plates$column)
    if (is.na(at)) stop(sprintf("jaba_graph: `%s` is not an index column of this model", column), call. = FALSE)
    value <- as.integer(eval(str2lang(column), graph_data(g), g$model$env))
    n <- plates$size[at]
    if (anyNA(value) || any(value < 1L | value > n)) {
      stop(sprintf("jaba_graph: `%s` must be whole numbers from 1 to %d", column, n), call. = FALSE)
    }
    list(order = order(value, method = "radix"), start = c(1L, 1L + cumsum(tabulate(value, n))))
  })
}

graph_keep <- function(g, name, value) {
  if (is.null(g$cache[[name]])) g$cache[[name]] <- value
  g$cache[[name]]
}

# 連通塊：每個點所在那一塊最小的編號
graph_groups_of <- function(n, from, to) {
  root <- seq_len(n)
  repeat {
    a <- root[from]
    b <- root[to]
    open <- a != b
    if (!any(open)) return(root)
    from <- from[open]
    to <- to[open]
    hi <- pmax(a, b)[open]
    lo <- pmin(a, b)[open]
    o <- order(hi, lo)
    first <- o[!duplicated(hi[o])]
    root[hi[first]] <- lo[first]
    while (!identical(up <- root[root], root)) root <- up
  }
}
