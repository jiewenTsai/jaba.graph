# 圖的結構：盤、每個因子讀到什麼、資料按哪一欄分組。只從敘述和索引欄得到，不展開成每一列的圖。
# 算過就留在 g$cache，圖改了就是新的 cache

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
