# Extracted pure-IR helpers (zero RTMB / torch dependency)

scc_topo <- function(n, from, to) {
  adj <- split(to, factor(from, levels = seq_len(n)))
  index <- integer(n)
  low <- integer(n)
  on_stack <- logical(n)
  stack <- integer(0)
  counter <- 0L
  comps <- list()
  strong <- function(v) {
    counter <<- counter + 1L
    index[v] <<- counter
    low[v] <<- counter
    stack <<- c(stack, v)
    on_stack[v] <<- TRUE
    for (w in adj[[v]]) {
      if (index[w] == 0L) {
        strong(w)
        low[v] <<- min(low[v], low[w])
      } else if (on_stack[w]) {
        low[v] <<- min(low[v], index[w])
      }
    }
    if (low[v] == index[v]) {
      comp <- integer(0)
      repeat {
        w <- stack[length(stack)]
        stack <<- stack[-length(stack)]
        on_stack[w] <<- FALSE
        comp <- c(comp, w)
        if (w == v) break
      }
      comps[[length(comps) + 1]] <<- comp
    }
  }
  for (v in seq_len(n)) if (index[v] == 0L) strong(v)
  rev(comps)
}

index_col <- function(d, ix) match(ix, colnames(d$grid))

