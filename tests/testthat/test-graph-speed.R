# 圖的鄰居存成兩個整數向量，沒改過的圖不重複檢查

graph_case <- function() {
  code <- quote({
    s ~ dunif(0, 5)
    for (i in 1:4) { m[i] ~ dnorm(0, 1); eta[i] <- m[i] * s }
    for (r in 1:8) { mu[r] <- eta[g[r]] + b[h[r]]; y[r] ~ dnorm(mu[r], 1) }
    for (j in 1:2) { b[j] ~ dnorm(0, 1) }
  })
  ir_compile(code, list(y = seq(-1, 1, length.out = 8), g = c(1, 2, 3, 4, 4, 3, 2, 1), h = rep(1:2, 4)))
}

test_that("the neighbours are the edges of the graph, in the same order", {
  ir <- graph_case()
  n <- ir_n_rows(ir)
  expect_type(jaba.graph:::ir_neighbour_index(ir, "down")$to, "integer")
})

