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
  for (dir in c("down", "up")) {
    from <- if (dir == "down") ir$edges$from else ir$edges$to
    to <- if (dir == "down") ir$edges$to else ir$edges$from
    want <- split(to, factor(from, levels = seq_len(n)))
    expect_identical(ir_adjacency(ir, dir), want)
    rows <- c(5L, 1L, n, 5L)
    got <- jaba.graph:::ir_neighbours(ir, rows, dir, with_from = TRUE)
    expect_identical(got$to, unlist(want[rows], use.names = FALSE))
    expect_identical(got$from, rep(rows, lengths(want[rows])))
    expect_identical(jaba.graph:::ir_neighbours(ir, integer(), dir), integer())
  }
  expect_type(jaba.graph:::ir_neighbour_index(ir, "down")$to, "integer")
})

test_that("a graph is checked again only after it has changed", {
  ir <- graph_case()
  count <- 0
  local_mocked_bindings(ir_check_cycles = function(ir) count <<- count + 1, .package = "jaba.graph")
  ir_validate(ir, layer = FALSE)
  expect_equal(count, 0)
  bad <- ir
  bad$reads$elem[1] <- 2L
  expect_error(ir_validate(bad, layer = FALSE), "damaged")
  bad <- ir
  bad$edges <- list2DF(lapply(ir$edges, \(x) x[-1]))
  expect_error(ir_validate(bad, layer = FALSE), "damaged")
  # 內容相同的另一份物件
  same <- ir
  same$edges <- list2DF(list(from = ir$edges$from + 0L, to = ir$edges$to + 0L))
  ir_validate(same, layer = FALSE)
  expect_equal(count, 0)
  other <- ir
  other$row_obs[which(ir$row_stoch & !ir$row_obs)[1]] <- TRUE
  ir_validate(other, layer = FALSE)
  expect_equal(count, 1)
})
