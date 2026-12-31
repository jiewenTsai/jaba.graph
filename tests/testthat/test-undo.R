# undo(): takes back an action or |> latent()

test_that("undo() makes a variable a plain unknown again", {
  d <- list(y = c(1, 0, 1, 1), person = c(1, 1, 2, 2), item = c(1, 2, 1, 2), N = 2, J = 2)
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g <- jaba_graph(m, d)
  expect_equal(graph_with(g, "integrate_out"), "theta")
  open <- undo(g, theta)
  expect_length(graph_with(open, "integrate_out"), 0)
  expect_equal(graph_with(g, "integrate_out"), "theta")  # the graph that was given stays as it was
  expect_equal(graph_with(integrate_out(open, theta), "integrate_out"), "theta")
  both <- integrate_out(open, theta, b)
  expect_equal(graph_with(undo(both, b), "integrate_out"), "theta")
  expect_error(undo(open, theta), "nothing was done with `theta`")
})
