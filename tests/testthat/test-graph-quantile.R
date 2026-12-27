# 能力 theta 由作答 y 測量，反應時間 t 用分位數迴歸
qd <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120), t = seq(-1, 1, length.out = 120), x = rep(1:3, 40)), as.list(expand.grid(person = 1:30, item = 1:4)))
q_says <- function(model, ...) {
  g <- integrate_out(jaba_graph(model, qd), ...)
  out <- "runs"
  tryCatch(withCallingHandlers(suppressMessages(graph_check_quantile(g)), warning = \(w) {
    out <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  }), error = \(e) out <<- conditionMessage(e))
  out
}
irt <- quote({
  b ~ normal(0, 3, dim = J)
  l ~ normal(0, 3, dim = J)
  r ~ normal(0, 1)
  s ~ half_normal(1)
  sz ~ half_normal(1)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
with_lines <- function(...) {
  e <- as.call(c(as.list(irt), as.list(substitute(list(...)))[-1L]))
  used <- all.vars(as.call(as.list(e)[-(2:7)]))
  keep <- vapply(as.list(e)[-1L], \(x) as.character(x[[2L]])[1L] %in% c("theta", "y", "b") || as.character(x[[2L]])[1L] %in% c(used, "t"), NA)
  eval(call("jaba_model", as.call(c(as.name("{"), as.list(e)[-1L][keep]))))
}

test_that("an ability measured by other outcomes is stopped at quantiles other than .5", {
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * theta[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta), "The slope of `theta` in `t` is biased at quantile 0.9, because `theta` is measured by other outcomes", fixed = TRUE)
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * theta[person], s, .5, observed = TRUE))
  expect_identical(q_says(m, theta), "runs")
  # 經過 <- 讀到也算
  m <- with_lines(eta <- r * theta[person], t ~ asymmetric_laplace(l[item] + eta, s, .9, observed = TRUE))
  expect_match(q_says(m, theta), "measured by other outcomes", fixed = TRUE)
  # 沒有讀到能力
  m <- with_lines(t ~ asymmetric_laplace(l[item] + r * x, s, .9, observed = TRUE))
  expect_identical(q_says(m, theta), "runs")
})

test_that("a person effect with an estimated SD takes up the misfit, and gives a warning", {
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "`t` is modelled at quantile 0.9 with the person effect `z`", fixed = TRUE)
  m <- with_lines(z ~ normal(0, .3, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "the person effect `z` does not take up the misfit", fixed = TRUE)
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + r * theta[person] + x * z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "does not take up the misfit", fixed = TRUE)
  # 能力寫在速度的分布裡，是同一個模型
  m <- with_lines(z ~ normal(r * theta, sz, dim = N), t ~ asymmetric_laplace(l[item] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "is modelled at quantile 0.9 with the person effect `z`", fixed = TRUE)
})

test_that("coefficients that differ by item are stopped", {
  m <- with_lines(rho ~ normal(0, 1, dim = J), z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + rho[item] * theta[person] - z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "The slopes of `theta` in `t` differ too much between items", fixed = TRUE)
  m <- with_lines(la ~ normal(0, 1, dim = J), z ~ normal(0, 1, dim = N), t ~ asymmetric_laplace(l[item] + la[item] * z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "The coefficients of `z` in `t` are biased", fixed = TRUE)
  m <- with_lines(z ~ normal(0, sz, dim = N), t ~ asymmetric_laplace(l[item] + z[person], s, .9, observed = TRUE))
  expect_match(q_says(m, theta, z), "is modelled at quantile 0.9", fixed = TRUE)
})

test_that("a density written by hand is said not to be checked", {
  d <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120)), as.list(expand.grid(person = 1:30, item = 1:4)))
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ loglik(y * (theta[person] - b[item]) - log(1 + exp(theta[person] - b[item])), observed = TRUE)
  })
  g <- jaba_graph(m, d)
  expect_warning(graph_check_quantile(g |> integrate_out(theta)), "written by hand with loglik(). It was not checked.\n  If it is an asymmetric", fixed = TRUE)
})
