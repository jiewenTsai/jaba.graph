# 用假的擬合：值直接給，不經過引擎
sim_fit <- function(model, data, values, ..., name = "ecm") {
  g <- jaba_graph(model, data)
  if (...length() > 0L) g <- integrate_out(g, ...)
  f <- structure(list(values = values), jaba_graph = g, jaba_method = graph_method(name, if (name != "gibbs") "ml"), class = c("jaba_graph_fit", "fake_fit"))
  f
}
registerS3method("fit_values", "fake_fit", \(f, n = 1) if (is.null(names(f$values))) f$values[seq_len(n)] else rep(list(f$values), n), envir = asNamespace("jaba.graph"))

test_that("simulate() draws what was integrated out, and keeps the rest", {
  N <- 20000
  d <- list(N = N, J = 2, y = rep(0, 2 * N), person = rep(seq_len(N), 2), item = rep(1:2, each = N))
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, s, dim = N)
    y ~ normal(theta[person] - b[item], 1, observed = TRUE)
  })
  f <- sim_fit(m, d, list(b = c(-1, 2), s = 1.5), theta)
  expect_message(new <- simulate(f, nsim = 2, seed = 1), "`theta` is drawn again, so every person is new", fixed = TRUE)
  y <- matrix(new[[1L]]$y, N)
  expect_equal(colMeans(y), c(1, -2), tolerance = .03)
  expect_equal(cov(y), matrix(c(3.25, 2.25, 2.25, 3.25), 2), tolerance = .03)
  expect_identical(attr(new[[1L]], "truth")$b, c(-1, 2))
  expect_false(identical(new[[1L]]$y, new[[2L]]$y))
  expect_message(again <- simulate(f, nsim = 2, seed = 1))
  expect_identical(again, new)
})

test_that("missing answers stay missing, and a sampler gives one draw for each data set", {
  d <- list(N = 4, y = c(1, NA, 3, 4), person = 1:4)
  m <- jaba_model({
    mu ~ normal(0, 1, dim = N)
    y ~ normal(mu[person], .001, observed = TRUE)
  })
  f <- sim_fit(m, d, list(list(mu = c(1, 2, 3, 4)), list(mu = c(5, 6, 7, 8))), name = "gibbs")
  expect_message(new <- simulate(f, nsim = 2, seed = 1), "New data for the same units", fixed = TRUE)
  expect_equal(new[[1L]]$y, c(1, NA, 3, 4), tolerance = .01)
  expect_equal(new[[2L]]$y, c(5, NA, 7, 8), tolerance = .01)
})

test_that("each distribution has the right mean and SD", {
  n <- 40000
  d <- list(y = rep(1, n), n = n)
  check <- function(model, mean, sd) {
    f <- sim_fit(model, d, list())
    y <- suppressMessages(simulate(f, seed = 1))[[1L]]$y
    expect_lt(abs(mean(y) - mean), 5 * sd / sqrt(n))
    expect_equal(stats::sd(y), sd, tolerance = .05)
  }
  check(jaba_model({y ~ poisson(3, observed = TRUE)}), 3, sqrt(3))
  check(jaba_model({y ~ gamma(4, 2, observed = TRUE)}), 2, 1)
  check(jaba_model({y ~ inv_gamma(6, 10, observed = TRUE)}), 2, 1)
  check(jaba_model({y ~ student_t(10, 1, 2, observed = TRUE)}), 1, 2 * sqrt(10 / 8))
  check(jaba_model({y ~ negative_binomial(3, 2, observed = TRUE)}), 3, sqrt(3 + 9 / 2))
  check(jaba_model({y ~ lognormal(0, .5, observed = TRUE)}), exp(.125), sqrt((exp(.25) - 1) * exp(.25)))
  check(jaba_model({y ~ zero_inflated_poisson(3, .25, observed = TRUE)}), 2.25, sqrt(.75 * (3 + .25 * 9)))
  # 分位數 p 以下的比例是 p
  al <- jaba_model({y ~ asymmetric_laplace(1, 2, .8, observed = TRUE)})
  expect_error(simulate(sim_fit(al, d, list())), "is not available for asymmetric_laplace()", fixed = TRUE)
  f <- sim_fit(al, d, list(list()), name = "gibbs")
  expect_equal(mean(suppressMessages(simulate(f, seed = 1))[[1L]]$y < 1), .8, tolerance = .02)
})

test_that("ordered and unordered categories have the right frequencies", {
  n <- 20000
  share <- function(model, d) as.vector(prop.table(table(factor(suppressMessages(simulate(sim_fit(model, d, list()), seed = 1))[[1L]]$y, 1:3))))
  d <- list(y = rep(1:2, length.out = n), n = n, K = 3, cp = c(-.5, 1), p = c(.2, .3, .5))
  z <- cumsum(c(0, 1.5 * (.4 - d$cp)))
  expect_equal(share(jaba_model({y ~ ordered_logistic(.4, cp, observed = TRUE)}), d), diff(c(0, plogis(d$cp - .4), 1)), tolerance = .03)
  expect_equal(share(jaba_model({y ~ partial_credit(.4, cp, disc = 1.5, observed = TRUE)}), d), exp(z) / sum(exp(z)), tolerance = .03)
  expect_equal(share(jaba_model({y ~ categorical(p, observed = TRUE)}), d), d$p, tolerance = .03)
})

test_that("a missing answer is not an unknown, unless another line reads it", {
  d <- list(N = 4, x = c(1, NA, 3, 4), y = c(1, 2, NA, 4))
  g <- jaba_graph(jaba_model({
    b ~ normal(0, 1)
    x ~ normal(0, 1, observed = TRUE)
    y ~ normal(b * x, 1, observed = TRUE)
  }), d)
  expect_setequal(jaba.graph:::graph_unknown(g), c("b", "x"))
})

test_that("simulate() stops when the data cannot be drawn", {
  d <- list(N = 4, y = c(1, 2, 3, 4), person = 1:4)
  m <- jaba_model({
    mu ~ normal(0, 1)
    y ~ loglik(-(y - mu)^2, observed = TRUE)
  })
  f <- sim_fit(m, d, list(mu = 0))
  expect_error(simulate(f), "its rows are written with loglik()", fixed = TRUE)
})

test_that("the mean of each distribution is the mean of its draws", {
  n <- 50000
  a <- list(
    dnorm = list(mean = 1, sd = 2), dlnorm = list(meanlog = .2, sdlog = .5), dbern = list(prob = .3), dbern_3pl = list(g = .2, eta = .5),
    dbin = list(size = 5, prob = .3), dpois = list(lambda = 3), dexp = list(rate = 2), dgamma = list(shape = 3, scale = .5),
    dbeta = list(shape1 = 2, shape2 = 3), dunif = list(min = 1, max = 4), dlogis = list(location = 1, scale = .5), dt = list(mu = 1, sigma = 2, df = 8),
    dweib = list(shape = 1.5, scale = 2), dnegbin = list(size = 3, prob = .4), dnegbin_log = list(size = 3, log_mu = .7), dald = list(mu = 1, sigma = .5, tau = .8),
    dinvgamma = list(shape = 6, rate = .1), dzipois = list(zi = .2, lambda = 3), dzipois_logit = list(logit_zi = -1, log_lambda = 1), dzinb = list(zi = .2, size = 3, prob = .4))
  expect_setequal(names(a), names(mean_dists))
  set.seed(1)
  for (d in names(a)) {
    x <- sim_dists[[d]](n, a[[d]])
    expect_lt(abs(mean(x) - mean_dists[[d]](1, a[[d]])), 5 * stats::sd(x) / sqrt(n), label = d)
  }
})
