# Every variable that is not one per person is a parameter, whatever its prior and whether integrate_out() names it
layers <- function(model, data, ...) graph_gllvam_view(jaba_graph(model, data))$slot5_structure$layer_of
two <- function() jaba_data(matrix(rep(0:1, 30), 12, 5))

test_that("a parameter with a hierarchical prior is a parameter, with or without integrate_out()", {
  m <- jaba_model({
    s ~ half_normal(1)
    a ~ lognormal(0, s, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = a[item] * theta[person] - b[item]) |> manifest()
  })
  g <- jaba_graph(m, two())
  for (h in list(g, integrate_out(g, a), integrate_out(g, a, b))) {
    v <- graph_gllvam_view(h)
    expect_true(v$certified)
    expect_equal(v$slot5_structure$layer_of[c("theta", "a", "b", "s")],
      list(theta = "layer1_theta_std", a = "layer2_u", b = "layer2_u", s = "layer3_h"))
  }
})

test_that("what sets the shape of a prior is a hyperparameter; what sets its place is not", {
  m <- jaba_model({
    nu ~ gamma(2, 0.1)
    mu ~ normal(0, 2)
    tau ~ half_normal(2)
    b ~ student_t(nu, mu, tau, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  expect_equal(layers(m, two())[c("nu", "mu", "tau", "b")], list(nu = "layer3_h", mu = "layer2_u", tau = "layer3_h", b = "layer2_u"))
})

test_that("as many items as persons: the marked variable is the one of the persons", {
  m <- jaba_model({
    tau ~ half_normal(2)
    b ~ normal(0, tau, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  l <- graph_gllvam_view(integrate_out(jaba_graph(m, jaba_data(matrix(rep(0:1, 18), 6, 6))), b))$slot5_structure$layer_of
  expect_equal(l[c("theta", "b")], list(theta = "layer1_theta_std", b = "layer2_u"))
})

test_that("a prior that the export does not have stops with its name", {
  m <- jaba_model({
    b ~ double_exponential(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  expect_error(graph_gllvam_spec(jaba_graph(m, two())), "double_exponential")
})

test_that("a registered prior goes to the export under its name, with its arguments in order and the transform of its support", {
  lp <- \(x, mu, beta) -(x - mu) / beta - exp(-(x - mu) / beta) - log(beta)
  register_distribution("t_prior_gumbel", c("mu", "beta"), log_prob = lp)
  register_distribution("t_prior_pos", c("mu", "beta"), log_prob = lp, support = c(0, Inf))
  register_distribution("t_prior_from2", c("mu", "beta"), log_prob = lp, support = c(2, 5))
  register_distribution("t_prior_count", "mu", log_prob = \(x, mu) dpois(x, mu, log = TRUE), support = c(0, Inf), discrete = TRUE)
  block <- function(prior) {
    m <- eval(bquote(jaba_model({
      b ~ .(str2lang(prior))
      theta ~ normal(0, 1, dim = N) |> latent()
      y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
    })))
    s <- graph_gllvam_spec(jaba_graph(m, two()))$spec
    c(s$layer2_u, s$layer3_h)[[1L]]
  }
  b <- block("t_prior_gumbel(beta = 2, mu = 1, dim = J)")
  expect_identical(b[c("dist", "bijector", "unc_dim")], list(dist = "t_prior_gumbel", bijector = "identity", unc_dim = 5L))
  expect_identical(lapply(b$arg_asts, `[[`, "val"), list(1, 2))
  expect_identical(block("t_prior_pos(0, 1, dim = J)")$bijector, "log")
  # half_t() and half_t_var() are registered too
  for (w in c("half_t", "half_t_var")) {
    b <- block(sprintf("%s(3, 1, dim = J)", w))
    expect_identical(b[c("dist", "bijector")], list(dist = w, bijector = "log"))
    expect_identical(lapply(b$arg_asts, `[[`, "val"), list(3, 1))
  }
  # A range for which jaba.torch has no transform stops; it is not treated as unbounded
  expect_error(block("t_prior_from2(0, 1, dim = J)"), "no transform for the prior t_prior_from2(), which lies between 2 and 5", fixed = TRUE)
  expect_error(block("t_prior_count(1, dim = J)"), "no transform for the prior t_prior_count(), which takes whole numbers", fixed = TRUE)
  # Words of the language that jaba.torch does not have stop here, as before
  expect_error(block("shash(0, 1, dim = J)"), "jaba.torch does not have shash() as the prior of a parameter", fixed = TRUE)
})
