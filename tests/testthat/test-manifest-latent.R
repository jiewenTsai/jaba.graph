test_that("manifest() pipe modifier matches observed = TRUE in DSL and graph", {
  m_obs <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- theta[person] - b[item]
    y     ~ bernoulli(logit = eta, observed = TRUE)
  })
  m_man <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    eta   <- theta[person] - b[item]
    y     ~ bernoulli(logit = eta) |> manifest()
  })

  d <- list(
    y = c(1L, 0L, 1L, 0L, 1L, 1L),
    person = c(1L, 1L, 2L, 2L, 3L, 3L),
    item = c(1L, 2L, 1L, 2L, 1L, 2L),
    N = 3L, J = 2L
  )

  g_obs <- jaba_graph(m_obs, d)
  g_man <- jaba_graph(m_man, d)

  expect_true(g_man$nodes$y$observed)
  expect_identical(g_man$nodes$y$dist, "bernoulli")
  expect_identical(as.data.frame(g_man), as.data.frame(g_obs))

  v_obs <- graph_gllvam_view(g_obs)
  v_man <- graph_gllvam_view(g_man)
  expect_true(v_man$certified)
  expect_identical(v_man$slots, v_obs$slots)
})

test_that("manifest() composes with censor(), mixture(), and loglik()", {
  d_cens <- list(y = c(0.2, 1.5, 2.0, 2.0), U = rep(2.0, 4))
  m_c1 <- jaba_model({
    mu    ~ normal(0, 2)
    sigma ~ half_normal(1)
    y     ~ normal(mu, sigma) |> manifest() |> censor(upper = U)
  })
  m_c2 <- jaba_model({
    mu    ~ normal(0, 2)
    sigma ~ half_normal(1)
    y     ~ normal(mu, sigma) |> censor(upper = U) |> manifest()
  })
  g1 <- jaba_graph(m_c1, d_cens)
  g2 <- jaba_graph(m_c2, d_cens)
  expect_true(g1$nodes$y$observed)
  expect_true(g2$nodes$y$observed)
  expect_false(is.null(g1$nodes$y$censor))
  expect_false(is.null(g2$nodes$y$censor))

  d_mix <- list(y = c(0.1, -0.2, 2.1, 1.9))
  m_mix <- jaba_model({
    w   ~ beta(1, 1)
    mu1 ~ normal(0, 2)
    mu2 ~ normal(2, 2)
    y   ~ mixture(w, normal(mu1, 1), normal(mu2, 1)) |> manifest()
  })
  g_mix <- jaba_graph(m_mix, d_mix)
  expect_true(g_mix$nodes$y$observed)

  d_ll <- list(y = c(1, 0, 1), rt = c(0.5, 0.8, 0.4))
  m_ll <- jaba_model({
    a ~ normal(0, 1)
    c(y, rt) ~ loglik(-0.5 * (y - a)^2 - 0.5 * (rt - a)^2) |> manifest()
  })
  g_ll <- jaba_graph(m_ll, d_ll)
  expect_true(g_ll$nodes[["y, rt"]]$observed)
})

test_that("manifest() rejects invalid arguments and conflicting modifiers", {
  d <- list(y = c(1L, 0L), N = 2L)

  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p) |> manifest(TRUE)
    }), d),
    "no arguments"
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p, observed = TRUE) |> manifest()
    }), d),
    "do not combine"
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      y ~ bernoulli(p = p) |> manifest() |> latent()
    }), d),
    "cannot combine manifest"
  )
  expect_error(
    jaba_graph(jaba_model({
      p ~ beta(1, 1)
      eta <- p |> manifest()
      y ~ bernoulli(p = eta) |> manifest()
    }), d),
    "written with `~`"
  )
})

test_that("latent() auto-resolves to quadrature (continuous) or enumerate (discrete) in graph_marked_model()", {
  d_cont <- list(
    y = c(1L, 0L, 1L, 0L),
    person = c(1L, 1L, 2L, 2L),
    item = c(1L, 2L, 1L, 2L),
    N = 2L, J = 2L
  )
  m_cont <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y     ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g_cont <- jaba_graph(m_cont, d_cont)
  expect_identical(graph_with(g_cont, "integrate_out"), "theta")
  tr_cont <- dsl_translate(graph_marked_model(g_cont), d_cont)
  expect_identical(tr_cont$latent$quadrature, "theta")
  expect_null(tr_cont$latent$auto)

  d_disc <- list(
    y = c(1L, 0L, 1L, 1L),
    person = c(1L, 1L, 2L, 2L),
    item = c(1L, 2L, 1L, 2L),
    N = 2L, J = 2L, K = 2L
  )
  m_disc <- jaba_model({
    pi ~ dirichlet(c(1, 1))
    z  ~ categorical(p = pi, dim = N) |> latent()
    p  ~ beta(1, 1, dim = c(K, J))
    y  ~ bernoulli(p = p[z[person], item]) |> manifest()
  })
  g_disc <- jaba_graph(m_disc, d_disc)
  expect_identical(graph_with(g_disc, "integrate_out"), "z")
  tr_disc <- dsl_translate(graph_marked_model(g_disc), d_disc)
  expect_identical(tr_disc$latent$sum, "z")
  expect_null(tr_disc$latent$auto)
})
