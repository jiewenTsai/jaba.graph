test_that("ordered() on 2D defaults to axis = 2 and accepts positional axis", {
  N <- 10L
  J <- 4L
  d <- expand.grid(person = seq_len(N), item = seq_len(J))
  d$y <- sample.int(3L, nrow(d), replace = TRUE)
  d_list <- list(person = d$person, item = d$item, y = d$y, N = N, J = J)

  m_def <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    a ~ lognormal(0, 0.5, dim = J)
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    y ~ ordered_logistic(a[item] * theta[person], k[item, ], observed = TRUE)
  })
  g_def <- jaba_graph(m_def, d_list) |> integrate_out(theta)
  sp_def <- graph_gllvam_spec(g_def)$spec
  k_blk <- Filter(\(b) identical(b$var, "k"), sp_def$layer2_u)[[1L]]
  expect_identical(as.integer(k_blk$ordered_axis), 2L)

  m_pos <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    a ~ lognormal(0, 0.5, dim = J)
    k ~ ordered(normal(0, 2, dim = c(J, 2)), 2)
    y ~ ordered_logistic(a[item] * theta[person], k[item, ], observed = TRUE)
  })
  g_pos <- jaba_graph(m_pos, d_list) |> integrate_out(theta)
  sp_pos <- graph_gllvam_spec(g_pos)$spec
  k_pos <- Filter(\(b) identical(b$var, "k"), sp_pos$layer2_u)[[1L]]
  expect_identical(as.integer(k_pos$ordered_axis), 2L)
})

test_that("spec_canonical_prior_args handles mixed named/positional args and inv_gamma/pc_sd/uniform", {
  id_fn <- function(e) e

  # Mixed named + positional: student_t(df = 3, 0, 2) -> (3, 0, 2), NOT (3, 2, 1)
  res_t <- jaba.graph:::spec_canonical_prior_args("student_t", list(df = 3, 0, 2), id_fn)
  expect_equal(vapply(res_t, `[[`, numeric(1), "val"), c(3, 0, 2))

  # Reversed named inv_gamma(scale = 2, shape = 5) -> (alpha=5, beta=2)
  res_ig <- jaba.graph:::spec_canonical_prior_args("inv_gamma", list(scale = 2, shape = 5), id_fn)
  expect_equal(vapply(res_ig, `[[`, numeric(1), "val"), c(5, 2))

  # pc_sd(alpha = 0.05, u = 2) -> (u=2, alpha=0.05)
  res_pc <- jaba.graph:::spec_canonical_prior_args("pc_sd", list(alpha = 0.05, u = 2), id_fn)
  expect_equal(vapply(res_pc, `[[`, numeric(1), "val"), c(2, 0.05))

  # uniform(lower = -2, upper = 3) preserves lower/upper
  res_u <- jaba.graph:::spec_canonical_prior_args("uniform", list(lower = -2, upper = 3), id_fn)
  expect_equal(vapply(res_u, `[[`, numeric(1), "val"), c(-2, 3))
})

test_that("graph_gllvam_spec errors explicitly instead of silently dropping unsupported features", {
  N <- 10L
  J <- 4L
  d <- expand.grid(person = seq_len(N), item = seq_len(J))
  d$y <- rbinom(nrow(d), 1L, 0.5)
  d_list <- list(person = d$person, item = d$item, y = d$y, N = N, J = J,
                 P0 = diag(2), fl = c(1, NA, NA, NA))

  # Truncated bounds on non-uniform prior must error
  m_bnd <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    b ~ normal(0, 1, lower = 0, dim = J)
    y ~ bernoulli(logit = theta[person] + b[item], observed = TRUE)
  })
  g_bnd <- jaba_graph(m_bnd, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_bnd), "lower")

  # fix(..., as_data = TRUE) must error
  m_fixd <- jaba_model({
    theta ~ normal(0, 1, dim = N)
    b ~ normal(0, 1, dim = J) |> fix(fl, as_data = TRUE)
    y ~ bernoulli(logit = theta[person] + b[item], observed = TRUE)
  })
  g_fixd <- jaba_graph(m_fixd, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_fixd), "as_data")

  # multi_normal(prec = ...) on Layer 1 must error instead of substituting I
  m_prec <- jaba_model({
    theta ~ multi_normal(c(0, 0), prec = P0, dim = N)
    b ~ normal(0, 1, dim = J)
    y ~ bernoulli(logit = theta[person, 1] + theta[person, 2] + b[item], observed = TRUE)
  })
  g_prec <- jaba_graph(m_prec, d_list) |> integrate_out(theta)
  expect_error(graph_gllvam_spec(g_prec), "prec")
})
