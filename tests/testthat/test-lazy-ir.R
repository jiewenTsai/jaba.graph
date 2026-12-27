test_that("ir_expand_rows(ir_compile_decls(...)) is bit-identical to ir_compile()", {
  d <- list(y = rbinom(20, 1L, 0.5), person = rep(1:5, each = 4), item = rep(1:4, 5), N = 5L, J = 4L)
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  tr <- dsl_translate(m, d)
  d2 <- d; d2[names(tr$data)] <- tr$data; d2[names(tr$constants)] <- tr$constants
  ir1 <- ir_compile(tr$code, d2)
  ir2 <- ir_expand_rows(ir_compile_decls(tr$code, d2))
  expect_identical(ir1$vars, ir2$vars)
  expect_identical(ir1$edges, ir2$edges)
  expect_identical(ir1$row_decl, ir2$row_decl)
  expect_identical(ir1$row_obs, ir2$row_obs)
})

test_that("jaba_graph(), graph_crossed(), and graph_nobs() stay lazy without calling ir_compile()", {
  d <- list(y = rbinom(100, 1L, 0.5), person = rep(1:20, each = 5), item = rep(1:5, 20), N = 20L, J = 5L)
  m <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  g <- jaba_graph(m, d) |> integrate_out(theta)
  expect_null(g$cache$ir)
  expect_equal(graph_nobs(g)$n, 20L)
  expect_null(g$cache$ir)
  expect_identical(graph_crossed(g), character())
  expect_null(g$cache$ir)
})

test_that("graph_method() legacy capability facade preserves frozen jaba.rtmb contracts", {
  dm <- graph_method("direct_max", "map")
  el <- graph_method("elgm")
  nu <- graph_method("nuts")
  cv <- graph_method("cvb")

  expect_equal(dm$capabilities$mode, "point")
  expect_true(dm$capabilities$has_marginal_lik)
  expect_equal(el$capabilities$mode, "bayes")
  expect_true(el$capabilities$has_marginal_lik)
  expect_equal(nu$capabilities$mode, "mcmc")
  expect_false(nu$capabilities$has_marginal_lik)
  expect_true(cv$capabilities$supports_crossed_mixed)
  expect_true(cv$capabilities$requires_gllvam)
  expect_equal(cv$capabilities$max_d_theta, 6L)
})

test_that("ir_layer() keeps default error on discrete + random (protecting frozen jaba.rtmb) unless opted in", {
  d <- list(y = rbinom(20, 1L, 0.5), person = rep(1:5, each = 4), item = rep(1:4, 5), N = 5L, J = 4L)
  m <- jaba_model({
    z ~ categorical(c(0.5, 0.5), dim = N)
    b ~ normal(0, 2, dim = c(J, 2))
    y ~ bernoulli(logit = b[item, z[person]], observed = TRUE)
  })
  tr <- dsl_translate(m, d)
  d2 <- d; d2[names(tr$data)] <- tr$data; d2[names(tr$constants)] <- tr$constants
  ir <- ir_compile(tr$code, d2)
  expect_error(ir_layer(ir, d2, random = "b", marginalize = "z"), "marginalize:")
  ir_ok <- ir_layer(ir, d2, random = "b", marginalize = "z", allow_discrete_layer2 = TRUE)
  expect_false(is.null(ir_ok$layer))
})
