# Extracted from test-one-fact-one-place.R:57

# test -------------------------------------------------------------------------
d <- list(y = rbinom(40, 1, 0.5), person = rep(1:10, 4), item = rep(1:4, each = 10), N = 10, J = 4, C = 3,
    X = diag(3), al = c(1, 1, 1), g = rep(1:2, 5))
classes <- function(prior, z) {
    m <- eval(bquote(jaba_model({
      .(prior)
      .(z)
      b ~ normal(0, 2, dim = c(J, C))
      y ~ bernoulli(logit = b[item, z[person]]) |> manifest()
    })))
    graph_gllvam_view(jaba_graph(m, d))
  }
n <- function(...) classes(...)$counts$C_classes
expect_identical(n(quote(p ~ dirichlet(al)), quote(z ~ categorical(p, dim = N) |> latent())), 3L)
expect_identical(n(quote(p ~ dirichlet(al, dim = 2)), quote(z ~ categorical(p[g, ], dim = N) |> latent())), 3L)
