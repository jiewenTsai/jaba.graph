# Tests for graph_symmetries() and align_draws()

sym_split_rhat <- function(x, chains = 2L) {
  n_tot <- length(x)
  n_ch <- as.integer(n_tot / chains)
  half <- floor(n_ch / 2)
  halves <- unlist(lapply(seq_len(chains), function(k) {
    v <- x[(k - 1L) * n_ch + seq_len(n_ch)]
    list(v[seq_len(half)], v[n_ch - half + seq_len(half)])
  }), recursive = FALSE)
  w <- mean(vapply(halves, stats::var, numeric(1)))
  if (!is.finite(w) || w <= 0) return(1)
  b <- half * stats::var(vapply(halves, mean, numeric(1)))
  sqrt(((half - 1) / half * w + b / half) / w)
}

sym_all_perms <- function(K) {
  if (K == 1L) return(matrix(1L, 1L, 1L))
  sub <- sym_all_perms(K - 1L)
  out <- list()
  for (i in seq_len(K)) {
    rest <- setdiff(seq_len(K), i)
    m <- cbind(i, matrix(rest[sub], nrow = nrow(sub)))
    out[[i]] <- m
  }
  do.call(rbind, out)
}

test_that("solve_lsap_min matches brute force for K = 1..5", {
  set.seed(42)
  for (K in 1:5) {
    perms <- sym_all_perms(K)
    for (rep_i in 1:15) {
      C <- matrix(stats::rnorm(K * K, mean = if (rep_i %% 3 == 0) -2 else 5, sd = 3), K, K)
      if (rep_i == 1L) C[] <- round(C) # test ties
      sol <- jaba.graph:::solve_lsap_min(C)
      expect_equal(sort(sol), seq_len(K))
      sol_cost <- sum(C[cbind(seq_len(K), sol)])
      bf_costs <- apply(perms, 1L, function(p) sum(C[cbind(seq_len(K), p)]))
      expect_equal(sol_cost, min(bf_costs), tolerance = 1e-12)
    }
  }
})

test_that("graph_symmetries detects exact symmetries with zero false positives", {
  # 1. LCA -> permute K=2
  d_lca <- c(list(N = 20, J = 4, al = c(1, 1), y = rep(c(0L, 1L), 40)),
             as.list(expand.grid(person = 1:20, item = 1:4)))
  m_lca <- jaba_model({
    w ~ dirichlet(al)
    p ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  g_lca <- jaba_graph(m_lca, d_lca)
  s_lca <- graph_symmetries(g_lca)
  expect_s3_class(s_lca, "jaba_symmetries")
  expect_length(s_lca, 1L)
  expect_equal(s_lca[[1L]]$type, "permute")
  expect_equal(s_lca[[1L]]$K, 2L)
  expect_setequal(vapply(s_lca[[1L]]$members, `[[`, "", "var"), c("w", "p", "z"))
  expect_output(print(s_lca), "permute \\(K = 2\\)")

  # 1b. Ordered LCA -> NO symmetry
  m_lca_ord <- jaba_model({
    w ~ dirichlet(al)
    mu ~ normal(0, 2, dim = c(J, 2)) |> ordered(axis = 2)
    s ~ half_normal(1, dim = J)
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ normal(mu[item, z[person]], s[item], observed = TRUE)
  })
  expect_length(graph_symmetries(jaba_graph(m_lca_ord, d_lca)), 0L)

  # 2. GMM -> permute K=2, no false sign symmetry on u
  d_gmm <- list(N = 20, al = c(1, 1), person = rep(1:20, 3), time = rep(0:2, each = 20), y = rnorm(60))
  m_gmm <- jaba_model({
    w ~ dirichlet(al)
    m0 ~ normal(1, 2, dim = 2)
    m1 ~ normal(0, 1, dim = 2)
    s0 ~ half_normal(1)
    s ~ half_normal(1)
    z ~ categorical(w, dim = N) |> enumerate()
    u ~ normal(0, s0, dim = N) |> quadrature()
    y ~ normal(m0[z[person]] + u[person] + m1[z[person]] * time, s, observed = TRUE)
  })
  s_gmm <- graph_symmetries(jaba_graph(m_gmm, d_gmm))
  expect_length(s_gmm, 1L)
  expect_equal(s_gmm[[1L]]$type, "permute")
  expect_setequal(vapply(s_gmm[[1L]]$members, `[[`, "", "var"), c("w", "m0", "m1", "z"))

  # 3. MLCA (main and binary alt$gibbs) -> 2 nested permute groups, z before h
  d_mlca <- c(list(N = 24, J = 4, S = 6, al = c(1, 1), school = rep(1:6, each = 4), y = rep(c(0L, 1L), 48)),
              as.list(expand.grid(person = 1:24, item = 1:4)))
  m_mlca <- jaba_model({
    wh ~ dirichlet(al)
    wl ~ dirichlet(al, dim = 2)
    e ~ normal(0, 2, dim = c(J, 2))
    h ~ categorical(wh, dim = S) |> enumerate()
    z ~ categorical(wl[h[school], ], dim = N) |> enumerate()
    y ~ bernoulli(logit = e[item, z[person]], observed = TRUE)
  })
  s_mlca <- graph_symmetries(jaba_graph(m_mlca, d_mlca))
  expect_length(s_mlca, 2L)
  expect_equal(vapply(s_mlca, `[[`, "", "latent"), c("z", "h"))

  m_mlca_bin <- jaba_model({
    wh ~ dirichlet(al)
    pz ~ beta(1, 1, dim = 2)
    e ~ normal(0, 2, dim = c(J, 2))
    h ~ categorical(wh, dim = S) |> enumerate()
    z ~ bernoulli(p = pz[h[school]], dim = N) |> enumerate()
    y ~ bernoulli(logit = e[item, z[person] + 1], observed = TRUE)
  })
  s_mlca_bin <- graph_symmetries(jaba_graph(m_mlca_bin, d_mlca))
  expect_length(s_mlca_bin, 2L)
  expect_equal(vapply(s_mlca_bin, `[[`, "", "latent"), c("z", "h"))

  # 4. MIRT-NC -> exchangeable parallel tuple permutation
  d_mnc <- c(list(N = 20, J = 4, y = rep(c(0L, 1L), 40)), as.list(expand.grid(person = 1:20, item = 1:4)))
  m_mnc <- jaba_model({
    b1 ~ normal(-1, 1, dim = J)
    b2 ~ normal(-1, 1, dim = J)
    t1 ~ normal(0, 1, dim = N) |> quadrature()
    t2 ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(p = plogis(t1[person] - b1[item]) * plogis(t2[person] - b2[item]), observed = TRUE)
  })
  s_mnc <- graph_symmetries(jaba_graph(m_mnc, d_mnc))
  expect_length(s_mnc, 1L)
  expect_equal(s_mnc[[1L]]$type, "permute")
  expect_equal(s_mnc[[1L]]$K, 2L)

  # 5. EFA: unconstrained -> procrustes; with fl[1,2]=0 -> sign (2 factors)
  d_efa <- c(list(N = 20, J = 6, zero = c(0, 0), I2 = diag(2), y = rnorm(120),
                  fl = cbind(rep(NA_real_, 6), c(0, rep(NA_real_, 5)))),
             as.list(expand.grid(person = 1:20, item = 1:6)))
  m_efa_free <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(0, 1, dim = c(J, 2))
    s ~ half_normal(1, dim = J)
    eta ~ multi_normal(zero, cov = I2, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item, 1] * eta[person, 1] + lam[item, 2] * eta[person, 2], s[item], observed = TRUE)
  })
  s_efa_free <- graph_symmetries(jaba_graph(m_efa_free, d_efa))
  expect_length(s_efa_free, 1L)
  expect_equal(s_efa_free[[1L]]$type, "procrustes")
  expect_false(s_efa_free[[1L]]$center)

  m_efa_zero <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(0, 1, dim = c(J, 2)) |> fix(fl)
    s ~ half_normal(1, dim = J)
    eta ~ multi_normal(zero, cov = I2, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item, 1] * eta[person, 1] + lam[item, 2] * eta[person, 2], s[item], observed = TRUE)
  })
  s_efa_zero <- graph_symmetries(jaba_graph(m_efa_zero, d_efa))
  expect_length(s_efa_zero, 1L)
  expect_equal(s_efa_zero[[1L]]$type, "sign")
  expect_length(s_efa_zero[[1L]]$factors, 2L)

  # 6. LSIRM -> procrustes (center = TRUE), theta NOT flagged
  d_ls <- c(list(N = 20, J = 6, y = rep(c(0L, 1L), 60)), as.list(expand.grid(person = 1:20, item = 1:6)))
  m_ls <- jaba_model({
    b ~ normal(0, 2, dim = J)
    lg ~ normal(0, 0.5)
    st ~ half_normal(1)
    w ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, st, dim = N) |> quadrature()
    z ~ normal(0, 1, dim = c(N, 2)) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] - exp(lg) * sqrt((z[person, 1] - w[item, 1])^2 + (z[person, 2] - w[item, 2])^2 + 1e-6), observed = TRUE)
  })
  s_ls <- graph_symmetries(jaba_graph(m_ls, d_ls))
  expect_length(s_ls, 1L)
  expect_equal(s_ls[[1L]]$type, "procrustes")
  expect_true(s_ls[[1L]]$center)
  expect_equal(s_ls[[1L]]$anchors, "w")
  expect_equal(s_ls[[1L]]$latents, "z")

  # 7. SEM: fixed non-zero markers -> 0 symmetries; unconstrained -> sign (3 factors + a,b,cp)
  d_sem <- c(list(N = 20, J = 9, y = rnorm(180), fl = c(1, NA, NA, 1, NA, NA, 1, NA, NA)),
             as.list(expand.grid(person = 1:20, item = 1:9)))
  d_sem$i1 <- as.integer(d_sem$item %in% 1:3)
  d_sem$i2 <- as.integer(d_sem$item %in% 4:6)
  d_sem$i3 <- as.integer(d_sem$item %in% 7:9)
  m_sem_fixed <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(1, 1, dim = J) |> fix(fl)
    s ~ half_normal(1, dim = J)
    a ~ normal(0, 1); b ~ normal(0, 1); cp ~ normal(0, 1)
    s1 ~ half_normal(1); s2 ~ half_normal(1); s3 ~ half_normal(1)
    e1 ~ normal(0, s1, dim = N) |> quadrature()
    e2 ~ normal(a * e1, s2, dim = N) |> quadrature()
    e3 ~ normal(cp * e1 + b * e2, s3, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item] * (i1 * e1[person] + i2 * e2[person] + i3 * e3[person]), s[item], observed = TRUE)
  })
  expect_length(graph_symmetries(jaba_graph(m_sem_fixed, d_sem)), 0L)

  m_sem_free <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(0, 1, dim = J)
    s ~ half_normal(1, dim = J)
    a ~ normal(0, 1); b ~ normal(0, 1); cp ~ normal(0, 1)
    s2 ~ half_normal(1); s3 ~ half_normal(1)
    e1 ~ normal(0, 1, dim = N) |> quadrature()
    e2 ~ normal(a * e1, s2, dim = N) |> quadrature()
    e3 ~ normal(cp * e1 + b * e2, s3, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item] * (i1 * e1[person] + i2 * e2[person] + i3 * e3[person]), s[item], observed = TRUE)
  })
  s_sem_free <- graph_symmetries(jaba_graph(m_sem_free, d_sem))
  expect_length(s_sem_free, 1L)
  expect_equal(s_sem_free[[1L]]$type, "sign")
  expect_length(s_sem_free[[1L]]$factors, 3L)
  expect_setequal(vapply(s_sem_free[[1L]]$bilinear, `[[`, "", "var"), c("a", "b", "cp"))

  # 8. 2PL positive a & Rasch -> ZERO false sign symmetries!
  d_irt <- c(list(N = 20, J = 4, y = rep(c(0L, 1L), 40)), as.list(expand.grid(person = 1:20, item = 1:4)))
  m_2pl <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  expect_length(graph_symmetries(jaba_graph(m_2pl, d_irt)), 0L)

  m_rasch <- jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_length(graph_symmetries(jaba_graph(m_rasch, d_irt)), 0L)

  # 9. GGUM -> unfolding sign symmetry
  m_ggum <- jaba_model({
    a ~ lognormal(0, 0.3, dim = J)
    b ~ normal(0, 1, dim = J)
    tau ~ normal(-1, 0.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    z <- theta[person] - b[item]
    n1 <- exp(a[item] * (z - tau[item])) + exp(a[item] * (2 * z - tau[item]))
    n0 <- 1 + exp(3 * a[item] * z)
    y ~ bernoulli(p = n1 / (n0 + n1), observed = TRUE)
  })
  s_ggum <- graph_symmetries(jaba_graph(m_ggum, d_irt))
  expect_length(s_ggum, 1L)
  expect_equal(s_ggum[[1L]]$type, "sign")
})

test_that("align_draws fixes label-switching (K=2, K=3, nested MLCA, discrete z, 3D arrays) and preserves genuine non-convergence", {
  set.seed(123)
  S_ch <- 200L
  J <- 4L
  N <- 6L
  d_lpa <- c(list(N = N, J = J, al = c(1, 1, 1), y = rnorm(N * J)),
             as.list(expand.grid(person = 1:N, item = 1:J)))
  m_lpa <- jaba_model({
    w ~ dirichlet(al)
    mu ~ normal(0, 3, dim = c(J, 3))
    s ~ half_normal(1, dim = J)
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ normal(mu[item, z[person]], s[item], observed = TRUE)
  })
  g_lpa <- jaba_graph(m_lpa, d_lpa)

  # True class profiles (3 distinct profiles), chain 2 cyclically permuted by (2, 3, 1)
  mu_true <- cbind(rep(-2, J), c(2, 2, -2, -2), rep(2, J))
  w_true <- c(0.2, 0.3, 0.5)
  z_true <- c(1L, 2L, 3L, 1L, 2L, 3L)

  make_chain <- function(perm) {
    inv_p <- order(perm)
    w_m <- matrix(rep(w_true[inv_p], each = S_ch), S_ch, 3L) + matrix(rnorm(S_ch * 3L, 0, 0.02), S_ch, 3L)
    mu_m <- matrix(rep(as.vector(mu_true[, inv_p]), each = S_ch), S_ch, J * 3L) + matrix(rnorm(S_ch * J * 3L, 0, 0.1), S_ch, J * 3L)
    s_m <- matrix(1 + rnorm(S_ch * J, 0, 0.05), S_ch, J)
    z_m <- matrix(rep(perm[z_true], each = S_ch), S_ch, N)
    mat <- cbind(w_m, mu_m, s_m, z_m)
    colnames(mat) <- c(sprintf("w[%d]", 1:3), sprintf("mu[%d]", 1:(J * 3L)), sprintf("s[%d]", 1:J), sprintf("z[%d]", 1:N))
    mat
  }

  raw_2ch <- rbind(make_chain(c(1L, 2L, 3L)), make_chain(c(2L, 3L, 1L)))
  rhat_before <- max(apply(raw_2ch[, 1:(3L + J * 3L)], 2L, sym_split_rhat, chains = 2L))
  expect_gt(rhat_before, 1.8)

  aligned <- align_draws(g_lpa, raw_2ch, chains = 2L)
  al <- attr(aligned, "alignment")
  expect_equal(al$n_groups, 1L)
  expect_equal(al$n_chain_flips, 1L)
  expect_equal(al$n_swapped_draws, S_ch)
  rhat_after <- max(apply(aligned[, 1:(3L + J * 3L)], 2L, sym_split_rhat, chains = 2L))
  expect_lt(rhat_after, 1.05)
  # Check discrete z labels were restored to exact original z_true in chain 2!
  expect_equal(as.integer(aligned[S_ch + 1L, sprintf("z[%d]", 1:N)]), z_true)

  # Test 3D array [iter, chain, par] round-trip & absent member (z omitted)
  no_z <- raw_2ch[, !startsWith(colnames(raw_2ch), "z[")]
  arr3 <- array(0, dim = c(S_ch, 2L, ncol(no_z)), dimnames = list(NULL, NULL, colnames(no_z)))
  arr3[, 1L, ] <- no_z[1:S_ch, ]
  arr3[, 2L, ] <- no_z[(S_ch + 1L):(2L * S_ch), ]
  arr3_al <- align_draws(g_lpa, arr3)
  expect_equal(dim(arr3_al), dim(arr3))
  expect_equal(dimnames(arr3_al), dimnames(arr3))
  expect_lt(max(apply(rbind(arr3_al[, 1L, ], arr3_al[, 2L, ]), 2L, sym_split_rhat, chains = 2L)), 1.05)

  # CRITICAL: Genuinely non-converged chains (different modes, NOT a permutation!) MUST retain high R-hat!
  ch1_real <- make_chain(c(1L, 2L, 3L))
  ch2_bad <- ch1_real
  ch2_bad[, sprintf("mu[%d]", 1:(J * 3L))] <- ch2_bad[, sprintf("mu[%d]", 1:(J * 3L))] + 5.0
  bad_aligned <- align_draws(g_lpa, rbind(ch1_real, ch2_bad), chains = 2L)
  expect_gt(max(apply(bad_aligned[, sprintf("mu[%d]", 1:(J * 3L))], 2L, sym_split_rhat, chains = 2L)), 1.8)
})

test_that("align_draws fixes orthogonal Procrustes rotation (EFA & centered LSIRM) and coupled sign flips (SEM & CFA)", {
  set.seed(99)
  S_ch <- 150L
  J <- 6L
  N <- 10L

  # 1. Centered LSIRM 2D rotation + reflection + translation shift
  d_ls <- c(list(N = N, J = J, y = rep(c(0L, 1L), N * J / 2)), as.list(expand.grid(person = 1:N, item = 1:J)))
  m_ls <- jaba_model({
    b ~ normal(0, 2, dim = J)
    lg ~ normal(0, 0.5)
    st ~ half_normal(1)
    w ~ normal(0, 1, dim = c(J, 2))
    theta ~ normal(0, st, dim = N) |> quadrature()
    z ~ normal(0, 1, dim = c(N, 2)) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] - exp(lg) * sqrt((z[person, 1] - w[item, 1])^2 + (z[person, 2] - w[item, 2])^2 + 1e-6), observed = TRUE)
  })
  g_ls <- jaba_graph(m_ls, d_ls)
  ang <- seq(0, 2 * pi, length.out = J + 1L)[1:J]
  w_true <- cbind(cos(ang), sin(ang)) * 1.5
  z_true <- cbind(cos(seq_len(N)), sin(seq_len(N)))
  # Orthogonal reflection + rotation matrix R
  th <- 1.1
  R_rot <- matrix(c(cos(th), sin(th), sin(th), -cos(th)), 2L, 2L)
  shift <- c(0.8, -0.6)

  mk_ls <- function(R, sh) {
    W <- matrix(0, S_ch, J * 2L)
    Z <- matrix(0, S_ch, N * 2L)
    for (s in seq_len(S_ch)) {
      ws <- sweep((w_true + matrix(rnorm(J * 2L, 0, 0.05), J, 2L)) %*% R, 2L, sh, `+`)
      zs <- sweep((z_true + matrix(rnorm(N * 2L, 0, 0.05), N, 2L)) %*% R, 2L, sh, `+`)
      W[s, ] <- as.vector(ws)
      Z[s, ] <- as.vector(zs)
    }
    m <- cbind(W, Z)
    colnames(m) <- c(sprintf("w[%d]", 1:(J * 2L)), sprintf("z[%d]", 1:(N * 2L)))
    m
  }
  ls_raw <- rbind(mk_ls(diag(2), c(0, 0)), mk_ls(R_rot, shift))
  expect_gt(max(apply(ls_raw[, 1:(J * 2L)], 2L, sym_split_rhat, chains = 2L)), 1.8)
  ls_al <- align_draws(g_ls, ls_raw, chains = 2L)
  expect_lt(max(apply(ls_al[, 1:(J * 2L)], 2L, sym_split_rhat, chains = 2L)), 1.05)
  expect_lt(max(apply(ls_al[, (J * 2L + 1L):ncol(ls_al)], 2L, sym_split_rhat, chains = 2L)), 1.05)
  # Check pairwise distances between z and w are strictly preserved!
  w1_before <- matrix(ls_raw[S_ch + 1L, 1:(J * 2L)], J, 2L)
  z1_before <- matrix(ls_raw[S_ch + 1L, (J * 2L + 1L):ncol(ls_raw)], N, 2L)
  w1_after <- matrix(ls_al[S_ch + 1L, 1:(J * 2L)], J, 2L)
  z1_after <- matrix(ls_al[S_ch + 1L, (J * 2L + 1L):ncol(ls_al)], N, 2L)
  expect_equal(as.matrix(stats::dist(rbind(w1_after, z1_after))),
               as.matrix(stats::dist(rbind(w1_before, z1_before))), tolerance = 1e-10)

  # 2. Unconstrained SEM sign-flipping with coupled structural paths a, b, cp
  d_sem <- c(list(N = N, J = 9, y = rnorm(N * 9)), as.list(expand.grid(person = 1:N, item = 1:9)))
  d_sem$i1 <- as.integer(d_sem$item %in% 1:3)
  d_sem$i2 <- as.integer(d_sem$item %in% 4:6)
  d_sem$i3 <- as.integer(d_sem$item %in% 7:9)
  m_sem <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(0, 1, dim = J)
    s ~ half_normal(1, dim = J)
    a ~ normal(0, 1); b ~ normal(0, 1); cp ~ normal(0, 1)
    s2 ~ half_normal(1); s3 ~ half_normal(1)
    e1 ~ normal(0, 1, dim = N) |> quadrature()
    e2 ~ normal(a * e1, s2, dim = N) |> quadrature()
    e3 ~ normal(cp * e1 + b * e2, s3, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item] * (i1 * e1[person] + i2 * e2[person] + i3 * e3[person]), s[item], observed = TRUE)
  })
  g_sem <- jaba_graph(m_sem, d_sem)

  # Chain 2 flips e1 (-1), keeps e2 (+1), flips e3 (-1) => a flips (-1), b flips (-1), cp stays (+1)!
  mk_sem <- function(s1, s2, s3) {
    lam_base <- rep(1.0, 9L) * c(rep(s1, 3L), rep(s2, 3L), rep(s3, 3L))
    L <- matrix(rep(lam_base, each = S_ch), S_ch, 9L) + matrix(rnorm(S_ch * 9L, 0, 0.05), S_ch, 9L)
    a_v <- 0.6 * (s1 * s2) + rnorm(S_ch, 0, 0.04)
    b_v <- 0.5 * (s2 * s3) + rnorm(S_ch, 0, 0.04)
    cp_v <- 0.4 * (s1 * s3) + rnorm(S_ch, 0, 0.04)
    m <- cbind(L, a = a_v, b = b_v, cp = cp_v)
    colnames(m) <- c(sprintf("lam[%d]", 1:9), "a", "b", "cp")
    m
  }
  sem_raw <- rbind(mk_sem(1, 1, 1), mk_sem(-1, 1, -1))
  expect_gt(sym_split_rhat(sem_raw[, "a"], 2L), 1.8)
  expect_gt(sym_split_rhat(sem_raw[, "b"], 2L), 1.8)
  sem_al <- align_draws(g_sem, sem_raw, chains = 2L)
  expect_lt(max(apply(sem_al, 2L, sym_split_rhat, chains = 2L)), 1.05)
  expect_equal(mean(sem_al[, "a"]), 0.6, tolerance = 0.05)
  expect_equal(mean(sem_al[, "b"]), 0.5, tolerance = 0.05)
  expect_equal(mean(sem_al[, "cp"]), 0.4, tolerance = 0.05)

  # 3. Unconstrained CFA sign-flipping with coupled Phi[1,2] covariance
  d_cfa <- c(list(N = N, J = 6, zero = c(0, 0), I2 = diag(2), f = c(1L, 1L, 1L, 2L, 2L, 2L), y = rnorm(N * 6)),
             as.list(expand.grid(person = 1:N, item = 1:6)))
  m_cfa <- jaba_model({
    nu ~ normal(0, 3, dim = J)
    lam ~ normal(0, 1, dim = J)
    s ~ half_normal(1, dim = J)
    Phi ~ inv_wishart(4, I2)
    eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
    y ~ normal(nu[item] + lam[item] * eta[person, f[item]], s[item], observed = TRUE)
  })
  g_cfa <- jaba_graph(m_cfa, d_cfa)
  mk_cfa <- function(s1, s2) {
    L <- matrix(rep(c(rep(s1, 3L), rep(s2, 3L)), each = S_ch), S_ch, 6L) + matrix(rnorm(S_ch * 6L, 0, 0.05), S_ch, 6L)
    r <- 0.5 * s1 * s2 + rnorm(S_ch, 0, 0.03)
    Phi_m <- cbind(1 + rnorm(S_ch, 0, 0.03), r, r, 1 + rnorm(S_ch, 0, 0.03))
    m <- cbind(L, Phi_m)
    colnames(m) <- c(sprintf("lam[%d]", 1:6), "Phi[1,1]", "Phi[2,1]", "Phi[1,2]", "Phi[2,2]")
    m
  }
  cfa_raw <- rbind(mk_cfa(1, 1), mk_cfa(-1, 1))
  expect_gt(sym_split_rhat(cfa_raw[, "Phi[1,2]"], 2L), 1.8)
  cfa_al <- align_draws(g_cfa, cfa_raw, chains = 2L)
  expect_lt(max(apply(cfa_al, 2L, sym_split_rhat, chains = 2L)), 1.05)
  expect_equal(mean(cfa_al[, "Phi[1,2]"]), 0.5, tolerance = 0.05)
})
