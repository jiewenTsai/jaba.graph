# One problem behind the jaba engines

A model has latent variables of the units (theta), shared parameters (u) and hyperparameters (h).
All engines read the same graph and solve the same problem. They differ in one choice for each node: the family of its posterior.

## 1. The problem: generalized variational inference (GVI)

A posterior is the answer to an optimisation problem with three parts, a loss, a divergence and a family
(Knoblauch, Jewson, & Damoulas, 2019):

    q* = argmin over q in Q of  E_q[ -log p(y | theta, u, h) ] + KL(q || prior)

We hold the first two: the loss is the negative log-likelihood and the divergence is KL. What is left is the family Q, chosen
for one node at a time:

| Family of a node | In the graph | Solution |
|---|---|---|
| free | integrated out, or drawn | the exact conditional posterior, p(node \| rest, y) |
| normal | normal approximation | the rule of section 3 |
| one point | maximised | the mode: a normal whose sd goes to 0, without its entropy |

Two facts make this useful.

- **A free node can go first.** With KL, the best free q(theta | u, h) is p(theta | y, u, h). Put it back, and theta is gone: what
  is left is the same problem for (u, h) with the loss `l(u, h) = -sum_i log ∫ p(y_i, theta_i | u, h) dtheta_i`. That is what
  *collapsed* means here. The bound is never looser than with a normal q(theta), because the normal is one of the free ones.
- **The same holds for h.** With q(h) free, the best is proportional to p(h) exp(-F(h)), where F(h) is the minimum of the problem for
  u at that h. So a grid over h is inside the framework. It needs KL for theta and h; the divergence of u could be another.

## 2. Each method as a choice of families

| Method | theta | u | h |
|---|---|---|---|
| EM, `ecm()` | free, integrated | one point | one point, with u |
| `cvb()` | free, integrated | normal | free, integrated on a grid or by importance sampling |
| `iwvi(K = 1, rule = "gh")` | normal for each unit | one point | one point, with u |
| GVEM (Cho et al., 2021; not in jaba) | normal for each unit, and a looser bound | one point | one point |
| `gibbs()`, `nuts()` | free, drawn | free, drawn | free, drawn |

- **EM.** By Fisher's identity the gradient of the collapsed loss is the gradient of the complete-data loss with expected
  counts, so the E step is the gradient of `cvb()` too. `ecm()` and `cvb()` have the same target. They report different points because
  `ecm()` maximises in the scale of the model, and `cvb()` works in the unconstrained scale, which adds the log Jacobian.
- **GVEM and `iwvi(K = 1)`** share every family. GVEM also replaces the logistic likelihood by the Jaakkola-Jordan bound, which
  gives closed-form steps and a second gap. `iwvi()` computes that expectation by quadrature.
- **`iwvi(K > 1)`** has another target, a bound with K importance-weighted nodes. It can be read as KL on an extended space
  (Domke & Sheldon, 2018), but it is not one more family of this table.
- **Standard errors.** With u at one point the problem gives none. `ecm()` and `iwvi()` add the curvature of their loss afterwards.
- **Drawing is not optimising.** `gibbs()` and `nuts()` have the free posterior as their target, and reach it by simulation.

## 3. The normal family: the Bayesian learning rule (BLR)

For the collapsed loss `l(u)`, prior included, and `q(u) = N(m, S^-1)`, natural gradient steps on the problem of section 1 are
(Khan & Rue, 2023, eq. 12)

    m <- m - r S^-1 E_q[grad l(u)]            S <- (1 - r) S + r E_q[hess l(u)]

At a fixed point the expected gradient is zero and the precision is the expected curvature. Replacing an expectation by the
value at `m` is the *delta method*. With both replaced, the rule is Newton's method and its fixed point is the Laplace
approximation; the point family keeps only its `m`.

## 4. Checked, not only claimed (2026-12-30)

- Gradient of the `cvb()` log posterior at the `ecm()` estimate, 2PL with N = 300, J = 10: 1 for every `log a` and 0 for every
  `b`, to 8e-6. That is the Jacobian and nothing else.
- Length of `S^-1 E_q[grad]` in posterior sd: 0.08 to 0.30 at the mode, 0.03 to 0.08 at the centre that `cvb()` uses (4 data sets).
- Slope bias against NUTS, in posterior sd: 0.29, 0.33, 0.40, 0.63 at the mode for J = 10, 20, 40, 100; 0.05, 0.05, 0.05, 0.12 at
  the mean. One data set each.
- Coverage of the 95% interval of the slopes with parameters drawn from the prior (2PL): N = 100, J = 10, 300 data sets, 0.926 at
  the mode and 0.953 at the mean; N = 500, J = 10, 200 data sets, 0.925 and 0.942; N = 300, J = 40, 60 data sets, 0.921 and 0.948.

- Grid over h, coverage of the 95% interval with parameters drawn from the prior, 300 data sets each: one hyperparameter,
  5 points, 0.950; three, 5 points per dimension, 0.957, 0.923 and 0.973 (mean, prior sd, residual sd). With 3 points per
  dimension the prior sd had 0.896.

- GVEM against `iwvi(K = 1)`, 2PL with two dimensions, 100 data sets for each of 4 designs (N = 500, 2000; 5, 15 items per
  dimension): mean relative bias of the slopes -22, -22, -8, -9% for GVEM, between -1.0 and 0.2% for `iwvi(K = 1)`, between -0.3 and
  0.8% for `cvb()`. jaba had weak priors and GVEM had none; how much of the difference is the prior was not separated.

## 5. Where cvb() departs from the fixed point, on purpose

- **Curvature at the mean, not expected.** With `E_q[hess]` the sd was 5 to 10% too small against NUTS; at the mean, within 1 to 5%.
- **`log_evidence` stays the Laplace value.** The variational bound was not clearly closer to an importance sampling reference
  in 4 data sets, and its simulation error (about 0.2) would disturb the weights of the grid over h.
- **The mode is kept** when the variational bound is not higher at the mean, the mean steps do not get shorter, or the curvature
  there is not positive (`mean_corrected = FALSE` in the diagnostics). In 150 simulated 3PL data sets this was always so, and
  without the test of the bound 3 of them gave useless slopes.
- With an unknown prior scale the joint density of (u, scale) has no mode. `cvb()` integrates the scale; `iwvi()` stops.

## 6. In the graph

1. **Build:** nodes, edges, and one log density term per node.
2. **Rewrite:** `integrate_out(theta)`, `profile_out()`, `condition_out()`, or the choice of the engine, sets the family of each node.
   Constants are folded, fixed nodes lose their prior, symmetries are rewrites that leave the log joint unchanged.
3. **Evaluate:** add the terms, differentiate through the graph, and solve for what is left.

**How theta is integrated is a rewrite as well.** Responses that read the same data (the same y, item, group) have the same
log-likelihood at a given theta. When no unit has values of its own besides its responses, all units can share one set of nodes,
the likelihood is a table of nodes by such cells, and a unit adds up its cells with a count matrix. Otherwise each unit gets nodes
of its own around its mode. The expressions and the index columns decide; the cost decides between the two when both are right.
Shared nodes cover the whole range of theta, so they are also right when a posterior has two modes.

A new likelihood or prior needs a new term, not a new algorithm. What the graph does not have yet: a per-node request for "point" or
"normal" (today the engine decides), and one shared E step (jaba.rcpp and pyjaba each have their own).

## References

- Cho, A. E., Wang, C., Zhang, X., & Xu, G. (2021). Gaussian variational estimation for multidimensional item response theory. *British
  Journal of Mathematical and Statistical Psychology*. doi:10.1111/bmsp.12219
- Domke, J., & Sheldon, D. (2018). Importance weighting and variational inference. arXiv:1808.09034.
- Khan, M. E., & Rue, H. (2023). The Bayesian learning rule. *Journal of Machine Learning Research, 24*, 1-46.
- Knoblauch, J., Jewson, J., & Damoulas, T. (2019). Generalized variational inference: Three arguments for deriving new posteriors.
  arXiv:1904.02063.
