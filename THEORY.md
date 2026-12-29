# One rule behind the jaba engines

A model has latent variables of the units (theta), shared parameters (u) and hyperparameters (h).
All engines read the same graph. They differ in one choice for each node: how its uncertainty is treated.

## 1. The rule

For a loss `l(u) = -log p(y, u)` and a normal candidate `q(u) = N(m, S^-1)`, the Bayesian learning rule
(Khan & Rue, 2023, JMLR 24, eq. 12) is

    m <- m - r S^-1 E_q[grad l(u)]            S <- (1 - r) S + r E_q[hess l(u)]

At a fixed point the expected gradient is zero and the precision is the expected curvature.
Replacing an expectation by the value at `m` is the *delta method*. With both replaced, the rule is Newton's method and
its fixed point is the Laplace approximation.

We apply it after integrating theta out: `l(u) = -sum_i log ∫ p(y_i, theta_i | u, h) dtheta_i - log p(u | h)`.
That is what *collapsed* means here. The bound is then never looser than with a separate `q(theta)`.

## 2. Each engine as a choice per node

| Engine | theta | u | h |
|---|---|---|---|
| `ecm()` | integrated (quadrature, sum) | one point: delta method for both expectations | one point, with u |
| `cvb()` | integrated (quadrature, sum) | normal: expected gradient, curvature at the mean | integrated on a grid or by importance sampling |
| `iwvi(K = 1)` | normal, learned | one point, standard errors from the profile curvature | one point, with u |
| `iwvi(K > 1)` | normal proposal, reweighted | one point | one point |
| `gibbs()` | drawn | drawn | drawn |
| `nuts()` | drawn, or Laplace | drawn | drawn |

- **EM is the rule with a delta method on u** (Khan & Rue, sec. 5.2). By Fisher's identity the E step gives the gradient of the
  collapsed loss, so `ecm()` and `cvb()` have the same target. They report different points because `ecm()` maximises in the
  scale of the model, and `cvb()` works in the unconstrained scale, which adds the log Jacobian.
- **Gibbs is not an instance of the rule**, but it uses the same messages. For a conjugate child every edge sends natural
  parameters (precision, precision x mean) to its parent. `gibbs()` adds them at the drawn values and draws; `ecm()` adds their
  expectations and takes the mode. The Polya-Gamma variable makes a logit edge conjugate in both.
- **Outside the rule:** the grid over h (a mixture of normals, not an exponential family), importance weights, NUTS.

## 3. Checked, not only claimed (2026-12-30)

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

## 4. Where cvb() departs from the fixed point, on purpose

- **Curvature at the mean, not expected.** With `E_q[hess]` the sd was 5 to 10% too small against NUTS; at the mean, within 1 to 5%.
- **`log_evidence` stays the Laplace value.** The variational bound was not clearly closer to an importance sampling reference
  in 4 data sets, and its simulation error (about 0.2) would disturb the weights of the grid over h.
- **The mode is kept** when the variational bound is not higher at the mean, the mean steps do not get shorter, or the curvature
  there is not positive (`mean_corrected = FALSE` in the diagnostics). In 150 simulated 3PL data sets this was always so, and
  without the test of the bound 3 of them gave useless slopes.
- With an unknown prior scale the joint density of (u, scale) has no mode. `cvb()` integrates the scale; `iwvi()` stops.

## 5. In the graph

1. **Build:** nodes, edges, and one log density term per node.
2. **Rewrite:** `integrate_out(theta)`, `profile_out()`, `condition_out()`, or the choice of the engine, sets the treatment of
   each node. Constants are folded, fixed nodes lose their prior, symmetries are rewrites that leave the log joint unchanged.
3. **Evaluate:** add the terms, differentiate through the graph, and run the rule on what is left.

The rule needs only the collapsed log density and its derivatives, so a new likelihood or prior needs a new term, not a new
algorithm. What the graph does not have yet: a per-node request for "point" or "normal" (today the engine decides), and one
shared implementation of the messages (jaba.rcpp and pyjaba each have their own).

## Reference

Khan, M. E., & Rue, H. (2023). The Bayesian learning rule. *Journal of Machine Learning Research, 24*, 1-46.
