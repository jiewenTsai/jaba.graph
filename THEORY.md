# One optimisation problem behind the jaba engines

A model has latent variables of the units (theta), shared parameters (u) and hyperparameters (h).
All engines read the same graph and solve the same problem. They differ in where they look for the answer.

## 0. The aim

**Turn a Bayesian posterior into an optimisation problem.** The user writes the likelihood and the priors. The posterior is the
distribution, of all there are, with the smallest *expected loss of the data + distance from the prior*; so finding it, or the nearest
one in a smaller set, is a task for automatic differentiation and optimisation. The other results below follow from this one:

| Result | Section | Where it is in pyjaba |
|---|---|---|
| the posterior is the answer to an optimisation problem | 1 | `variational.py`: which set to search, for each layer |
| an integral is the smallest value of an inner problem | 2 | `marginal.py`: `Marginal`; the fast form `rows.py`, `core.py` |
| the outer gradient holds the inner answer (envelope theorem) | 2 | `eval_neg_log_post()`, `NormalUnits.value_grad()` |
| natural gradient steps | 5 | `NormalUnits` for a unit, `settle()` for every other layer |
| the exact curvature of what was integrated (Louis' identity) | 2 | `marginal.py`: `Units`; `core.py`: `louis()` |

**Where it matters most.** For short tests with categorical answers the layer of the persons decides: each has a few answers, so its
posterior is far from normal, and more persons do not help. Coverage of 95% intervals for the log slopes of a 2PL with 5 items (300
simulated data sets of 500 persons, slopes and intercepts drawn from their priors): 0.93 with theta integrated on nodes, 0.68 with
Laplace's method for theta, 0.04 with one normal approximation for persons and items together. A second-order Laplace approximation has
0.88 here, 0.80 with 2000 persons, and agrees with the nodes from 10 items on.

## 1. A posterior is the answer to an optimisation problem

Bayes' rule can be written as a minimisation over distributions (Csiszar, 1975; Donsker & Varadhan, 1975; Zellner, 1988):

    posterior = argmin over all q of  E_q[ loss ] + KL(q || prior),      loss = -log p(y | parameters)

The first term asks q to fit the data, the second to stay near the prior. Over *all* distributions the answer is the exact
posterior. So an approximation is not another principle, it is the same problem with a smaller set to search:

| Search over | Answer |
|---|---|
| all distributions | the exact posterior |
| normal distributions | variational inference |
| single points | the posterior mode (the entropy of a point is left out) |
| single points, no prior | maximum likelihood |

**Where the prior is.** The loss is about the data, the prior enters through the KL term. With KL the two can be merged, because
`E_q[loss] + KL(q || prior) = E_q[loss - log prior] - entropy(q)`: the prior acts as one more loss. With another divergence
they cannot be merged.

## 2. An integral is the smallest value of an inner problem

Do it for one layer at a time. For fixed (u, h) the problem of one unit is

    min over q(theta) of  E_q[ -log p(y_i | theta, u) ] + KL(q || p(theta | u, h))  =  -log ∫ p(y_i | theta, u) p(theta | u, h) dtheta

The minimiser is p(theta | y_i, u, h), and the smallest value is the marginal likelihood. So "integrate theta out" and "solve for
q(theta)" are one step, and what is left is a problem for the next layer, with a new loss:

    theta:  loss of the responses, prior p(theta | u, h)      ->  l(u, h) = -sum_i log ∫ ...
    u:      loss l(u, h),          prior p(u | h)             ->  F(h)
    h:      loss F(h),             prior p(h)

The prior of one layer becomes part of the loss of the next. The gradient of the outer problem needs no derivative of the inner
answer: it is the gradient of the inner objective with q held (the envelope theorem; for theta this is Fisher's identity and
the E step of EM). A restricted inner search stops above this smallest value; the difference is the gap of a variational bound.
That the best approximation of u is never worse with the exact q(theta | u) than with another one is Corollary 1 of Loaiza-Maya
et al. (2022), who use it with draws of theta.

The curvature of the outer problem is exact too. By Louis' identity it is the expected curvature of the loss with theta known, minus the
covariance of its slope, both over p(theta | y_i, u, h): the second part is what is lost by not knowing theta. It sets the steps of
section 5 and the standard errors.

## 3. Each method as a choice for each layer

| Method | theta | u | h |
|---|---|---|---|
| marginal maximum likelihood, `variational(parameters = "point", prior = FALSE)`, `ecm()` | all distributions, by quadrature | one point | one point, with u |
| posterior mode, `variational(parameters = "point")`, `ecm()` | all distributions, by quadrature | one point | one point, with u |
| the two above with random effects | all distributions, by quadrature | random effects normal, the others one point | one point |
| `variational()` | all distributions, by quadrature | normal | all distributions, on a grid or by importance sampling |
| `variational(theta = "normal", parameters = "normal")` | weighted points of a normal | normal | all distributions, on a grid or by importance sampling |
| Loaiza-Maya et al. (2022; not in jaba) | all distributions, by drawing | normal or copula | with u |
| `variational(theta = "normal", K = 1)` | normal for each unit | one point | one point, with u |
| GVEM (Cho et al., 2021; not in jaba) | normal for each unit, and a looser bound | one point | one point |
| `gibbs()`, `nuts()` | all distributions, by drawing | drawn | drawn |

- **EM is a way to solve, not another problem.** It alternates between the inner problem (E step) and the outer one with q held (M
  step). ECM solves the outer one in blocks. `variational(parameters = "point", prior = FALSE)` moves all of u at once with the gradient of section 2; the target
  is the same. `ecm()` and `variational(parameters = "point")` maximise in the scale of the model and give the same point. The other two
  rows of `variational()` work in the unconstrained scale, which adds the log Jacobian, so their centre is another point.
- **GVEM and `variational(theta = "normal", K = 1)`** share every choice. GVEM also replaces the logistic likelihood by the Jaakkola-Jordan bound, which
  gives closed-form steps and a second gap. `variational(theta = "normal")` computes that expectation by quadrature.
- **Standard errors.** One point has none. `ecm()` and `variational(theta = "normal")` add the curvature of their loss afterwards.
- **Drawing** has the answer over all distributions as its target, and reaches it by simulation.

## 4. Two places where KL could be replaced

| Replace KL between | Keeps the target? | Examples |
|---|---|---|
| q and the *posterior* | yes: a better or other approximation of the same posterior | Renyi bounds; importance-weighted bounds (IWAE, IW-GVEM, `K > 1`), which are KL on a larger space (Domke & Sheldon, 2018) |
| q and the *prior* | no: another posterior, with other uncertainty | generalized variational inference (Knoblauch et al., 2019) |

- `K > 1` is of the first kind. Its bound rises to the marginal likelihood as K grows, so it repairs the gap of a normal
  q(theta). Where theta is searched over all distributions there is no gap, and nothing to repair.
- The second kind, and a loss other than the log-likelihood, are what *generalized* means. jaba uses neither. The framework is their
  special case with the log-likelihood and KL, that is, standard variational inference with a family chosen for each layer.
- With a divergence other than KL for theta, the inner problem has no integral but can still be solved: for an alpha divergence it is
  one number for each unit, and the envelope gradient still holds. But then solving layer by layer is no longer the same as solving
  everything at once: only KL has a chain rule that splits a joint distance into those of the layers (Lacker, 2018).

## 5. The normal family: the Bayesian learning rule (BLR)

For the collapsed loss `l(u)`, prior included, and `q(u) = N(m, S^-1)`, natural gradient steps on this problem are
(Khan & Rue, 2023, eq. 12)

    S <- (1 - r) S + r E_q[hess l(u)]         m <- m - r S^-1 E_q[grad l(u)]        with the new S

At a fixed point the expected gradient is zero and the precision is the expected curvature. Replacing an expectation by the
value at `m` is the *delta method*. With both replaced, the rule is Newton's method and its fixed point is the Laplace
approximation; the point family keeps only its `m`.

One rule, with three things that can be made simpler (Khan & Rue, 2023, Table 1):

| Method | Expectation | S | Data |
|---|---|---|---|
| variational inference, natural gradient | over q | full | all |
| Newton's method, Laplace | at the centre | full | all |
| RMSprop, Adam | at the centre | diagonal, with a square root and momentum | minibatches |
| gradient descent | at the centre | fixed | all, or minibatches |

jaba starts from the first row and goes down only for size. `variational(theta = "normal", K = 1)` takes full natural gradient steps for each
unit. `variational()` is simpler for u: from the mode, two steps for the centre with the curvature held, and then the curvature at
the new centre (section 7). So its normal is close to, but not, the best one in KL. Adam is for minibatches and neural networks. A layer at one point is
searched with L-BFGS in the coordinates of its curvature, which is renewed every few steps: the first direction is that of
Newton's method, corrected by the gradients that follow.

**One kind of part.** Each layer offers its smallest value for given outer values, with the gradient and the curvature there, and one
routine (`settle()`) finds the point of any layer. For a loss f of N(m, S) with its entropy, whatever its form, the rule above is

    S^-1 <- S^-1 + 2 df/dS            m <- m - S df/dm

and automatic differentiation gives both, so an objective of your own needs no derivation (`plugin.py` of pyjaba).

## 6. Checked, not only claimed (2026-12-30)

- Gradient of the `variational()` log posterior at the `ecm()` estimate, 2PL with N = 300, J = 10: 1 for every `log a` and 0 for every
  `b`, to 8e-6. That is the Jacobian and nothing else.
- Length of `S^-1 E_q[grad]` in posterior sd: 0.08 to 0.30 at the mode, 0.03 to 0.08 at the centre that `variational()` uses (4 data sets).
- Slope bias against NUTS, in posterior sd: 0.29, 0.33, 0.40, 0.63 at the mode for J = 10, 20, 40, 100; 0.05, 0.05, 0.05, 0.12 at
  the mean. One data set each.
- Coverage of the 95% interval of the slopes with parameters drawn from the prior (2PL): N = 100, J = 10, 300 data sets, 0.926 at
  the mode and 0.953 at the mean; N = 500, J = 10, 200 data sets, 0.925 and 0.942; N = 300, J = 40, 60 data sets, 0.921 and 0.948.

- Grid over h, coverage of the 95% interval with parameters drawn from the prior, 300 data sets each: one hyperparameter,
  5 points, 0.950; three, 5 points per dimension, 0.957, 0.923 and 0.973 (mean, prior sd, residual sd). With 3 points per
  dimension the prior sd had 0.896.

- GVEM against `variational(theta = "normal", K = 1)`, 2PL with two dimensions, 100 data sets for each of 4 designs (N = 500, 2000; 5, 15 items per
  dimension): mean relative bias of the slopes -22, -22, -8, -9% for GVEM, between -1.0 and 0.2% for `variational(theta = "normal", K = 1)`, between -0.3 and
  0.8% for `variational()`. jaba had weak priors and GVEM had none; how much of the difference is the prior was not separated.

- Natural gradient steps against one joint search, for the same bound (`variational(theta = "normal", K = 1)`), ten dimensions with 5 items each: the joint search
  stopped at a slope bias of -9% (N = 500) or diverged (N = 2000); solving each unit first gives 0.3 and 0.6%. One data set each.
- The same against maximum likelihood (mirt, QMCEM), 30 data sets each. Slope RMSE 0.227 and 0.239 (ten dimensions, N = 500), 0.108 and
  0.112 (ten, 2000), 0.111 and 0.117 (five, 2000). Coverage of the 95% interval of the slopes: 94.6, 94.7 and 95.1%. Ten times more
  nodes did not change the slopes of mirt in five dimensions, so the smaller RMSE there probably comes from a slight shrinkage of the normal
  approximation, not from a better integral.

## 7. Where variational() departs from the fixed point, on purpose

- **Curvature at the mean, not expected.** With `E_q[hess]` the sd was 5 to 10% too small against NUTS; at the mean, within 1 to 5%.
- **`log_evidence` stays the Laplace value.** The variational bound was not clearly closer to an importance sampling reference
  in 4 data sets, and its simulation error (about 0.2) would disturb the weights of the grid over h.
- **The mode is kept** when the variational bound is not higher at the mean, the mean steps do not get shorter, or the curvature
  there is not positive (`mean_corrected = FALSE` in the diagnostics). In 150 simulated 3PL data sets this was always so, and
  without the test of the bound 3 of them gave useless slopes.
- With an unknown prior scale the joint density of (u, scale) has no mode, unless the prior of the scale falls to 0 fast enough near 0
  (a lognormal does, a half-normal does not). So the variables with that prior always keep a distribution,
  also when all other parameters are one point.

## 8. In the graph

1. **Build:** nodes, edges, and one log density term per node.
2. **Rewrite:** `integrate_out(theta)`, `profile_out()`, `condition_out()`, or the choice of the engine, sets where each node is searched.
   Constants are folded, fixed nodes lose their prior, symmetries are rewrites that leave the log joint unchanged.
3. **Evaluate:** add the terms, differentiate through the graph, and solve for what is left.

**How theta is integrated is a rewrite as well.** Responses that read the same data (the same y, item, group) have the same
log-likelihood at a given theta. When no unit has values of its own besides its responses, all units can share one set of nodes,
the likelihood is a table of nodes by such cells, and a unit adds up its cells with a count matrix. Otherwise each unit gets nodes
of its own around its mode. The expressions and the index columns decide; the cost decides between the two when both are right.
Shared nodes cover the whole range of theta, so they are also right when a posterior has two modes.

A new likelihood or prior needs a new term, not a new algorithm. "point" or "normal" can be asked for each parameter
(`variational(parameters = c(b = "normal"))`). There is no shared E step on purpose: jaba.rcpp and pyjaba each have their own, so that
jaba.rcpp needs no Python, and tests compare the answers.

## References

- Cho, A. E., Wang, C., Zhang, X., & Xu, G. (2021). Gaussian variational estimation for multidimensional item response theory. *British
  Journal of Mathematical and Statistical Psychology*. doi:10.1111/bmsp.12219
- Csiszar, I. (1975). I-divergence geometry of probability distributions and minimization problems. *Annals of Probability, 3*.
- Domke, J., & Sheldon, D. (2018). Importance weighting and variational inference. arXiv:1808.09034.
- Donsker, M. D., & Varadhan, S. R. S. (1975). Asymptotic evaluation of certain Markov process expectations for large time,
  I. *Communications on Pure and Applied Mathematics*.
- Khan, M. E., & Rue, H. (2023). The Bayesian learning rule. *Journal of Machine Learning Research, 24*, 1-46.
- Knoblauch, J., Jewson, J., & Damoulas, T. (2019). Generalized variational inference: Three arguments for deriving new posteriors.
  arXiv:1904.02063.
- Loaiza-Maya, R., Smith, M. S., Nott, D. J., & Danaher, P. J. (2022). Fast and accurate variational inference for models with many
  latent variables. *Journal of Econometrics*.
- Zellner, A. (1988). Optimal information processing and Bayes's theorem. *The American Statistician, 42*.
