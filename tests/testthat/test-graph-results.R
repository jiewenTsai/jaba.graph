# 引擎的替身：回傳固定的數字，只查規則
rd <- c(list(N = 30, J = 4, y = rep(0:1, length.out = 120)), as.list(expand.grid(person = 1:30, item = 1:4)))
rm1 <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
rm2 <- jaba_model({
  a ~ lognormal(0, .5, dim = J)
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
})
res <- function(g, name, ...) graph_fit_result(structure(list(), class = "fake_fit"), g, graph_method(name, ...))
for (f in c("logLik", "vcov", "anova", "AIC", "BIC")) registerS3method(f, "fake_fit", function(object, ...) "ran")
says <- function(e) tryCatch({ suppressMessages(e); "" }, error = conditionMessage)
g <- jaba_graph(rm1, rd)
m <- g |> integrate_out(theta)

test_that("a fit with everything in place gives its results", {
  f <- res(m, "ecm", "ml")
  expect_identical(logLik(f), "ran")
  expect_identical(vcov(f), "ran")
  expect_identical(suppressMessages(AIC(f)), "ran")
  expect_identical(anova(f), "ran")
  expect_message(AIC(res(m, "ecm", "map")), "does not include the priors")
  expect_identical(vcov(res(g, "gibbs")), "ran")
})

test_that("no likelihood without a maximum, or after a cut", {
  expect_match(says(logLik(res(g, "gibbs"))), "logLik() needs a maximum, and gibbs() does not give one", fixed = TRUE)
  expect_match(says(logLik(res(m, "gibbs"))), "Run: logLik(fit(g |> integrate_out(theta), ecm(objective = \"ml\")))", fixed = TRUE)
  expect_match(says(AIC(res(g |> cut_from(theta, y), "gibbs"))), "`theta` was drawn without `y`", fixed = TRUE)
  expect_match(says(anova(res(m, "ecm", "map"))), "Run: anova(fit(g |> integrate_out(theta), ecm(objective = \"ml\")))", fixed = TRUE)
})

test_that("no likelihood and no standard errors when values of single persons were maximised", {
  j <- res(g |> profile_out(theta, b), "ecm", "map")
  for (f in list(logLik, AIC, BIC, vcov)) expect_match(says(f(j)), "`b` (index item) and `theta` (index person) were both maximised", fixed = TRUE)
  # b 積掉、a 取最大：同一欄，從圖分不出來
  h <- res(jaba_graph(rm2, rd) |> integrate_out(theta, b), "ecm", "ml")
  expect_match(says(vcov(h)), "cannot tell whether `a` has enough data per value: `b` has the same index", fixed = TRUE)
  expect_match(says(vcov(h)), "Run: vcov(fit(g, gibbs()))", fixed = TRUE)
  expect_match(says(logLik(h)), "integrate_out(theta), ecm(objective = \"ml\")", fixed = TRUE)
})

test_that("fits with different targets or data are not compared", {
  f <- res(m, "ecm", "ml")
  m2 <- jaba_graph(rm2, rd) |> integrate_out(theta)
  expect_identical(suppressMessages(AIC(f, res(m2, "ecm", "ml"))), "ran")
  expect_match(says(AIC(f, res(m2, "ecm", "map"))), "objective = \"ml\" and the other \"map\"", fixed = TRUE)
  expect_match(says(AIC(f, res(g |> integrate_out(b), "ecm", "ml"))), "was maximised in one fit and integrated out in the other", fixed = TRUE)
  held <- jaba_graph(jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(b0)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  }), c(rd, list(b0 = c(0, NA, NA, NA))))
  expect_match(says(AIC(f, res(held |> condition_out(theta), "ecm", "ml"))), "`theta` is conditioned out in only one", fixed = TRUE)
  expect_match(says(AIC(f, res(m2, "ecm", "ml", laplace()))), "The Laplace error changes AIC.", fixed = TRUE)
  d2 <- rd
  d2$y <- rev(rd$y)
  expect_match(says(AIC(f, res(jaba_graph(rm1, d2) |> integrate_out(theta), "ecm", "ml"))), "use different data", fixed = TRUE)
})
