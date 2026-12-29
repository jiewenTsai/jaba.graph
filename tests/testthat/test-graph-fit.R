gdata <- function(N = 30, J = 4) c(list(N = N, J = J, y = rep(0:1, length.out = N * J)), as.list(expand.grid(person = seq_len(N), item = seq_len(J))), list(rater = rep(1:3, length.out = N * J), R = 3))
rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
raters <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sr ~ half_normal(1)
  r ~ normal(0, sr, dim = R)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item] - r[rater], observed = TRUE)
})
levels <- jaba_model({
  mb ~ normal(0, 3)
  b ~ normal(mb, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
ecm <- function(objective = "map", integral = NULL) graph_method("ecm", objective, integral)
says <- function(e) tryCatch({ e; "" }, error = conditionMessage)
# 引擎的替身：檢查過了就回傳模型
registerS3method("fit_graph", "jaba_method_ecm", function(method, g) graph_marked_model(g, method$integral), envir = asNamespace("jaba.graph"))
registerS3method("fit_graph", "jaba_method_gibbs", function(method, g) graph_marked_model(g, method$integral), envir = asNamespace("jaba.graph"))

test_that("an action gives a new graph and leaves the old one as it was", {
  g <- jaba_graph(rasch, gdata())
  m <- g |> integrate_out(theta)
  expect_length(g$actions, 0L)
  expect_length(m$actions, 1L)
  expect_match(paste(capture.output(print(m)), collapse = "\n"), "theta ~ normal(0, 1)  [30 values, integrated out]", fixed = TRUE)
  expect_false(any(grepl("integrated out", capture.output(print(g)))))
  d <- as.data.frame(m |> profile_out(b))
  expect_identical(d$treatment[match(c("b", "theta", "y"), d$node)], c("maximised", "integrated out", ""))
  expect_match(paste(capture.output(print(g |> cut_from(theta, y))), collapse = "\n"), "drawn without y", fixed = TRUE)
})

test_that("an action stops for a name it cannot use", {
  g <- jaba_graph(rasch, gdata())
  expect_error(integrate_out(g, thta), "no variable `thta`; it has b, theta", fixed = TRUE)
  expect_error(integrate_out(g, y), "`y` is observed", fixed = TRUE)
  expect_error(integrate_out(g, "theta"), "without quotes", fixed = TRUE)
  expect_error(integrate_out(g), "without quotes", fixed = TRUE)
  expect_error(g |> integrate_out(theta) |> profile_out(theta), "`theta` is already integrated out", fixed = TRUE)
  expect_error(g |> cut_from(theta, b), "`b` is not an observed variable", fixed = TRUE)
  expect_error(g |> profile_out(b) |> integrate_out(theta), "Run: g |> integrate_out(theta) |> profile_out(b)", fixed = TRUE)
})

test_that("fit() stops when the graph does not say how to treat a variable, and the printed lines run", {
  g <- jaba_graph(rasch, gdata())
  msg <- says(fit(g, ecm()))
  expect_match(msg, "does not say how to treat `b` (index item) and `theta` (index person)", fixed = TRUE)
  run <- sub(" *Run: ", "", grep("Run:", strsplit(msg, "\n")[[1]], value = TRUE))
  expect_length(run, 3L)
  for (code in run) expect_no_error(eval(parse(text = code)))
  g <- jaba_graph(raters, gdata()) |> integrate_out(theta)
  expect_match(says(fit(g, ecm())), "how to treat `r` (index rater)", fixed = TRUE)
  expect_no_match(says(fit(g, ecm())), "profile_out")
  expect_match(says(fit(g |> profile_out(r), ecm())), "`r` cannot be maximised together with its SD `sr`", fixed = TRUE)
  # 抽樣不用說
  expect_no_error(fit(jaba_graph(raters, gdata()), graph_method("gibbs")))
})

test_that("objective = \"ml\" stops when a maximised variable has no finite value", {
  g <- jaba_graph(rasch, gdata())
  expect_no_error(fit(g |> integrate_out(theta), ecm("ml")))
  expect_message(fit(g |> profile_out(b, theta), ecm()), "Maximised: `b` (index item), `theta` (index person)", fixed = TRUE)
  msg <- says(fit(g |> profile_out(b, theta), ecm("ml")))
  expect_match(msg, "`b` loses its distribution", fixed = TRUE)
  expect_match(msg, "integrate_out(theta), ecm(objective = \"ml\")", fixed = TRUE)
  h <- jaba_graph(levels, gdata()) |> integrate_out(theta)
  expect_match(says(fit(h |> profile_out(b), ecm("ml"))), "`mb` is no longer in the target, because `b` was maximised", fixed = TRUE)
  expect_no_error(fit(h |> integrate_out(b), ecm("ml")))
  expect_no_error(fit(h |> profile_out(b), ecm()))
})

test_that("each method says which actions it cannot use", {
  g <- jaba_graph(rasch, gdata())
  expect_match(says(fit(g |> profile_out(theta), graph_method("gibbs"))), "gibbs() cannot follow profile_out(theta)", fixed = TRUE)
  expect_match(says(fit(g |> cut_from(theta, y), ecm())), "only gibbs() can leave `y` out of the step for `theta`", fixed = TRUE)
  # condition_out() 要先固定一題，見 test-graph-origin.R
  one <- jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(replace(rep(NA, J), 1, 0))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_match(says(fit(jaba_graph(one, gdata()) |> condition_out(theta), graph_method("nuts"))), "cannot use the conditional likelihood", fixed = TRUE)
  expect_match(says(fit(g |> integrate_out(theta), graph_method("vi"))), "vi() is not open yet", fixed = TRUE)
  expect_match(says(fit(g |> integrate_out(theta), graph_method("nuts"))), "nuts() must also draw `theta`", fixed = TRUE)
  expect_error(fit(g, ecm(), 3), "the settings go inside the method", fixed = TRUE)
  expect_error(fit(g), "give a method", fixed = TRUE)
})

test_that("a variable that no data read is a prediction", {
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    ynew ~ normal(theta, 1, dim = N)
  })
  expect_match(says(fit(jaba_graph(m, gdata()) |> integrate_out(theta), ecm())), "`ynew` is a prediction", fixed = TRUE)
})

test_that("the integration methods reach the model", {
  g <- jaba_graph(rasch, gdata()) |> integrate_out(theta)
  expect_identical(fit(g, ecm(integral = quadrature(21)))$inference$theta[c("name", "args")], list(name = "quadrature", args = list(points = 21L)))
  expect_identical(fit(g, ecm(integral = list(theta = laplace())))$inference$theta$name, "laplace")
  expect_error(fit(g, ecm(integral = list(b = laplace()))), "`integral` names `b`, which is not integrated out", fixed = TRUE)
  expect_error(quadrature(2.5), "one whole number", fixed = TRUE)
  expect_error(grid(5, nodes = 1:3), "not both", fixed = TRUE)
  expect_identical(format(quadrature(41)), "quadrature(41)")
  expect_identical(format(laplace()), "laplace()")
})

test_that("NUTS needs discrete variables to be summed", {
  m <- jaba_model({
    p ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(c(.5, .5), dim = N)
    y ~ bernoulli(p[item, z[person]], observed = TRUE)
  })
  g <- jaba_graph(m, gdata())
  expect_match(says(fit(g, graph_method("nuts"))), "nuts() cannot draw `z`, because it is discrete.\n  Run: fit(g |> integrate_out(z), nuts())", fixed = TRUE)
})

test_that("a likelihood with a kink gets one grid when no method is written", {
  d <- c(list(N = 5, J = 3, y = rep(0:1, length.out = 15), t = seq(0, 1, length.out = 15)), as.list(expand.grid(person = 1:5, item = 1:3)))
  g <- function(m) integrate_out(jaba_graph(m, d), theta)
  plain <- g(jaba_model({
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person], observed = TRUE)
  }))
  expect_silent(expect_null(graph_default_grid(plain)))
  bent <- g(jaba_model({
    theta ~ normal(0, 1, dim = N)
    up <- pmax(theta, 0)
    y ~ bernoulli(logit = up[person], observed = TRUE)
  }))
  expect_message(how <- graph_default_grid(bent), "`theta` is integrated on one grid for everybody", fixed = TRUE)
  expect_identical(how$theta$name, "grid")
  expect_silent(expect_identical(graph_default_grid(bent, quadrature(21))$name, "quadrature"))
  absolute <- g(jaba_model({
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    t ~ asymmetric_laplace(theta[person], s, .5, observed = TRUE)
  }))
  expect_message(graph_default_grid(absolute), "has a kink", fixed = TRUE)
})

test_that("a bifactor model is integrated on one grid", {
  d <- list(N = 20, J = 6, D = 2, person = rep(1:20, 6), item = rep(1:6, each = 20), y = rep(0:1, 60), x = seq(-1, 1, length.out = 20))
  d$block <- rep(1:2, each = 3)[d$item]
  m <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    u ~ normal(0, 1, dim = c(N, D))
    y ~ bernoulli(logit = theta[person] + .8 * u[person, block] - b[item], observed = TRUE)
  })
  g <- jaba_graph(m, d) |> integrate_out(theta, u)
  expect_message(how <- graph_default_grid(g), "because one is inside the other (a bifactor or two-level model): integral = grid()", fixed = TRUE)
  expect_identical(vapply(how, `[[`, "", "name"), c(theta = "grid", u = "grid"))
  expect_silent(graph_default_grid(g, list(theta = quadrature(9), u = quadrature(9))))
  # 兩個每人一個值的變數不是雙因子
  two <- jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    z ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] + x[person] * z[person] - b[item], observed = TRUE)
  })
  expect_silent(expect_null(graph_default_grid(jaba_graph(two, d) |> integrate_out(theta, z))))
})

test_that("a method without a number of nodes leaves it to the engine", {
  expect_identical(unname(jaba.graph:::graph_mark(quadrature())), list("quadrature"))
  expect_identical(unname(jaba.graph:::graph_mark(grid())), list("grid"))
  expect_identical(jaba.graph:::graph_mark(quadrature(21)), list("quadrature", points = 21L))
  expect_identical(jaba.graph:::graph_mark(grid(3)), list("grid", nodes = c(-7, 0, 7)))
})
