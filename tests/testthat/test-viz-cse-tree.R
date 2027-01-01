test_that("variational() pipe and dsl_set_inference work identically to vi()", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m_var <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> variational(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  m_vi <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> vi(S = 16)
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  tr_var <- dsl_translate(m_var, dat)
  tr_vi <- dsl_translate(m_vi, dat)
  expect_identical(tr_var$rules, tr_vi$rules)

  m_lat <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    u ~ normal(0, 1, dim = 2) |> latent()
    y ~ bernoulli(logit = theta[person] + u[item], observed = TRUE)
  })
  m_over <- dsl_set_inference(m_lat, u = list("variational", S = 16))
  expect_identical(dsl_translate(m_over, dat)$rules, tr_vi$rules)
})

test_that("ir_mermaid, ir_dot, and ir_plot render all views cleanly", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    b ~ normal(0, 2, dim = 2) |> laplace()
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  tr <- dsl_translate(m, dat)
  ir <- ir_compile(tr$code, dat)
  gp <- ir_outline(ir, rules = tr$rules)

  mm <- ir_mermaid(gp, view = "moral")
  expect_true(grepl("^flowchart TD", mm))
  expect_true(grepl("n_theta", mm) && grepl("n_b", mm) && grepl("n_y", mm))

  dt <- ir_dot(gp, view = "plan", rankdir = "LR")
  expect_true(grepl("digraph jaba_ir", dt))
  expect_true(grepl("rankdir=LR", dt))

  tf <- tempfile(fileext = ".png")
  on.exit(unlink(tf), add = TRUE)
  grDevices::png(tf, width = 640, height = 480)
  on.exit(grDevices::dev.off(), add = TRUE)
  res <- plot(gp, view = "moral")
  expect_true(is.list(res) && nrow(res$nodes) >= 4L)
})

test_that("the outline draws without the IR and does not carry it", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  m <- jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature(n_points = 7)
    b ~ normal(0, 2, dim = 2) |> laplace()
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  tr <- dsl_translate(m, dat)
  ir <- ir_compile(tr$code, dat)
  gp <- ir_outline(ir, rules = tr$rules)
  # The plan carries only the small table for drawing: after jaba has slimmed the IR, the plan must not keep the whole IR in
  # memory
  expect_null(gp$ir)
  expect_identical(gp$decl_order, ir$order)
  expect_identical(gp$var_dims$theta, ir$vars$theta$dims)

  gd <- ir_graph_data(gp, view = "moral")
  expect_s3_class(gd, "jaba_graph_data")
  expect_setequal(gd$nodes$id, c("theta", "b", "eta", "y"))
  expect_identical(gd$nodes$role[match(c("theta", "b", "eta", "y"), gd$nodes$id)], c("quadrature", "laplace", "determ", "obs"))
  # theta and b meet only in the declaration of y (through eta): the moral graph has this edge, the DAG does not
  moral <- gd$edges[gd$edges$kind == "moral", ]
  expect_identical(nrow(moral), 1L)
  expect_setequal(c(moral$from, moral$to), c("theta", "b"))
  expect_false(any(ir_graph_data(gp, view = "dag")$edges$kind == "moral"))
  # When deterministic nodes are not drawn, the edges pass through eta
  gd0 <- ir_graph_data(gp, view = "dag", show_determ = FALSE)
  expect_false("eta" %in% gd0$nodes$id)
  expect_setequal(gd0$edges$from[gd0$edges$to == "y"], c("theta", "b"))
  # Giving the IR directly also works
  expect_identical(ir_graph_data(ir, view = "dag")$nodes$id, ir_graph_data(gp, view = "dag")$nodes$id)
  # Unknowns whose treatment is not declared are outer parameters
  plain <- ir_graph_data(ir)$nodes
  expect_identical(plain$role[match(c("theta", "b"), plain$id)], c("outer", "outer"))
})

test_that("graph data from another package is drawn as given: own roles, colours and edge labels", {
  gd <- structure(list(
    nodes = data.frame(id = c("f 1", "v"), label = c("y ~\nbern", "a [5]\nsum out"), role = c("factor", "sum out"),
      shape = c("box", "ellipse"), fill = c("#E2E8F0", "#FEFCBF"), border = c("#1A202C", "#B7791F")),
    edges = data.frame(from = c("f 1", "f 1"), to = c("v", "v"), kind = c("changed", "dropped"), label = c("normal, changed", "")),
    view = "messages", title = "messages"), class = "jaba_graph_data")
  expect_identical(ir_graph_data(gd), gd)
  mm <- ir_mermaid(gd)
  expect_match(mm, "n_f_1 ==>|normal, changed| n_v", fixed = TRUE)
  expect_match(mm, "n_f_1 -.-> n_v", fixed = TRUE)
  expect_match(mm, "classDef sum_out fill:#FEFCBF,stroke:#B7791F", fixed = TRUE)
  dt <- ir_dot(gd)
  expect_match(dt, "label=\"normal, changed\", penwidth=2", fixed = TRUE)
  expect_match(dt, "fillcolor=\"#FEFCBF\", color=\"#B7791F\"", fixed = TRUE)
  tf <- tempfile(fileext = ".png")
  grDevices::png(tf, width = 640, height = 480)
  res <- tryCatch(ir_plot(gd), finally = grDevices::dev.off())
  unlink(tf)
  expect_identical(res$title, "messages")
})

test_that("plot() draws a graph with the statements and the treatments that print() shows", {
  dat <- list(y = c(0L, 1L, 1L, 0L, 1L, 0L), person = c(1L, 1L, 2L, 2L, 3L, 3L), item = c(1L, 2L, 1L, 2L, 1L, 2L))
  g <- jaba_graph(jaba_model({
    tau ~ half_normal(2)
    b ~ normal(0, tau, dim = 2)
    theta ~ normal(0, 1, dim = 3) |> latent()
    eta <- theta[person] - b[item]
    y ~ bernoulli(logit = eta) |> manifest()
  }), dat) |> integrate_out(b)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pic <- plot(g)
  label <- stats::setNames(pic$nodes$label, pic$nodes$id)
  expect_identical(label[["b"]], "b\nnormal(0, tau)\n2 values, integrated out")
  expect_identical(label[["tau"]], "tau\nhalf_normal(2)\n1 value")
  expect_identical(label[["y"]], "y\nbernoulli(logit = eta)\n6 values, observed")
  expect_setequal(paste(pic$edges$from, pic$edges$to), c("tau b", "theta eta", "b eta", "eta y"))
  short <- plot(g, show_determ = FALSE)
  expect_setequal(paste(short$edges$from, short$edges$to), c("tau b", "theta y", "b y"))
  expect_match(ir_dot(g), "n_tau -> n_b", fixed = TRUE)
})

test_that("plot(fit) draws the graph, and leaves the other pictures to the engine", {
  g <- jaba_graph(jaba_model({
    b ~ normal(0, 1, dim = 2)
    y ~ normal(b[i], 1) |> manifest()
  }), list(y = c(1, 2, 3), i = c(1L, 2L, 2L)))
  fit <- structure(list(), class = c("jaba_graph_fit", "with_plot"), jaba_graph = g, jaba_method = list(name = "own"))
  registerS3method("plot", "with_plot", function(x, type = "coef", ...) paste("engine", type), envir = asNamespace("jaba.graph"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_setequal(plot(fit)$nodes$id, c("b", "y"))
  expect_identical(plot(fit, "trace"), "engine trace")
  expect_identical(plot(fit, type = "coef"), "engine coef")
  class(fit)[2L] <- "without_plot"
  expect_error(plot(fit, "coef"), "use confint(fit)", fixed = TRUE)
})
