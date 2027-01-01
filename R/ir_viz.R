# The picture of a jaba_graph(): a table of nodes and one of edges, written as Mermaid text, as Graphviz text, or drawn with
# base R

# The nodes, statements and labels are those of the tree that print() prints
# layers: how each variable is solved this time (fit_layers()); if given, color by layer and write one more line
graph_picture <- function(g, show_determ = TRUE, layers = NULL) {
  nodes <- g$nodes
  rows <- lapply(nodes, \(x) {
    s <- graph_size(g)[[x$name]]
    formula <- paste(trimws(deparse(x$rhs, width.cutoff = 500L)), collapse = " ")
    role <- if (x$observed || s$observed > 0L) "observed" else if (x$op == "<-") "computed" else if (!is.null(x$mark)) "latent" else "parameter"
    k <- match(x$name, layers$var)
    how <- if (!is.na(k)) layers$how[k]
    if (!is.na(k) && !is.na(layers$layer[k])) role <- switch(layers$layer[k], theta = "latent", parameters = "parameter", hyper = "hyperparameter")
    tag <- gsub("^ *\\[|\\]$", "", graph_tag(g, x))
    if (!is.na(k)) tag <- sub(", integrated out", "", tag, fixed = TRUE)
    look <- switch(role, observed = c("#1F2937", "#1F2937"), computed = c("#FFFFFF", "#9CA3AF"), hyperparameter = c("#D5EFDD", "#2F855A"),
      parameter = c("#FFFFFF", "#2B6CB0"), c("#FBDCC6", "#C2410C"))
    says <- strwrap(formula, 28L)
    note <- paste(c(says, if (!is.null(how)) strwrap(how, 28L), tag), collapse = "\n")
    data.frame(id = x$name, label = paste(x$name, note, sep = "\n"), note = note, role = role,
      n_formula = length(says), dim = paste(s$dim, collapse = "x"), dist = if (is.call(x$rhs)) deparse1(x$rhs[[1L]]) else "",
      shape = switch(role, observed = "square", computed = "dashed", hyperparameter = "triangle", "circle"), fill = look[1L], border = look[2L], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, unname(rows))
  computed <- out$id[out$role == "computed"]
  # When computed variables are not drawn, connect directly to those that they read
  parents <- function(v) {
    p <- graph_kids(g, nodes[[v]])
    if (show_determ) p else unique(unlist(lapply(p, \(k) if (k %in% computed) parents(k) else k)))
  }
  if (!show_determ) out <- out[!out$id %in% computed, , drop = FALSE]
  edges <- do.call(rbind, lapply(out$id, \(v) {
    p <- parents(v)
    if (length(p)) data.frame(from = p, to = v, stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  structure(list(nodes = out, edges = edges %||% data.frame(from = character(), to = character())), class = "jaba_graph_data")
}

ir_viz_id <- function(x) sprintf("n_%s", gsub("[^A-Za-z0-9_]", "_", x))

ir_graph_data <- function(x, show_determ = TRUE) {
  if (inherits(x, "jaba_graph_data")) return(x)
  if (!inherits(x, "jaba_graph")) stop("jaba.graph: the pictures are made from a graph of jaba_graph()", call. = FALSE)
  graph_picture(x, show_determ)
}

# Mermaid has no dashed or triangular node: computed variables get a dashed border, hyperparameters a trapezium
ir_mermaid <- function(x, direction = c("TD", "LR"), show_determ = TRUE) {
  direction <- match.arg(direction)
  gd <- ir_graph_data(x, show_determ)
  nodes <- gd$nodes
  id <- ir_viz_id(nodes$id)
  label <- gsub("\"", "'", gsub("\n", "<br/>", nodes$label, fixed = TRUE), fixed = TRUE)
  form <- c(circle = "%s([\"%s\"])", triangle = "%s[/\"%s\"\\]", square = "%s[\"%s\"]", dashed = "%s[\"%s\"]")[nodes$shape]
  first <- !duplicated(nodes$role)
  paste(c(sprintf("flowchart %s", direction),
    paste0("  ", sprintf(form, id, label), ":::", nodes$role),
    sprintf("  %s --> %s", ir_viz_id(gd$edges$from), ir_viz_id(gd$edges$to)),
    sprintf("  classDef %s fill:%s,stroke:%s,color:%s%s", nodes$role, nodes$fill, nodes$border, node_ink(nodes$role),
      ifelse(nodes$shape == "dashed", ",stroke-dasharray: 4 2", ""))[first]), collapse = "\n")
}

# The text inside a node: white on the dark observed ones
node_ink <- function(role) ifelse(role == "observed", "#FFFFFF", "#111827")

ir_dot <- function(x, rankdir = c("TB", "LR"), show_determ = TRUE) {
  rankdir <- match.arg(rankdir)
  gd <- ir_graph_data(x, show_determ)
  nodes <- gd$nodes
  # Only the name goes inside the node; the other text goes beside it
  note <- gsub("\"", "'", gsub("\n", "\\l", paste0(nodes$note, "\n"), fixed = TRUE), fixed = TRUE)
  paste(c("digraph jaba_graph {",
    sprintf("  rankdir=%s;", rankdir),
    "  node [fontname=\"Helvetica\", fontsize=10, style=\"filled\"];",
    "  edge [fontname=\"Helvetica\", fontsize=9];",
    sprintf("  %s [label=\"%s\", xlabel=\"%s\", shape=%s, fixedsize=true, width=0.45, height=0.45, fillcolor=\"%s\", color=\"%s\", fontcolor=\"%s\"];",
      ir_viz_id(nodes$id), nodes$id, note, ifelse(nodes$shape == "dashed", "box, style=\"filled,dashed\"", nodes$shape), nodes$fill, nodes$border,
      node_ink(nodes$role)),
    sprintf("  %s -> %s;", ir_viz_id(gd$edges$from), ir_viz_id(gd$edges$to)),
    "}"), collapse = "\n")
}

# Coordinates of a topological layered layout with zero external dependencies
ir_layout_layered <- function(nodes, edges) {
  n <- nrow(nodes)
  if (n == 0L) return(data.frame(x = numeric(), y = numeric(), layer = integer()))
  ids <- nodes$id
  layer <- rep(1L, n)
  names(layer) <- ids
  for (iter in seq_len(n)) {
    changed <- FALSE
    for (k in seq_len(nrow(edges))) {
      u <- edges$from[k]; v <- edges$to[k]
      if (layer[[v]] <= layer[[u]]) {
        layer[[v]] <- layer[[u]] + 1L
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  # Every node goes as low as possible, right above the nodes it affects, so that fewer lines cross layers and no line runs
  # through other nodes
  for (v in ids[order(-layer)]) if (any(edges$from == v)) layer[[v]] <- min(layer[edges$to[edges$from == v]]) - 1L
  # Observed nodes are aligned at the bottom layer
  max_l <- max(layer)
  if (any(nodes$role == "observed")) {
    layer[nodes$id[nodes$role == "observed"]] <- max(max_l, 2L)
    max_l <- max(layer)
  }
  x <- numeric(n)
  y <- numeric(n)
  slot <- vector("list", max_l)
  # The spacing is the same in every row, and each row is centred as a whole
  widest <- max(tabulate(layer))
  place <- \(k) 0.5 + (seq_len(k) - (k + 1) / 2) / widest
  for (lv in seq_len(max_l)) {
    idx <- which(layer == lv)
    slot[[lv]] <- idx
    x[idx] <- place(length(idx))
    y[idx] <- if (max_l == 1L) 0.5 else 1 - (lv - 1) / (max_l - 1)
  }
  # Fewer crossings: sort each layer by the mean x of its neighbours, sweeping down (looking at parents) and then up
  # (looking at children), for two rounds
  nb_mean <- function(id, down) {
    nb <- if (down) edges$from[edges$to == id] else edges$to[edges$from == id]
    if (length(nb) == 0L) NA_real_ else mean(x[match(nb, ids)])
  }
  if (nrow(edges) > 0L && max_l > 1L) {
    for (sweep in 1:4) {
      down <- sweep %% 2L == 1L
      for (lv in if (down) seq.int(2L, max_l) else seq.int(max_l - 1L, 1L)) {
        idx <- slot[[lv]]
        if (length(idx) < 2L) next
        score <- vapply(ids[idx], nb_mean, numeric(1), down = down)
        score[is.na(score)] <- x[idx][is.na(score)]
        idx <- idx[order(score, x[idx])]
        slot[[lv]] <- idx
        x[idx] <- place(length(idx))
      }
    }
  }
  data.frame(x = x, y = y, layer = as.integer(layer))
}

# One shape per layer: data a square, latent variables a filled circle, parameters an open circle, hyperparameters a
# triangle, computed ones a dashed box. r is in inches, inch is the length of one inch on the plot
draw_shape <- function(x, y, r, shape, fill, border, inch) {
  at <- switch(shape,
    circle = seq(0, 2 * pi, length.out = 61L)[-1L], triangle = pi / 2 + seq(0, 2) * 2 * pi / 3,
    (seq(0, 3) + 0.5) * pi / 2)
  # The shapes look equally large. The triangle moves down a little, so that the name is where it is wide
  size <- r * switch(shape, circle = 1, triangle = 1.5, 1.25)
  low <- if (shape == "triangle") 0.2 * r else 0
  graphics::polygon(x + size * cos(at) * inch[1L], y + (size * sin(at) + low) * inch[2L], col = fill, border = border, lwd = 1.6,
    lty = if (shape == "dashed") 2 else 1)
}

# Drawing small nodes: only the symbol goes inside the shape; the distribution and the treatment are written beside it.
# Text goes on the left in the left half and on the right in the right half, to avoid the lines in the middle
draw_beside <- function(nodes, edges, main = NULL) {
  old_par <- graphics::par(mar = c(0.2, 0.2, if (is.null(main)) 0.2 else 2, 0.2))
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::plot.new()
  if (!is.null(main)) graphics::title(main = main, cex.main = 1.05)
  # The nodes are lowered towards their children, then the observed ones go to the bottom layer
  pos <- ir_layout_layered(nodes, edges)
  gap <- 1 / (max(tabulate(pos$layer)) + 1)
  x <- 0.5 + (pos$x - 0.5) * gap * max(tabulate(pos$layer)); y <- pos$y
  # All sizes are first computed in inches: the circles, the size of the text, and how much room the text of the top and
  # bottom rows needs
  size <- graphics::par("pin")
  r <- min(0.21, 0.15 * size[2L] / max(pos$layer))
  fits <- graphics::strwidth(nodes$id, cex = 0.9, units = "inches") < 1.8 * r
  words <- strsplit(ifelse(fits, nodes$note, nodes$label), "\n", fixed = TRUE)
  room <- gap * size[1L] - 2 * r - 0.2
  cex <- min(0.8, room / max(graphics::strwidth(unlist(words), units = "inches")))
  if (cex < 0.45) {  # text that is too small to read is better left out
    message("plot(): the window is too small for the formulas, so it shows the names only. Make it larger, or use print().")
    words <- lapply(seq_along(words), \(i) if (fits[i]) character() else nodes$id[i])
    cex <- 0.6
  }
  line <- 0.19 * cex / 0.8
  top <- max(1.4 * r, max(lengths(words)[y == max(y)]) * line / 2) + 0.06
  low <- max(1.4 * r, max(lengths(words)[y == min(y)]) * line) + 0.42
  unit <- 1 / max(size[2L] - top - low, 0.3 * size[2L])
  graphics::plot.window(xlim = c(0, 1), ylim = c(-low * unit, 1 + top * unit), xaxs = "i", yaxs = "i")
  # The length of one inch on the plot, so that circles are round
  inch <- c(diff(graphics::par("usr")[1:2]), diff(graphics::par("usr")[3:4])) / size
  side <- ifelse(x < 0.5 - 1e-9, -1, 1)
  a <- match(edges$from, nodes$id); b <- match(edges$to, nodes$id)
  for (k in seq_along(a)) {
    d <- (c(x[b[k]], y[b[k]]) - c(x[a[k]], y[a[k]])) / inch
    d <- d / sqrt(sum(d^2)) * (1.3 * r + 0.03) * inch
    graphics::arrows(x[a[k]] + d[1L], y[a[k]] + d[2L], x[b[k]] - d[1L], y[b[k]] - d[2L], length = 0.07, angle = 20, col = "#6B7280", lwd = 1.3)
  }
  for (i in seq_along(x)) draw_shape(x[i], y[i], r, nodes$shape[i], nodes$fill[i], nodes$border[i], inch)
  graphics::text(x[fits], y[fits], nodes$id[fits], cex = 0.9, col = node_ink(nodes$role)[fits])
  step <- line * inch[2L]
  for (i in seq_along(x)) {
    # If a line comes in on the side of the text, move the text down; if a line goes out there, move it up
    beside <- \(from, to) any((x[to[from == i]] - x[i]) * side[i] > 1e-9)
    move <- if (y[i] <= 0) -0.5 else beside(a, b) - beside(b, a)
    n <- length(words[[i]])
    if (n == 0L) next
    at <- y[i] + ((n + 1) / 2 - seq_len(n) + move * (n - 1) / 2) * step
    # A white background, so that passing lines do not run through the text
    from <- x[i] + side[i] * (1.35 * r + 0.07) * inch[1L]
    graphics::rect(from, min(at) - step / 2, from + side[i] * max(graphics::strwidth(words[[i]], cex = cex, font = 2L)), max(at) + step / 2, col = "#FFFFFF", border = NA)
    graphics::text(from, at, words[[i]], adj = c(if (side[i] > 0) 0 else 1, 0.5), cex = cex,
      col = ifelse(seq_len(n) <= nodes$n_formula[i] + !fits[i], "#111827", "#4B5563"), font = if (fits[i]) 1L else c(2L, rep(1L, n - 1L)))
  }
  first <- which(!duplicated(nodes$role))
  small <- min(0.8, 0.8 * 0.96 * size[1L] / sum(graphics::strwidth(nodes$role[first], cex = 0.8, units = "inches") + 0.42))
  wide <- graphics::strwidth(nodes$role[first], cex = small) + 0.42 * inch[1L] * small / 0.8
  at <- 0.5 - sum(wide) / 2 + cumsum(c(0, wide[-length(wide)]))
  low <- graphics::par("usr")[3L] + 0.16 * inch[2L]
  for (k in seq_along(first)) {
    draw_shape(at[k] + 0.08 * inch[1L], low, 0.07 * small / 0.8, nodes$shape[first[k]], nodes$fill[first[k]], nodes$border[first[k]], inch)
    graphics::text(at[k] + 0.2 * inch[1L] * small / 0.8, low, nodes$role[first[k]], adj = c(0, 0.5), cex = small, col = "#4B5563")
  }
}

ir_plot <- function(x, engine = c("base", "DiagrammeR"), show_determ = TRUE, main = NULL, ...) {
  engine <- match.arg(engine)
  gd <- ir_graph_data(x, show_determ)
  if (engine == "DiagrammeR") {
    if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
      stop("jaba.graph: engine = \"DiagrammeR\" requires the DiagrammeR package", call. = FALSE)
    }
    print(DiagrammeR::grViz(ir_dot(gd), ...))
  } else {
    draw_beside(gd$nodes, gd$edges, main)
  }
  invisible(gd)
}

#' @param show_determ `FALSE` leaves out the variables that are computed from others.
#' @param type For a fit: `"graph"` (default), or a picture that the engine draws, `"coef"` or `"trace"`.
#' @details `plot()` draws the same graph: one node for each statement, with the numbers that it holds and what an operation such as
#'   `integrate_out()` does to it. `ir_dot()` gives it as Graphviz text and `ir_mermaid()` as Mermaid text.
#' @rdname jaba_graph
#' @export
plot.jaba_graph <- function(x, show_determ = TRUE, ...) ir_plot(x, show_determ = show_determ, ...)

#' @details `plot()` of a fit draws the graph again, with one shape for each layer, and says for each variable what the method did with it:
#'   integrated, on how many nodes, drawn, or one point.
#' @rdname jaba_graph
#' @export
plot.jaba_graph_fit <- function(x, type = c("graph", "coef", "trace"), show_determ = TRUE, ...) {
  type <- match.arg(type)
  if (type == "graph") return(ir_plot(graph_picture(graph_of(x), show_determ, fit_layers(x)), ...))
  engine <- setdiff(class(x), "jaba_graph_fit")
  if (!any(vapply(engine, \(k) !is.null(utils::getS3method("plot", k, optional = TRUE)), NA))) {
    stop(sprintf("plot(fit, \"%s\") is for fits of ecm() and gibbs(). For %s() use confint(fit), or plot(fit) for the graph", type, method_of(x)$name),
      call. = FALSE)
  }
  NextMethod()
}

#' @rdname fit_values
#' @details `fit_layers()` says what the method did with each variable: a data frame with `var`, `layer` (`"theta"`, `"parameters"`,
#'   `"hyper"`, or `NA` for a method without layers) and `how`. `NULL`: the method does not say.
#' @export
fit_layers <- function(f) UseMethod("fit_layers")

#' @exportS3Method
fit_layers.jaba_graph_fit <- function(f) NextMethod()

#' @exportS3Method
fit_layers.default <- function(f) NULL
