# 統一計算圖／因子圖視覺化：Mermaid、Graphviz DOT 與零外部依賴 base R 繪圖
# 一次服務 jaba、jaba.torch、jaba、jaba.code 四個前端。

# 畫圖要的小表：每個敘述的目標、分配、直接讀到與展開後讀到的變數，和每個變數放在哪一層。不夾帶 IR，引擎把 IR 瘦身以後還畫得出來
ir_outline <- function(ir, rules = list()) {
  est <- ir_unknown_vars(ir)
  dt <- ir_determ_templates(ir)
  targets <- vapply(ir$decls, `[[`, "", "target")
  decls <- vector("list", length(ir$decls))
  for (k in ir$order) {
    d <- ir$decls[[k]]
    rhs <- if (identical(d$type, "stoch")) as.list(d$rhs)[-1L] else list(d$rhs)
    rhs <- rhs[!startsWith(names(rhs) %||% rep("", length(rhs)), ".")]
    reads <- \(e) setdiff(unique(unlist(lapply(e, all.vars))), d$index_names)
    trans <- reads(lapply(rhs, \(e) ir_inline_expr(ir, e, templates = dt$templates, expand_ranges = FALSE)))
    # 分段定義的決定性變數不能代入，改接它自己讀到的
    for (v in intersect(trans, dt$piecewise)) trans <- union(trans, unlist(lapply(decls[targets == v], `[[`, "trans_vars")))
    decls[[k]] <- list(target = d$target, type = d$type, dist = d$dist, direct_vars = reads(rhs), trans_vars = trans)
  }
  rule <- vapply(stats::setNames(nm = est), \(v) if (is.list(rules[[v]])) rules[[v]]$rule else rules[[v]] %||% "outer", "")
  layer <- c(quadrature = "quadrature", grid = "quadrature", sr = "quadrature", enumerate = "enumerate", sum = "enumerate",
    marginalize = "enumerate", laplace = "laplace", random = "laplace", vi = "vi")
  role <- ifelse(rule %in% names(layer), layer[rule], "outer")
  # 變分的共用效果和 laplace() 的一樣是中間層
  shared <- est[role == "vi" & est %in% ir$layer$vars$random]
  structure(list(
    decl_order = ir$order,
    decls = decls,
    var_dims = lapply(ir$vars, `[[`, "dims"),
    n_held = lengths(ir$held),
    est_vars = est,
    data_vars = names(ir$vars)[vapply(ir$vars, `[[`, NA, "data")],
    buckets = c(lapply(stats::setNames(nm = c("outer", "laplace", "quadrature", "enumerate", "vi")), \(r) est[role == r]),
      list(psi = c(est[role == "laplace"], shared)))
  ), class = "jaba_outline")
}

ir_outline_of <- function(x) {
  if (inherits(x, "jaba_outline")) return(x)
  if (is.list(x)) {
    if (!is.null(x$outline)) return(x$outline)
    if (!is.null(x$decls) && !is.null(x$vars)) {
      layers <- c(sr = "quadrature", random = "laplace", marginalize = "enumerate")
      rules <- unlist(lapply(names(layers), \(l) sapply(x$layer$vars[[l]], \(v) layers[[l]])))
      return(ir_outline(x, as.list(rules)))
    }
    for (part in x[intersect(c("model", "meta", "ir"), names(x))]) if (is.list(part)) return(ir_outline_of(part))
  }
  stop("jaba.graph: expected a compiled model: the result of ir_compile(), of ir_outline(), or a model of an engine", call. = FALSE)
}

#' Extract structured node and edge tables for visualizing an IR graph
#'
#' @param x A compiled model of ir_compile(), its `ir_outline()`, or a compiled model from
#'   `jaba`, `jaba.torch`, or `jaba`.
#' @param view One of `"plan"` (DAG colored by inference layer, default),
#'   `"dag"` (raw stochastic/deterministic/observed dependency DAG), or
#'   `"moral"` (adds dashed moral-graph edges between co-occurring parents).
#' @param show_determ Include deterministic intermediate nodes (default `TRUE`).
#' @return A list with `nodes`, `edges` and `view`. `nodes$n_fixed` is the number of elements
#'   held by `fix()`; the label says so too. The copy of the fixed values that counts as data (`fix(as_data = TRUE)`) is an
#'   observed node of its own, `<name>_fixed`.
#' @export
ir_graph_data <- function(x, view = c("plan", "dag", "moral"), show_determ = TRUE) {
  view <- match.arg(view)
  # 已經建好的圖資料（例如 jaba.code 的訊息圖）直接畫，不再從 IR 重建
  if (inherits(x, "jaba_graph_data")) return(x)
  if (inherits(x, "jaba_graph")) return(graph_picture(x, show_determ))
  gp <- ir_outline_of(x)
  decls <- gp$decls
  ord <- gp$decl_order

  est <- gp$est_vars
  bkt <- gp$buckets
  psi_vars <- bkt$psi %||% bkt$laplace %||% character()
  quad_vars <- bkt$quadrature %||% character()
  enum_vars <- bkt$enumerate %||% character()
  vi_vars <- bkt$vi %||% character()
  outer_vars <- bkt$outer %||% character()

  # 每個宣告目標彙整成一個圖節點
  targets <- unique(vapply(decls[ord], `[[`, character(1), "target"))
  def_by_var <- split(seq_along(decls), vapply(decls, `[[`, character(1), "target"))

  node_rows <- list()
  for (v in targets) {
    ks <- def_by_var[[v]]
    types <- unique(vapply(decls[ks], `[[`, character(1), "type"))
    is_det <- all(types == "determ")
    if (is_det && !isTRUE(show_determ)) next
    dists <- unique(vapply(decls[ks], \(d) d$dist %||% "", character(1)))
    dists <- dists[!is.na(dists) & nzchar(dists)]
    dims <- gp$var_dims[[v]]
    dim_txt <- if (length(dims) == 0L || (length(dims) == 1L && dims == 1L)) "1" else paste(dims, collapse = "x")
    is_obs <- v %in% gp$data_vars && !is_det
    role <- if (is_det) {
      "determ"
    } else if (is_obs) {
      "obs"
    } else if (v %in% enum_vars) {
      "enumerate"
    } else if (v %in% setdiff(vi_vars, psi_vars)) {
      "variational"
    } else if (v %in% quad_vars) {
      "quadrature"
    } else if (v %in% intersect(vi_vars, psi_vars)) {
      "psi_cvi"
    } else if (v %in% psi_vars) {
      "laplace"
    } else if (v %in% outer_vars) {
      "outer"
    } else {
      "stoch"
    }
    # fix() 的元素：全部固定的變數標 fixed，部分固定的標個數
    n_held <- if (v %in% names(gp$n_held)) gp$n_held[[v]] else 0L
    n_all <- prod(c(1L, dims))
    lbl <- if (is_det) {
      sprintf("%s [%s]\n%s", v, dim_txt, if (n_held > 0L && n_held == n_all) "fixed" else "determ")
    } else if (length(dists) > 0L) {
      sprintf("%s [%s]\n%s", v, dim_txt, paste(dists, collapse = "/"))
    } else {
      sprintf("%s [%s]", v, dim_txt)
    }
    if (n_held > 0L && n_held < n_all) lbl <- sprintf("%s, %d of %d fixed", lbl, n_held, n_all)
    if (view != "dag" && role %in% c("quadrature", "laplace", "psi_cvi", "variational", "enumerate", "outer")) {
      badge <- switch(role,
        quadrature = "quad",
        laplace = "laplace",
        psi_cvi = "psi:cvi",
        variational = "variational",
        enumerate = "enum",
        outer = "outer"
      )
      lbl <- paste0(lbl, " (", badge, ")")
    }
    node_rows[[length(node_rows) + 1L]] <- data.frame(
      id = v, label = lbl, role = role, dim = dim_txt,
      dist = paste(dists, collapse = "/"), n_fixed = n_held,
      stringsAsFactors = FALSE
    )
  }
  nodes <- if (length(node_rows) > 0L) do.call(rbind, node_rows) else {
    data.frame(id = character(), label = character(), role = character(), dim = character(), dist = character(), n_fixed = integer(),
      stringsAsFactors = FALSE)
  }
  keep_ids <- nodes$id

  # DAG 邊：若 show_determ = FALSE，則穿透決定性中介節點（使用 gp$decls[[k]]$trans_vars）
  e_from <- character()
  e_to <- character()
  e_kind <- character()
  for (k in ord) {
    tgt <- decls[[k]]$target
    if (!tgt %in% keep_ids) next
    ps <- if (isTRUE(show_determ)) gp$decls[[k]]$direct_vars else gp$decls[[k]]$trans_vars
    ps <- setdiff(intersect(ps, keep_ids), tgt)
    if (length(ps) > 0L) {
      e_from <- c(e_from, ps)
      e_to <- c(e_to, rep(tgt, length(ps)))
      e_kind <- c(e_kind, rep("dag", length(ps)))
    }
  }

  # 道德圖邊：同一個作用中的隨機宣告裡碰在一起的未知變數（宣告的目標加上它展開後讀到的變數）
  if (view == "moral") {
    mv <- intersect(est, keep_ids)
    for (k in seq_along(decls)) {
      if (!identical(decls[[k]]$type, "stoch")) next
      hit <- intersect(mv, c(decls[[k]]$target, decls[[k]]$trans_vars))
      if (length(hit) < 2L) next
      pr <- utils::combn(hit, 2L)
      for (j in seq_len(ncol(pr))) {
        a <- pr[1L, j]; b <- pr[2L, j]
        if (!any((e_from == a & e_to == b) | (e_from == b & e_to == a))) {
          e_from <- c(e_from, a)
          e_to <- c(e_to, b)
          e_kind <- c(e_kind, "moral")
        }
      }
    }
  }

  edges <- if (length(e_from) > 0L) {
    df <- data.frame(from = e_from, to = e_to, kind = e_kind, stringsAsFactors = FALSE)
    df[!duplicated(paste(df$from, df$to, df$kind, sep = "\r")), , drop = FALSE]
  } else {
    data.frame(from = character(), to = character(), kind = character(), stringsAsFactors = FALSE)
  }
  rownames(edges) <- NULL
  rownames(nodes) <- NULL

  structure(list(
    nodes = nodes,
    edges = edges,
    view = view
  ), class = "jaba_graph_data")
}

# jaba_graph() 的圖：節點、敘述和標示都和 print() 印的樹相同，只是換成畫的
# layers：這次怎麼解每個變數（fit_layers()），給了就照層上色，並多寫一行
graph_picture <- function(g, show_determ = TRUE, layers = NULL) {
  nodes <- g$nodes
  rows <- lapply(nodes, \(x) {
    s <- graph_size(g)[[x$name]]
    formula <- paste(trimws(deparse(x$rhs, width.cutoff = 500L)), collapse = " ")
    treated <- graph_treatment(g, x$name)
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
      n_formula = length(says), dim = paste(s$dim, collapse = "x"), dist = if (is.call(x$rhs)) deparse1(x$rhs[[1L]]) else "", n_fixed = 0L,
      shape = switch(role, observed = "square", computed = "dashed", hyperparameter = "triangle", "circle"), fill = look[1L], border = look[2L], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, unname(rows))
  computed <- out$id[out$role == "computed"]
  # 不畫算出來的變數時，直接連到它讀的那些
  parents <- function(v) {
    p <- graph_kids(g, nodes[[v]])
    if (show_determ) p else unique(unlist(lapply(p, \(k) if (k %in% computed) parents(k) else k)))
  }
  if (!show_determ) out <- out[!out$id %in% computed, , drop = FALSE]
  edges <- do.call(rbind, lapply(out$id, \(v) {
    p <- parents(v)
    if (length(p)) data.frame(from = p, to = v, kind = "dag", stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  structure(list(nodes = out, edges = edges %||% data.frame(from = character(), to = character(), kind = character()),
    view = "dag", title = ""), class = "jaba_graph_data")
}

ir_viz_id <- function(x) paste0("n_", gsub("[^A-Za-z0-9_]", "_", x))

# 每個節點的形狀與顏色：先照角色給預設，`nodes` 自己帶 shape、fill、border 欄位時以它為準。
# 這樣別的套件（jaba.code 的訊息圖）可以用自己的角色，三個輸出函數不必認得那些角色。
# 形狀：box、rounded、ellipse、diamond、hexagon、double。
ir_viz_node_style <- function(nodes) {
  shape_of <- c(outer = "box", quadrature = "ellipse", variational = "ellipse", laplace = "rounded",
    psi_cvi = "rounded", enumerate = "hexagon", determ = "diamond", obs = "double", stoch = "box")
  fill_of <- c(outer = "#E8F1FA", quadrature = "#E6FFFA", variational = "#FAF5FF", laplace = "#FFF5F5",
    psi_cvi = "#FEFCBF", enumerate = "#EDF2F7", determ = "#F7FAFC", obs = "#E2E8F0", stoch = "#FFFFFF")
  bord_of <- c(outer = "#2B6CB0", quadrature = "#2C7A7B", variational = "#6B46C1", laplace = "#C53030",
    psi_cvi = "#B7791F", enumerate = "#4A5568", determ = "#718096", obs = "#1A202C", stoch = "#4A5568")
  pick <- function(tab, col, default) {
    out <- unname(tab[nodes$role])
    out[is.na(out)] <- default
    own <- nodes[[col]]
    if (!is.null(own)) {
      use <- !is.na(own) & nzchar(own)
      out[use] <- own[use]
    }
    out
  }
  data.frame(shape = pick(shape_of, "shape", "box"), fill = pick(fill_of, "fill", "#FFFFFF"),
    border = pick(bord_of, "border", "#4A5568"), stringsAsFactors = FALSE)
}

# 邊的種類：dag（實線箭頭）、moral（虛線、無箭頭）、changed 與 added（粗線）、dropped（虛線箭頭）。
# 邊可以帶 label 欄位。
ir_viz_edge_label <- function(edges, i) {
  lb <- edges$label[i]
  if (is.null(lb) || is.na(lb) || !nzchar(lb)) "" else lb
}

#' Export an IR graph as Mermaid flowchart syntax
#'
#' @inheritParams ir_graph_data
#' @param direction Flowchart orientation: `"TD"` (top-down) or `"LR"` (left-right).
#' @return A character scalar containing Mermaid syntax.
#' @export
ir_mermaid <- function(x, view = c("plan", "dag", "moral"), direction = c("TD", "LR"), show_determ = TRUE) {
  view <- match.arg(view)
  direction <- match.arg(direction)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  nodes <- gd$nodes
  edges <- gd$edges
  lines <- c(sprintf("flowchart %s", direction))
  st <- ir_viz_node_style(nodes)
  for (i in seq_len(nrow(nodes))) {
    nid <- ir_viz_id(nodes$id[i])
    lbl <- gsub("\"", "'", gsub("\n", "<br/>", nodes$label[i], fixed = TRUE), fixed = TRUE)
    r <- nodes$role[i]
    shape <- switch(st$shape[i],
      diamond = sprintf("%s{\"%s\"}", nid, lbl),
      double = sprintf("%s[[\"%s\"]]", nid, lbl),
      ellipse = sprintf("%s((\"%s\"))", nid, lbl),
      hexagon = sprintf("%s{{\"%s\"}}", nid, lbl),
      rounded = sprintf("%s([\"%s\"])", nid, lbl),
      sprintf("%s[\"%s\"]", nid, lbl)
    )
    lines <- c(lines, paste0("  ", shape, ":::", gsub("[^A-Za-z0-9_]", "_", r)))
  }
  for (i in seq_len(nrow(edges))) {
    a <- ir_viz_id(edges$from[i])
    b <- ir_viz_id(edges$to[i])
    lb <- gsub("[|\"]", "'", ir_viz_edge_label(edges, i))
    lb <- if (nzchar(lb)) sprintf("|%s|", lb) else ""
    lines <- c(lines, switch(edges$kind[i],
      moral = sprintf("  %s -.-%s %s", a, lb, b),
      dropped = sprintf("  %s -.->%s %s", a, lb, b),
      changed = ,
      added = sprintf("  %s ==>%s %s", a, lb, b),
      sprintf("  %s -->%s %s", a, lb, b)))
  }
  styles <- c(
    "  classDef outer fill:#E8F1FA,stroke:#2B6CB0,color:#1A365D",
    "  classDef quadrature fill:#E6FFFA,stroke:#2C7A7B,color:#234E52",
    "  classDef variational fill:#FAF5FF,stroke:#6B46C1,color:#44337A",
    "  classDef laplace fill:#FFF5F5,stroke:#C53030,color:#742A2A",
    "  classDef psi_cvi fill:#FEFCBF,stroke:#B7791F,color:#744210",
    "  classDef enumerate fill:#EDF2F7,stroke:#4A5568,color:#1A202C",
    "  classDef determ fill:#F7FAFC,stroke:#718096,stroke-dasharray: 4 2,color:#2D3748",
    "  classDef obs fill:#E2E8F0,stroke:#1A202C,stroke-width:2px,color:#1A202C",
    "  classDef stoch fill:#FFFFFF,stroke:#4A5568,color:#1A202C"
  )
  # 內建角色以外的（別的套件自己的角色）：照節點帶來的顏色各寫一行
  known <- c("outer", "quadrature", "variational", "laplace", "psi_cvi", "enumerate", "determ", "obs", "stoch")
  extra <- which(!nodes$role %in% known & !duplicated(nodes$role))
  styles <- c(styles, sprintf("  classDef %s fill:%s,stroke:%s,color:#1A202C",
    gsub("[^A-Za-z0-9_]", "_", nodes$role[extra]), st$fill[extra], st$border[extra]))
  paste(c(lines, styles), collapse = "\n")
}

#' Export an IR graph as Graphviz DOT syntax
#'
#' @inheritParams ir_graph_data
#' @param rankdir Graphviz rank direction: `"TB"` (top-bottom) or `"LR"` (left-right).
#' @return A character scalar containing Graphviz DOT syntax.
#' @export
ir_dot <- function(x, view = c("plan", "dag", "moral"), rankdir = c("TB", "LR"), show_determ = TRUE) {
  view <- match.arg(view)
  rankdir <- match.arg(rankdir)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  nodes <- gd$nodes
  edges <- gd$edges
  st <- ir_viz_node_style(nodes)
  lines <- c(
    "digraph jaba_ir {",
    sprintf("  rankdir=%s;", rankdir),
    "  node [fontname=\"Helvetica\", fontsize=10, style=\"filled\"];",
    "  edge [fontname=\"Helvetica\", fontsize=9];"
  )
  for (i in seq_len(nrow(nodes))) {
    nid <- ir_viz_id(nodes$id[i])
    lbl <- gsub("\"", "\\\"", gsub("\n", "\\n", nodes$label[i], fixed = TRUE), fixed = TRUE)
    sh <- switch(st$shape[i],
      diamond = "diamond",
      double = "box, peripheries=2",
      ellipse = "ellipse",
      hexagon = "hexagon",
      rounded = "box, style=\"rounded,filled\"",
      "box"
    )
    if (is.null(nodes$note)) {
      lines <- c(lines, sprintf("  %s [label=\"%s\", shape=%s, fillcolor=\"%s\", color=\"%s\"];", nid, lbl, sh, st$fill[i], st$border[i]))
    } else {
      # 圓裡只有名字，其他的字放旁邊
      lines <- c(lines, sprintf("  %s [label=\"%s\", xlabel=\"%s\", shape=%s, fixedsize=true, width=0.45, height=0.45, fillcolor=\"%s\", color=\"%s\", fontcolor=\"%s\"];",
        nid, nodes$id[i], gsub("\"", "'", gsub("\n", "\\l", paste0(nodes$note[i], "\n"), fixed = TRUE), fixed = TRUE),
        if (st$shape[i] == "dashed") "box, style=\"filled,dashed\"" else st$shape[i], st$fill[i], st$border[i],
        if (nodes$role[i] == "observed") "#FFFFFF" else "#111827"))
    }
  }
  for (i in seq_len(nrow(edges))) {
    a <- ir_viz_id(edges$from[i])
    b <- ir_viz_id(edges$to[i])
    lb <- gsub("\"", "'", ir_viz_edge_label(edges, i), fixed = TRUE)
    attr <- c(if (nzchar(lb)) sprintf("label=\"%s\"", lb), switch(edges$kind[i],
      moral = c("dir=none", "style=dashed", "color=\"#A0AEC0\""),
      dropped = c("style=dashed", "color=\"#A0AEC0\""),
      changed = ,
      added = c("penwidth=2", "color=\"#C05621\""),
      NULL))
    lines <- c(lines, if (length(attr) > 0L) sprintf("  %s -> %s [%s];", a, b, paste(attr, collapse = ", ")) else sprintf("  %s -> %s;", a, b))
  }
  paste(c(lines, "}"), collapse = "\n")
}

# 零外部依賴拓撲分層座標佈局
# low：每個節點都盡量放低，緊貼它影響的節點，線就少跨層、不穿過別的節點
ir_layout_layered <- function(nodes, edges, low = FALSE) {
  n <- nrow(nodes)
  if (n == 0L) return(data.frame(x = numeric(), y = numeric(), layer = integer()))
  ids <- nodes$id
  dag_e <- edges[edges$kind != "moral", , drop = FALSE]
  layer <- rep(1L, n)
  names(layer) <- ids
  for (iter in seq_len(n)) {
    changed <- FALSE
    for (k in seq_len(nrow(dag_e))) {
      u <- dag_e$from[k]; v <- dag_e$to[k]
      if (layer[[v]] <= layer[[u]]) {
        layer[[v]] <- layer[[u]] + 1L
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  # 沒有上游的節點放在它影響的節點正上方，不全部擠在最上層
  if (low) for (v in ids[order(-layer)]) if (any(dag_e$from == v)) layer[[v]] <- min(layer[dag_e$to[dag_e$from == v]]) - 1L
  if (!low) for (v in setdiff(ids, dag_e$to)) if (any(dag_e$from == v)) layer[[v]] <- min(layer[dag_e$to[dag_e$from == v]]) - 1L
  # 觀測節點靠最底層對齊
  max_l <- max(layer)
  if (any(nodes$role %in% c("obs", "observed"))) {
    layer[nodes$id[nodes$role %in% c("obs", "observed")]] <- max(max_l, 2L)
    max_l <- max(layer)
  }
  x <- numeric(n)
  y <- numeric(n)
  slot <- vector("list", max_l)
  # 每一排的間距相同，整排置中
  widest <- max(tabulate(layer))
  place <- \(k) 0.5 + (seq_len(k) - (k + 1) / 2) / widest
  for (lv in seq_len(max_l)) {
    idx <- which(layer == lv)
    slot[[lv]] <- idx
    x[idx] <- place(length(idx))
    y[idx] <- if (max_l == 1L) 0.5 else 1 - (lv - 1) / (max_l - 1)
  }
  # 減少交叉：每一層照鄰居的平均 x 排序，往下掃（看父母）再往上掃（看子女），做兩輪
  nb_mean <- function(id, down) {
    nb <- if (down) dag_e$from[dag_e$to == id] else dag_e$to[dag_e$from == id]
    if (length(nb) == 0L) NA_real_ else mean(x[match(nb, ids)])
  }
  if (nrow(dag_e) > 0L && max_l > 1L) {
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

# 每一層一種形狀：資料方形，潛在變項塗色的圓，參數空心的圓，超參數三角形，算出來的虛線框。r 是英寸，inch 是一英寸在圖上的長度
draw_shape <- function(x, y, r, shape, fill, border, inch) {
  at <- switch(shape,
    circle = seq(0, 2 * pi, length.out = 61L)[-1L], triangle = pi / 2 + seq(0, 2) * 2 * pi / 3,
    (seq(0, 3) + 0.5) * pi / 2)
  # 各種形狀看起來一樣大。三角形往下移一點，名字才在寬的地方
  size <- r * switch(shape, circle = 1, triangle = 1.5, 1.25)
  low <- if (shape == "triangle") 0.2 * r else 0
  graphics::polygon(x + size * cos(at) * inch[1L], y + (size * sin(at) + low) * inch[2L], col = fill, border = border, lwd = 1.6,
    lty = if (shape == "dashed") 2 else 1)
}

# 小節點的畫法：形狀裡只放符號，分布和怎麼處理寫在旁邊。左半邊的字寫左邊，右半邊的寫右邊，避開中間的線
draw_beside <- function(nodes, edges, main = NULL) {
  old_par <- graphics::par(mar = c(0.2, 0.2, if (is.null(main)) 0.2 else 2, 0.2))
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::plot.new()
  if (!is.null(main)) graphics::title(main = main, cex.main = 1.05)
  # 觀察到的節點先往下推到底，其他的再跟著放低
  pos <- ir_layout_layered(nodes, edges, low = TRUE)
  gap <- 1 / (max(tabulate(pos$layer)) + 1)
  x <- 0.5 + (pos$x - 0.5) * gap * max(tabulate(pos$layer)); y <- pos$y
  # 尺寸都先用英寸算：圓、字的大小，和最上最下一排的字要留多少
  size <- graphics::par("pin")
  r <- min(0.21, 0.15 * size[2L] / max(pos$layer))
  fits <- graphics::strwidth(nodes$id, cex = 0.9, units = "inches") < 1.8 * r
  words <- strsplit(ifelse(fits, nodes$note, nodes$label), "\n", fixed = TRUE)
  room <- gap * size[1L] - 2 * r - 0.2
  cex <- min(0.8, room / max(graphics::strwidth(unlist(words), units = "inches")))
  if (cex < 0.45) {  # 看不清楚的字不如不寫
    message("plot(): the window is too small for the formulas, so it shows the names only. Make it larger, or use print().")
    words <- lapply(seq_along(words), \(i) if (fits[i]) character() else nodes$id[i])
    cex <- 0.6
  }
  line <- 0.19 * cex / 0.8
  top <- max(1.4 * r, max(lengths(words)[y == max(y)]) * line / 2) + 0.06
  low <- max(1.4 * r, max(lengths(words)[y == min(y)]) * line) + 0.42
  unit <- 1 / max(size[2L] - top - low, 0.3 * size[2L])
  graphics::plot.window(xlim = c(0, 1), ylim = c(-low * unit, 1 + top * unit), xaxs = "i", yaxs = "i")
  # 一英寸在圖上的長度，圓才會是圓的
  inch <- c(diff(graphics::par("usr")[1:2]), diff(graphics::par("usr")[3:4])) / size
  side <- ifelse(x < 0.5 - 1e-9, -1, 1)
  a <- match(edges$from, nodes$id); b <- match(edges$to, nodes$id)
  for (k in seq_along(a)) {
    d <- (c(x[b[k]], y[b[k]]) - c(x[a[k]], y[a[k]])) / inch
    d <- d / sqrt(sum(d^2)) * (1.3 * r + 0.03) * inch
    graphics::arrows(x[a[k]] + d[1L], y[a[k]] + d[2L], x[b[k]] - d[1L], y[b[k]] - d[2L], length = 0.07, angle = 20, col = "#6B7280", lwd = 1.3)
  }
  for (i in seq_along(x)) draw_shape(x[i], y[i], r, nodes$shape[i], nodes$fill[i], nodes$border[i], inch)
  graphics::text(x[fits], y[fits], nodes$id[fits], cex = 0.9, col = ifelse(nodes$role == "observed", "#FFFFFF", "#111827")[fits])
  step <- line * inch[2L]
  for (i in seq_along(x)) {
    # 字的那一側有線進來就往下移，有線出去就往上移
    beside <- \(from, to) any((x[to[from == i]] - x[i]) * side[i] > 1e-9)
    move <- if (y[i] <= 0) -0.5 else beside(a, b) - beside(b, a)
    n <- length(words[[i]])
    if (n == 0L) next
    at <- y[i] + ((n + 1) / 2 - seq_len(n) + move * (n - 1) / 2) * step
    # 墊白底，經過的線不壓到字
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

#' Plot an IR dependency or inference-plan graph
#'
#' Renders the model graph using zero-dependency base R graphics by default,
#' or optionally via `DiagrammeR` (Graphviz) or `igraph` when installed.
#'
#' @inheritParams ir_graph_data
#' @param engine Graphics engine: `"base"` (default, zero extra dependencies),
#'   `"DiagrammeR"`, or `"igraph"`.
#' @param main Optional plot title.
#' @param ... Additional arguments passed to the underlying plotting call.
#' @return Invisibly returns the structured graph data from [ir_graph_data()].
#' @export
ir_plot <- function(x, view = c("plan", "dag", "moral"), engine = c("base", "DiagrammeR", "igraph"),
                    show_determ = TRUE, main = NULL, ...) {
  view <- match.arg(view)
  engine <- match.arg(engine)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  if (engine == "DiagrammeR") {
    if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
      stop("jaba.graph: engine = \"DiagrammeR\" requires the DiagrammeR package", call. = FALSE)
    }
    print(DiagrammeR::grViz(ir_dot(x, view = view, show_determ = show_determ), ...))
    return(invisible(gd))
  }
  if (engine == "igraph") {
    if (!requireNamespace("igraph", quietly = TRUE)) {
      stop("jaba.graph: engine = \"igraph\" requires the igraph package", call. = FALSE)
    }
    g <- igraph::graph_from_data_frame(gd$edges[, c("from", "to"), drop = FALSE],
      directed = TRUE, vertices = gd$nodes)
    graphics::plot(g, vertex.label = gd$nodes$label, main = main %||% sprintf("jaba.graph (%s)", view), ...)
    return(invisible(gd))
  }

  if (!is.null(gd$nodes$note)) {
    draw_beside(gd$nodes, gd$edges, main)
    return(invisible(gd))
  }
  nodes <- gd$nodes
  edges <- gd$edges
  pos <- ir_layout_layered(nodes, edges)
  n <- nrow(nodes)
  old_par <- graphics::par(mar = c(1.5, 1, 2.8, 1))
  on.exit(graphics::par(old_par), add = TRUE)

  title_txt <- main %||% gd$title %||% sprintf("jaba.graph graph (%s)", view)
  graphics::plot.new()
  graphics::plot.window(xlim = c(-0.04, 1.04), ylim = c(-0.14, 1.10))
  graphics::title(main = title_txt, cex.main = 1.05)
  if (n == 0L) return(invisible(gd))

  st <- ir_viz_node_style(nodes)

  max_per_layer <- max(table(pos$layer))
  n_layers <- length(unique(pos$layer))
  bw <- min(0.16, 0.72 / (2 * max(max_per_layer, 1)))
  bh <- min(0.08, 0.55 / (2 * max(n_layers, 1)))

  # 先畫邊，讓節點蓋在最上層
  for (k in seq_len(nrow(edges))) {
    i1 <- match(edges$from[k], nodes$id)
    i2 <- match(edges$to[k], nodes$id)
    if (is.na(i1) || is.na(i2)) next
    x1 <- pos$x[i1]; y1 <- pos$y[i1]
    x2 <- pos$x[i2]; y2 <- pos$y[i2]
    ek <- edges$kind[k]
    if (identical(ek, "moral")) {
      graphics::segments(x1, y1, x2, y2, col = "#A0AEC0", lty = 2, lwd = 1.2)
    } else {
      e_col <- switch(ek, dropped = "#A0AEC0", changed = , added = "#C05621", "#4A5568")
      e_lty <- if (identical(ek, "dropped")) 2 else 1
      e_lwd <- if (ek %in% c("changed", "added")) 2.2 else 1.2
      dx <- x2 - x1; dy <- y2 - y1
      len <- sqrt(dx^2 + dy^2)
      if (len > 1e-6) {
        sx <- x1 + dx * min(0.45, bh / len)
        sy <- y1 + dy * min(0.45, bh / len)
        ex <- x2 - dx * min(0.45, (bh * 1.15) / len)
        ey <- y2 - dy * min(0.45, (bh * 1.15) / len)
        graphics::arrows(sx, sy, ex, ey, length = 0.08, angle = 22, col = e_col, lwd = e_lwd, lty = e_lty)
        e_lab <- ir_viz_edge_label(edges, k)
        if (nzchar(e_lab)) {
          # 進同一個節點的邊，標籤沿著邊錯開（0.40、0.55、0.70 再循環），底下墊白底
          at <- 0.40 + 0.15 * ((sum(edges$to[seq_len(k)] == edges$to[k]) - 1L) %% 3L)
          lx <- sx + at * (ex - sx); ly <- sy + at * (ey - sy)
          hw <- graphics::strwidth(e_lab, cex = 0.62) / 2 + 0.004
          hh <- graphics::strheight(e_lab, cex = 0.62) / 2 + 0.006
          graphics::rect(lx - hw, ly - hh, lx + hw, ly + hh, col = "#FFFFFF", border = NA)
          graphics::text(lx, ly, labels = e_lab, cex = 0.62, col = e_col)
        }
      }
    }
  }

  # 畫節點（依角色不同形狀）
  for (i in seq_len(n)) {
    cx <- pos$x[i]; cy <- pos$y[i]
    fl <- st$fill[i]
    bd <- st$border[i]
    sh <- st$shape[i]
    if (sh == "ellipse") {
      th <- seq(0, 2 * pi, length.out = 48L)
      graphics::polygon(cx + bw * cos(th), cy + bh * sin(th), col = fl, border = bd, lwd = 1.5)
    } else if (sh %in% c("diamond", "hexagon")) {
      xs <- if (sh == "diamond") c(0, 1, 0, -1) else c(-0.6, 0.6, 1, 0.6, -0.6, -1)
      ys <- if (sh == "diamond") c(1, 0, -1, 0) else c(1, 1, 0, -1, -1, 0)
      graphics::polygon(cx + bw * xs, cy + bh * ys, col = fl, border = bd, lty = if (sh == "diamond") 2 else 1, lwd = 1.3)
    } else if (sh == "double") {
      graphics::rect(cx - bw, cy - bh, cx + bw, cy + bh, col = fl, border = bd, lwd = 2)
      graphics::rect(cx - bw * 0.90, cy - bh * 0.84, cx + bw * 0.90, cy + bh * 0.84,
        col = NA, border = bd, lwd = 0.8)
    } else {
      graphics::rect(cx - bw, cy - bh, cx + bw, cy + bh, col = fl, border = bd, lwd = 1.5)
    }
    graphics::text(cx, cy, labels = nodes$label[i], cex = 0.72, col = "#1A202C")
  }

  # 圖例
  first <- !duplicated(nodes$role)
  present_roles <- nodes$role[first]
  if (length(present_roles) > 0L) {
    graphics::legend("bottom", horiz = TRUE, bty = "n", cex = 0.72,
      legend = present_roles,
      pt.bg = st$fill[first],
      col = st$border[first],
      pch = 22, pt.cex = 1.4, xpd = TRUE, inset = c(0, -0.04))
  }
  invisible(gd)
}

#' @param show_determ `FALSE` leaves out the variables that are computed from others.
#' @param type For a fit: `"graph"` (default), or a picture that the engine draws, `"coef"` or `"trace"`.
#' @details `plot()` draws the same graph: one node for each statement, with the numbers that it holds and what an operation such as
#'   `integrate_out()` does to it. `ir_dot()` gives it as Graphviz text and `ir_mermaid()` as Mermaid text.
#' @rdname jaba_graph
#' @export
plot.jaba_graph <- function(x, show_determ = TRUE, ...) ir_plot(x, view = "dag", show_determ = show_determ, ...)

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

#' @export
plot.jaba_ir <- function(x, ...) ir_plot(x, ...)

#' @export
plot.jaba_outline <- function(x, ...) ir_plot(x, ...)
