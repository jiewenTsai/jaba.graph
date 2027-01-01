# 圖：模型的敘述加上資料。第一層，只說模型是什麼，不說怎麼算。
#
# 圖裡存的是敘述（照使用者寫的式子）、資料、座標和一串動作。資料只有這一份，不展開、不轉型。
# 每個敘述記下它讀到哪些節點、用哪些索引欄讀。每一列的東西（大小、IR）用到才算，放在 cache，可以丟掉。
#   node：name（左邊的名稱）、lhs（左邊的式子）、op（"~" 或 "<-"）、rhs（右邊，不含 dim、observed 和算法標記）、
#         dist、observed、mark（舊寫法的算法標記）、reads（讀到的節點，見 graph_reads()）

#' Build the graph of a model and its data
#'
#' `jaba_graph()` puts a model and its data together. The graph holds the statements as you wrote them and one copy of
#' the data; nothing is expanded to rows until it is needed. `print()` shows it as a tree, `as.data.frame()` as a table.
#'
#' @param model A model from [jaba_model()].
#' @param data Named list of data.
#' @param coords Optional named list of coordinate labels, as in [dsl_translate()].
#' @return An object of class `jaba_graph`.
#' @examples
#' rasch <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' d <- list(y = c(1, 0, 1, 1), person = c(1, 1, 2, 2), item = c(1, 2, 1, 2), N = 2, J = 2)
#' g <- jaba_graph(rasch, d)
#' g
#' print(g, operations = TRUE)
#' as.data.frame(g)
#' @export
jaba_graph <- function(model, data, coords = NULL) {
  if (!inherits(model, "jaba_dsl")) stop("jaba_graph: `model` must come from jaba_model()", call. = FALSE)
  if (!is.list(data) || (length(data) > 0L && (is.null(names(data)) || any(!nzchar(names(data)))))) {
    stop("jaba_graph: `data` must be a list with names", call. = FALSE)
  }
  body <- model$expr
  if (!is.call(body) || !identical(body[[1L]], as.name("{")) || length(body) < 2L) {
    stop("jaba_graph: the model has no statements", call. = FALSE)
  }
  nodes <- lapply(as.list(body)[-1L], graph_node)
  names(nodes) <- vapply(nodes, `[[`, "", "name")
  for (v in intersect(names(model$inference), names(nodes))) {
    nodes[[v]]$mark <- if (!isTRUE(model$inference[[v]]$clear)) model$inference[[v]]$name
  }
  nodes <- lapply(nodes, \(x) c(x, list(reads = graph_reads(x$rhs, names(nodes)))))
  g <- structure(list(model = model, data = data, coords = coords, nodes = nodes, actions = list(),
    cache = new.env(parent = emptyenv())), class = "jaba_graph")
  graph_size(g)
  g
}

# 一個敘述。式子保留使用者寫的樣子，只拿掉 dim、observed 和算法標記（它們另外記）
graph_node <- function(s) {
  parsed <- dsl_statement(s)
  lhs <- s[[2L]]
  rhs <- s[[3L]]
  verbs <- c(names(dsl_methods), "integrate", "manifest")
  strip <- function(e) {
    if (is.call(e) && is.name(e[[1L]])) {
      fn <- as.character(e[[1L]])
      if (fn %in% verbs) return(strip(e[[2L]]))
      if (fn %in% c("fix", "tie", "ordered", "censor")) {
        e[[2L]] <- strip(e[[2L]])
        return(e)
      }
      drop <- (names(e) %||% rep("", length(e))) %in% c("dim", "observed")
      if (any(drop)) e <- e[!drop]
    }
    e
  }
  stoch <- identical(s[[1L]], as.name("~"))
  vars <- dsl_parse_lhs_vars(lhs)
  dist <- if (stoch) if (!is.null(parsed$mixture)) "mixture" else parsed$dist
  find_dim <- function(e) {
    if (!is.call(e)) return(NULL)
    nms <- names(e)
    if (!is.null(nms) && "dim" %in% nms) return(e[["dim"]])
    if (length(e) >= 2L) return(find_dim(e[[2L]]))
    NULL
  }
  dim_expr <- if (stoch) find_dim(rhs) else NULL
  list(name = paste(vars, collapse = ", "), vars = vars, lhs = lhs, op = if (stoch) "~" else "<-",
    rhs = if (stoch) strip(rhs) else rhs, dim_expr = dim_expr, dist = dist, args = if (stoch) parsed$args, observed = isTRUE(parsed$observed), mark = parsed$method$name,
    censor = parsed$censor, fixed = !is.null(parsed$fix), fix = parsed$fix, as_data = parsed$as_data, ordered = parsed$ordered,
    lower = parsed$lower, upper = parsed$upper)
}

# 式子讀到的節點，每個參考一筆：var、index（每一軸一個字串，整個變數是 character(0)）、cols（索引欄，名稱是第幾軸）。
# 索引本身是節點時（例如 z[person] 拿來當索引）不算索引欄，裡面的欄也不算，那個節點自己另有一筆。
# 只有資料欄才算索引欄，範圍（1:K）和整軸（空的）不算
graph_reads <- function(e, nodes) {
  out <- list()
  walk <- function(e) {
    if (missing(e) || is.null(e)) return()
    if (is.name(e)) {
      v <- as.character(e)
      if (v %in% nodes) out[[length(out) + 1L]] <<- list(var = v, index = character(), cols = character())
      return()
    }
    if (!is.call(e)) return()
    if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% nodes) {
      ix <- as.list(e)[-(1:2)]
      ix <- ix[!(names(ix) %||% rep("", length(ix))) %in% "drop"]
      cols <- unlist(lapply(seq_along(ix), \(a) {
        i <- ix[[a]]
        used <- if (missing(i)) character() else all.vars(i)
        if (length(used) > 0L && !dsl_is_range(i) && !any(used %in% nodes)) stats::setNames(deparse1(i), a)
      }))
      out[[length(out) + 1L]] <<- list(var = as.character(e[[2L]]),
        index = vapply(ix, \(i) if (missing(i)) "" else deparse1(i), ""), cols = cols %||% character())
      for (i in ix) if (!missing(i)) walk(i)
      return()
    }
    parts <- as.list(e)
    if (is.call(parts[[1L]])) walk(parts[[1L]])
    for (p in parts[-1L]) if (!missing(p)) walk(p)
  }
  walk(e)
  out
}

graph_kids <- function(g, x) setdiff(unique(vapply(x$reads, `[[`, "", "var")), x$name)

# 每個節點有幾個值、幾個是觀察到的。先走 O(#decls) 宣告層求形狀，不急切展開列級 IR
graph_size <- function(g) {
  if (is.null(g$cache$size)) {
    decl <- ir_compile_decls(g)
    g$cache$decl_ir <- decl
    size <- lapply(names(g$nodes), \(nm) {
      list(dim = as.integer(decl$dims[[nm]]), observed = as.integer(decl$observed[[nm]]))
    })
    names(size) <- names(g$nodes)
    # Only fall back to full row-expanded IR if any declaration shape could not be resolved statically
    if (any(vapply(size, \(s) anyNA(s$dim) || length(s$dim) == 0L, logical(1)))) {
      ir <- graph_ir(g)
      size <- lapply(g$nodes, \(x) {
        v <- x$vars[1L]
        if (v %in% names(g$data)) {
          val <- g$data[[v]]
          return(list(dim = as.integer(dim(val) %||% length(val)), observed = sum(!is.na(val))))
        }
        list(dim = ir$vars[[v]]$dims, observed = 0L)
      })
    }
    g$cache$size <- size
  }
  g$cache$size
}

# 現在三個引擎讀的 IR
graph_ir <- function(g) {
  if (is.null(g$cache$ir)) {
    graph_check_predictions(g)
    tr <- dsl_translate(graph_marked_model(g), g$data, coords = g$coords)
    data <- g$data
    data[names(tr$data)] <- tr$data
    data[names(tr$constants)] <- tr$constants
    g$cache$translated <- tr
    g$cache$data <- data
    g$cache$ir <- ir_compile(tr$code, data)
  }
  g$cache$ir
}

# 引擎看到的資料：座標的名稱已經換成編號
graph_data <- function(g) {
  graph_ir(g)
  g$cache$data
}

# 節點後面的說明：幾個值、觀察到沒有、怎麼處理
graph_tag <- function(g, x) {
  s <- graph_size(g)[[x$name]]
  n <- prod(s$dim)
  shape <- if (length(s$dim) > 1L) sprintf("%s values", paste(s$dim, collapse = " x ")) else sprintf("%d value%s", n, if (n == 1) "" else "s")
  seen <- if (x$observed || s$observed > 0L) if (s$observed == n) "observed" else sprintf("%d observed", s$observed)
  sprintf("  [%s]", paste(c(shape, seen, graph_treatment(g, x$name)), collapse = ", "))
}

# 改圖的動作怎麼處理這個變數，印在樹上
graph_treatment <- function(g, v) {
  do <- graph_treated(g)[v]
  if (is.na(do)) return()
  if (do == "given") return(paste("given", Filter(\(a) a$do == do && v %in% a$vars, g$actions)[[1L]]$from))
  if (do == "cut_from") return(paste("drawn without", Filter(\(a) a$do == do && v %in% a$vars, g$actions)[[1L]]$from))
  graph_verbs[[do]]
}

#' @param x A graph from `jaba_graph()`.
#' @param operations `FALSE` (default) prints one line per statement, as you wrote it, with the nodes it reads as
#'   branches. `TRUE` prints one branch per operation.
#' @param width Line width; long formulas continue on the next line.
#' @param ... Not used.
#' @rdname jaba_graph
#' @export
print.jaba_graph <- function(x, operations = FALSE, width = getOption("width"), ...) {
  cat(graph_tree(x, operations, width), sep = "\n")
  invisible(x)
}

# 每個觀察到的變數一棵樹，照模型的順序。同一個節點只展開一次。沒有連到資料的節點自己一棵
graph_tree <- function(g, operations = FALSE, width = 80L) {
  out <- character()
  seen <- character()
  # head：這一行前面的線，pre：下面各行前面的線
  line <- function(head, pre, text, more, tag = "") {
    room <- max(20L, width - nchar(head))
    parts <- if (nchar(text) <= room) text else strwrap(text, room, exdent = 2L)
    n <- length(parts)
    if (nchar(parts[n]) + nchar(tag) <= room) parts[n] <- paste0(parts[n], tag) else parts <- c(parts, tag)
    rest <- paste0(pre, if (more) "\u2502  " else "   ")
    out <<- c(out, paste0(head, parts[1L]), if (length(parts) > 1L) paste0(rest, parts[-1L]))
  }
  branch <- function(items, pre, draw) {
    for (i in seq_along(items)) {
      last <- i == length(items)
      draw(items[[i]], names(items)[i], paste0(pre, if (last) "\u2514\u2500 " else "\u251c\u2500 "),
        paste0(pre, if (last) "   " else "\u2502  "))
    }
  }
  node <- function(v, head, pre, label = "") {
    if (v %in% seen) return(line(paste0(head, label), pre, paste0(v, "  (see above)"), FALSE))
    seen <<- c(seen, v)
    x <- g$nodes[[v]]
    left <- paste(deparse1(x$lhs), x$op, "")
    if (!operations) {
      kids <- graph_kids(g, x)
      line(head, pre, paste0(left, paste(trimws(deparse(x$rhs, width.cutoff = 500L)), collapse = " ")), length(kids) > 0L, graph_tag(g, x))
      return(branch(stats::setNames(as.list(kids), kids), pre, \(k, nm, h, p) node(k, h, p)))
    }
    args <- if (is.call(x$rhs)) as.list(x$rhs)[-1L] else list()
    top <- if (!is.call(x$rhs) || length(args) == 0L) deparse1(x$rhs) else graph_op(x$rhs)
    line(paste0(head, label), pre, paste0(left, top), length(args) > 0L, graph_tag(g, x))
    branch(args, pre, operation)
  }
  operation <- function(e, nm, head, pre) {
    label <- if (length(nm) == 1L && !is.na(nm) && nzchar(nm)) paste0(nm, " = ") else ""
    if (missing(e)) return(line(paste0(head, label), pre, "(all)", FALSE))
    ref <- is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]])
    v <- if (is.name(e)) as.character(e) else if (ref) as.character(e[[2L]]) else ""
    if (is.name(e) && v %in% names(g$nodes)) return(node(v, head, pre, label))
    if (ref) {
      # 讀一個節點的某些元素：先印怎麼讀，再印那個節點和索引裡的節點
      kids <- unique(vapply(graph_reads(e, names(g$nodes)), `[[`, "", "var"))
      line(paste0(head, label), pre, deparse1(e), length(kids) > 0L)
      return(branch(stats::setNames(as.list(kids), rep("", length(kids))), pre, \(k, nm, h, p) node(k, h, p)))
    }
    if (!is.call(e) || length(e) < 2L) return(line(paste0(head, label), pre, deparse1(e), FALSE))
    line(paste0(head, label), pre, graph_op(e), TRUE)
    branch(as.list(e)[-1L], pre, operation)
  }
  roots <- names(g$nodes)[vapply(g$nodes, \(x) x$observed, NA)]
  for (v in c(roots, names(g$nodes))) if (!v %in% seen) node(v, "", "")
  out
}

graph_op <- function(e) if (is.name(e[[1L]])) as.character(e[[1L]]) else deparse1(e[[1L]])

#' @param row.names,optional Not used.
#' @rdname jaba_graph
#' @export
as.data.frame.jaba_graph <- function(x, row.names = NULL, optional = FALSE, ...) {
  size <- graph_size(x)
  cell <- function(f) vapply(x$nodes, f, "", USE.NAMES = FALSE)
  data.frame(node = names(x$nodes), type = cell(\(n) if (n$op == "~") "random" else "computed"),
    distribution = cell(\(n) n$dist %||% NA_character_),
    values = vapply(size, \(s) as.integer(prod(s$dim)), 1L, USE.NAMES = FALSE),
    observed = vapply(size, \(s) as.integer(s$observed), 1L, USE.NAMES = FALSE),
    treatment = cell(\(n) graph_treatment(x, n$name) %||% ""),
    index = cell(\(n) paste(unique(unlist(lapply(n$reads, `[[`, "cols"), use.names = FALSE)), collapse = ", ")),
    reads = cell(\(n) paste(graph_kids(x, n), collapse = ", ")),
    formula = cell(\(n) paste(trimws(deparse(n$rhs, width.cutoff = 500L)), collapse = " ")))
}
