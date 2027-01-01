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

# 每個節點的形狀和觀察到幾個。只讀敘述和資料，不展開成列；讀不出來的是 NA。
# 隨機節點：資料裡有就是資料的形狀。沒有的話是寫的 dim 加上分配一次抽出的形狀（詞的 out），和 torch.distributions 的
# batch shape、event shape 一樣：vector 多一軸 K，matrix 是 K × K；K 是第一個向量或矩陣引數的寬度。
# lkj_corr(eta, dim = K) 的 dim 就是 K。只抽一個向量時（dim 是 1）沒有前面那一軸，和翻譯出來的一樣。
# 算出來的節點：它讀到的變數裡最大的那個。這只是估的，所以 K 不從算出來的節點讀（NA）
graph_shapes <- function(g, data = g$data) {
  env <- list2env(data, parent = g$model$env %||% baseenv())
  of_data <- \(v) as.integer(dim(data[[v]]) %||% length(data[[v]]))
  dims <- list()
  computed <- names(Filter(\(x) x$op == "<-", g$nodes))
  written <- function(x) {
    d <- tryCatch(eval(x$dim_expr, envir = env), error = \(e) NULL)
    if (is.character(d) && all(d %in% names(g$coords))) d <- lengths(g$coords[d], use.names = FALSE)
    if (is.numeric(d) && length(d) > 0L && !anyNA(d) && all(d >= 1L)) as.integer(d) else NA_integer_
  }
  shape <- function(x) {
    if (!is.null(dims[[x$name]])) return()
    dims[[x$name]] <<- NA_integer_  # 先佔位：繞回自己時不再算
    if (x$vars[1L] %in% names(data)) return(dims[[x$name]] <<- of_data(x$vars[1L]))
    for (v in graph_kids(g, x)) shape(g$nodes[[v]])
    dims[[x$name]] <<- if (x$op == "~") {
      w <- dsl_dist_table()[[x$dist]]
      out <- w$out %||% "scalar"
      dim <- if (is.null(x$dim_expr)) integer() else written(x)
      if (out == "corr") c(dim, dim) else if (out %in% c("vector", "matrix")) {
        k <- graph_width(x$args[[intersect(names(x$args), c(w$vec, w$mat))[1L]]], dims[!names(dims) %in% computed], data)
        c(if (!identical(dim, 1L)) dim, k, if (out == "matrix") k)
      } else if (length(dim) == 0L) 1L else dim
    } else {
      seen <- lapply(all.vars(x$rhs), \(v) if (!anyNA(dims[[v]] %||% NA)) dims[[v]] else if (v %in% names(data)) of_data(v) else 1L)
      if (length(seen) > 0L) seen[[which.max(vapply(seen, prod, 1))]] else 1L
    }
  }
  # 用來當索引的欄要在資料或節點裡
  for (x in g$nodes) for (rd in x$reads) for (cl in rd$cols) {
    miss <- setdiff(all.vars(str2lang(cl)), c(names(data), names(g$nodes)))
    if (length(miss) > 0L) stop(sprintf("jaba_graph: `%s` (used to index `%s` in `%s`) is not in `data`", miss[1L], rd$var, x$name), call. = FALSE)
  }
  for (x in g$nodes) shape(x)
  lapply(g$nodes, \(x) list(dim = dims[[x$name]], observed = if (x$vars[1L] %in% names(data)) sum(!is.na(data[[x$vars[1L]]])) else 0L))
}

# 式子給的向量有多寬：最後一軸的長度。逐項看式子，讀不出來時是 NA（不猜）。n 是有幾個單位：式子裡每單位一個的變數算 1
graph_width <- function(e, dims, data, n = -1L) {
  shape <- \(x) {
    v <- as.character(x)
    as.integer(if (v %in% names(dims)) dims[[v]] else dim(data[[v]]) %||% length(data[[v]]))
  }
  known <- \(x) is.name(x) && as.character(x) %in% c(names(dims), names(data))
  if (is.numeric(e)) return(length(e))
  if (is.name(e)) return(if (!known(e)) NA_integer_ else if (length(shape(e)) == 1L && shape(e) == n) 1L else utils::tail(shape(e), 1L))
  if (!is.call(e)) return(NA_integer_)
  f <- deparse1(e[[1L]])
  if (f == "[") {
    # 最後一個索引：空著是整列，1:K 是 K 個，其他是一個
    whole <- identical(e[[length(e)]], quote(expr = ))
    if (whole) return(if (known(e[[2L]])) utils::tail(shape(e[[2L]]), 1L) else NA_integer_)
    k <- e[[length(e)]]
    if (!is.call(k) || !identical(k[[1L]], as.name(":"))) return(1L)
    return(tryCatch(length(eval(k, data, baseenv())), error = \(e) NA_integer_))
  }
  args <- as.list(e)[-1L]
  if (f == "%*%") return(if (known(args[[1L]])) shape(args[[1L]])[1L] else NA_integer_)
  size <- vapply(args, graph_width, 1L, dims = dims, data = data, n = n)
  if (f == "c") return(sum(size))
  if (f %in% c("(", "+", "-", "*", "/", "^", "exp", "log", "softmax")) return(max(size))
  # 只有資料的式子，例如 rep(1 / C, C)、diag(K)
  tryCatch(utils::tail(dim(v <- eval(e, data, baseenv())) %||% length(v), 1L), error = \(e) NA_integer_)
}

# 每個節點有幾個值、幾個是觀察到的。敘述讀不出形狀時才展開成列，看 IR
graph_size <- function(g) {
  if (is.null(g$cache$size)) {
    size <- graph_shapes(g)
    if (any(vapply(size, \(s) anyNA(s$dim) || length(s$dim) == 0L, NA))) {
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
graph_dims <- function(g) lapply(graph_size(g), `[[`, "dim")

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
