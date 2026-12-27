# "ml" 的原點和尺度檢查：從圖讀，不擬合、不代未知數的值。
#
# 積掉的變數寫成 平均 + 標準差 * z，z 是標準化以後的變數。找一種變動：它改變要估的參數，但是每一行、z 的每一種次方
# 都不變。找得到，原點或尺度就沒有定住。取最大的變數在 "ml" 沒有先驗，所以它的先驗不算。
#   1 讀：IR 的每一個宣告變成多項式，每個索引和資料都已經在 IR 的欄位裡
#   2 方程式：對每個參數元素求導數，見 R/graph_origin_algebra.R
#   3 解：消去以後還有參數沒定住，就說出它和誰一起動
# 列一組一組處理：讀到相同參數的列是一組，組裡不同的只有資料的值。先當成一組，讀到不同的元素時才分開

# 回傳 list(status, moves, latent, kind, fix, line, note)
#   status："fixed"、"not fixed"、"not read"
#   moves：會一起動的參數（node、element、change）。kind："level"、"scale"、"trade"（只有參數在動）、"centring"（置中寫在式子裡）
#   latent：跟著動的積掉的變數。fix：定住的一種寫法（模型的行）。line：讀不懂的那一行。note：自己置中的變數
graph_origin <- function(g) {
  o <- NULL
  # 檢查自己算不完（式子太長）時是「讀不懂」，不擋使用者的模型
  tryCatch({
    o <- origin_of_graph(g)
    origin_answer(g, o)
  }, error = \(e) {
    seen <- Filter(\(x) isTRUE(x$observed), g$nodes)
    line <- if (length(o$unread) > 0L) o$unread[[1L]] else list(node = seen[[1L]]$vars[1L], why = conditionMessage(e))
    list(status = "not read", latent = graph_with(g, "integrate_out"), line = line)
  })
}

origin_answer <- function(g, o) {
  moved <- lapply(origin_free(o), \(f) origin_describe(o, f))
  centred <- lapply(moved, \(m) origin_centring(g, o, m))
  note <- unlist(centred)
  moved <- moved[lengths(centred) == 0L]
  # 讀不懂的行裡的參數都已經定住時，它改變不了什麼
  unread <- if (length(moved) > 0L) o$unread else Filter(\(x) length(setdiff(x$params, o$settled)) > 0L, o$unread)
  if (length(unread) > 0L) return(list(status = "not read", latent = o$integrated, line = unread[[1L]]))
  if (length(moved) == 0L) return(list(status = "fixed", latent = o$integrated, note = note))
  # 先說只有平移的
  m <- moved[[order(vapply(moved, \(m) m$kind == "scale", NA), vapply(moved, \(m) nrow(m$moves), 1L))[1L]]]
  c(list(status = "not fixed"), m[c("kind", "latent", "moves")], list(fix = if (m$kind != "centring") origin_fix(g, o, m)))
}

# integrated：積掉的變數，預設是圖上寫的
origin_of_graph <- function(g, integrated = graph_with(g, "integrate_out")) {
  vars <- \(keep) unlist(lapply(Filter(keep, g$nodes), `[[`, "vars"), use.names = FALSE)
  origin_solve(graph_ir(g), integrated = vars(\(x) x$name %in% integrated), corr = vars(\(x) x$dist %in% "lkj_corr"),
    held = vars(\(x) "cut" %in% all.names(x$rhs)), conditioned = vars(\(x) x$name %in% graph_with(g, "condition_out")))
}

# 參數 free 可以自己動時，誰跟著動、怎麼動
origin_describe <- function(o, free) {
  d <- origin_direction(o, free)
  ids <- as.integer(names(d))
  at <- o$place[names(d)]
  # 變動和自己成正比的是放大
  scales <- vapply(seq_along(ids), \(i) all(origin_power_of(o, names(d[[i]]), ids[i]) >= 1), NA)
  moves <- data.frame(node = vapply(at, `[[`, "", "v"), element = o$name[ids], change = ifelse(scales, "scale", "shift"),
    at = vapply(at, `[[`, 1L, "el"), row.names = NULL)
  moves <- moves[order(moves$node, moves$at), ]
  # 積掉的變數動不動：z 前面的係數有變就是放大
  moved <- lapply(o$form, \(ps) unlist(lapply(ps, \(p) names(origin_move(o, p, d)))))
  latent <- names(Filter(length, moved))
  z <- any(vapply(moved, \(k) any(o$z[origin_ids(o, k)]), NA))
  kind <- if (length(latent) > 0L) if (z) "scale" else "level" else if (length(unique(moves$node)) == 1L && !any(scales)) "centring" else "trade"
  list(kind = kind, latent = latent, moves = moves, direction = d)
}

# 自己寫的置中（b <- b0 - mean(b0)）：會動的都屬於同一個變數，它只被一行 `<-` 讀到，那一行只有參數，算出來的值不動。
# 是的話回傳 c(b = "b0")
origin_centring <- function(g, o, m) {
  v <- unique(m$moves$node)
  if (length(v) != 1L || length(m$latent) > 0L) return()
  reads <- \(x) unique(vapply(x$reads, `[[`, "", "var"))
  readers <- Filter(\(x) v %in% reads(x), g$nodes)
  if (length(readers) != 1L || readers[[1L]]$op != "<-") return()
  x <- readers[[1L]]
  params <- setdiff(graph_unknown(g), graph_with(g, "integrate_out"))
  if (!all(reads(x) %in% params) || any(setdiff(all.vars(x$rhs), names(g$nodes)) %in% names(g$data))) return()
  o$n <- 1L
  o$dat <- integer()
  o$z_at <- list()
  still <- vapply(seq_len(prod(o$ir$vars[[x$name]]$dims)), \(el) length(origin_move(o, origin_element(o, x$name, el), m$direction)) == 0L, NA)
  if (all(still)) stats::setNames(v, x$name)
}

# 定住的一種寫法。固定一個元素，再查一次，還有別的方向就再固定一個。回傳模型的行，名稱是節點
origin_fix <- function(g, o, m) {
  ir <- o$ir
  put <- NULL
  for (round in 1:8) {
    dist <- vapply(m$moves$node, \(v) g$nodes[[v]]$dist %||% "", "")
    positive <- dist %in% c("half_normal", "lognormal", "gamma", "inv_gamma", "exponential", "weibull", "half_flat", "pc_sd", "pc_prec")
    scalar <- vapply(m$moves$node, \(v) prod(ir$vars[[v]]$dims) == 1, NA)
    whole <- dist %in% c("lkj_corr", "dirichlet", "wishart", "inv_wishart", "multi_normal")
    scale <- m$moves$change == "scale"
    pick <- order(whole, if (m$kind == "level") scale else !scale, if (m$kind == "scale") !positive else positive, !scalar)[1L]
    put <- rbind(put, data.frame(m$moves[pick, ], value = if (scale[pick] || positive[pick]) 1 else 0))
    o <- origin_solve(ir, o$integrated, o$corr, o$held, o$conditioned, set = stats::setNames(put$value, put$element))
    left <- Filter(\(m) is.null(origin_centring(g, o, m)), lapply(origin_free(o), \(f) origin_describe(o, f)))
    if (length(left) == 0L) break
    m <- left[[1L]]
  }
  vapply(split(put, put$node), \(p) origin_fix_line(g, p$node[1L], ir$vars[[p$node[1L]]]$dims, p$at, p$value), "")
}

# mu <- 0，或 b ~ normal(0, 1, dim = J) |> fix(replace(rep(NA, 6), 1, 0))
origin_fix_line <- function(g, v, dims, at, value) {
  if (prod(dims) == 1) return(sprintf("%s <- %g", v, value))
  line <- Filter(\(s) identical(s[[1L]], as.name("~")) && v %in% dsl_parse_lhs_vars(s[[2L]]), as.list(g$model$expr)[-1L])[[1L]]
  rhs <- line[[3L]]
  held <- is.call(rhs) && identical(rhs[[1L]], as.name("fix"))
  old <- if (held) deparse1(rhs[[3L]]) else if (length(dims) == 1L) sprintf("rep(NA, %d)", dims) else sprintf("array(NA, c(%s))", paste(dims, collapse = ", "))
  many <- \(x) if (length(x) == 1L) format(x) else sprintf("c(%s)", paste(x, collapse = ", "))
  sprintf("%s ~ %s |> fix(replace(%s, %s, %s))", deparse1(line[[2L]]), deparse1(if (held) rhs[[2L]] else rhs), old, many(at), many(unique(value)))
}

# 一次檢查。held：值由別的階段決定的變數（cut()），是固定的符號。conditioned：條件化的變數，見 R/graph_origin_condition.R。
# set：另外當成數字的元素（具名數字，名稱是 origin_name()），看一種改法夠不夠時用
origin_solve <- function(ir, integrated, corr = character(), held = character(), conditioned = character(), set = numeric()) {
  o <- origin_new()
  o$ir <- ir
  o$integrated <- integrated
  o$corr <- corr
  o$held <- held
  o$conditioned <- conditioned
  o$set <- set
  o$pivot <- o$unread <- o$code <- o$form <- o$place <- list()
  o$known <- new.env(hash = TRUE)
  o$seen <- character()
  o$reads <- 0L
  o$reached <- logical(ir_n_rows(ir))
  observed <- which(ir$row_obs)
  # 設限的值沒有觀察到，但是它自己的那一行要算
  dist <- vapply(ir$decls, `[[`, "", "dist")
  interval <- dist[ir$row_decl[observed]] %in% "dinterval"
  if (any(interval)) {
    up <- ir_neighbours(ir, observed[interval], "up")
    observed <- union(observed[!interval], up[ir$row_stoch[up]])
  }
  o$all <- origin_params_of(o, observed)
  o$block <- lapply(stats::setNames(nm = conditioned), \(v) origin_blocks(o, v, observed))
  origin_simplex(o)
  todo <- observed
  done <- logical(ir_n_rows(ir))
  # 觀察到的行，然後是它們讀到的積掉的變數：類別的機率和分布的形狀也不能變
  while (length(todo) > 0L && !origin_settled(o)) {
    done[todo] <- TRUE
    for (k in unique(ir$row_decl[todo])) {
      rows <- todo[ir$row_decl[todo] == k] - ir$gid0[k]
      # 檢查自己出錯時也當成讀不懂，不擋使用者的模型
      tryCatch(origin_line(o, k, rows), error = \(e) {
        o$unread[[length(o$unread) + 1L]] <- list(node = ir$decls[[k]]$target, why = conditionMessage(e), params = origin_params_of(o, ir$gid0[k] + rows))
      })
    }
    todo <- which(o$reached & !done)
  }
  o$settled <- o$name[as.integer(setdiff(o$seen, origin_free(o)))]
  o
}

# dirichlet() 的元素加起來是 1，所以變動加起來是 0
origin_simplex <- function(o) {
  for (k in which(vapply(o$ir$decls, \(d) d$dist %in% "ddirch" && !d$target %in% o$integrated, NA))) {
    v <- o$ir$decls[[k]]$target
    if (any(o$ir$observed[[v]])) next
    o$n <- 1L
    for (el in split(seq_along(o$ir$def[[v]]), o$ir$def[[v]])) {
      if (!any(origin_name(o$ir, v, el) %in% o$all)) next
      p <- lapply(el, \(i) origin_parameter(o, v, i))
      origin_push(o, origin_grad(o, Reduce(origin_sum, Filter(Negate(origin_is_data), p), numeric())))
    }
  }
}

origin_free <- function(o) setdiff(o$seen, names(o$pivot))

# 目標裡的參數全部定住了，剩下的列不會改變答案
origin_settled <- function(o) length(o$conditioned) == 0L && length(o$pivot) >= length(o$all)

origin_name <- function(ir, v, el) ir_elem_names(ir, v, el)

# 這些列讀到的參數元素，經過算出來的和積掉的變數
origin_params_of <- function(o, rows) {
  ir <- o$ir
  if (is.null(o$read_by)) o$read_by <- split(seq_along(ir$reads$row), factor(ir$reads$row, levels = seq_len(ir_n_rows(ir))))
  seen <- logical(ir_n_rows(ir))
  out <- character()
  while (length(rows) > 0L) {
    seen[rows] <- TRUE
    at <- unlist(o$read_by[rows], use.names = FALSE)
    by_var <- split(ir$reads$elem[at], ir$reads$var[at])
    rows <- integer()
    for (v in names(by_var)) {
      el <- unique(by_var[[v]])
      el <- el[!ir$observed[[v]][el]]
      if (length(el) == 0L) next
      g <- if (v %in% o$corr) rep(NA_integer_, length(el)) else (ir$def[[v]] %||% rep(NA_integer_, max(el)))[el]
      up <- !is.na(g) & (!ir$row_stoch[g] | v %in% o$integrated)
      rows <- c(rows, g[up])
      if (any(!up) && !v %in% c(o$held, o$conditioned)) out <- c(out, origin_name(ir, v, origin_same(o, v, el[!up])))
    }
    rows <- unique(rows)
    rows <- rows[!seen[rows]]
  }
  # 相關矩陣的對角線是 1
  diagonal <- unlist(lapply(o$corr, \(v) origin_name(ir, v, (seq_len(ir$vars[[v]]$dims[1L]) - 1L) * (ir$vars[[v]]$dims[1L] + 1L) + 1L)))
  setdiff(unique(out), c(diagonal, names(o$set)))
}

# 對稱矩陣的上三角和下三角是同一個參數
origin_same <- function(o, v, el) {
  if (!origin_is_symmetric(o, v)) return(el)
  n <- o$ir$vars[[v]]$dims[1L]
  row <- (el - 1L) %% n
  col <- (el - 1L) %/% n
  as.integer(pmin(row, col) * n + pmax(row, col) + 1L)
}

origin_is_symmetric <- function(o, v) {
  if (v %in% o$corr) return(TRUE)
  g <- o$ir$def[[v]]
  !is.null(g) && !is.na(g[1L]) && o$ir$row_stoch[g[1L]] && o$ir$decls[[o$ir$row_decl[g[1L]]]]$dist %in% c("dwish", "dinvwish")
}

# ---- 一個宣告的一些列 ----

# 先當成一組。讀到不同的參數就分開，讀到類別的潛在變數就每一類各算一次
origin_line <- function(o, k, rows, classes = list()) {
  if (origin_settled(o)) return(invisible())
  o$n <- length(rows)
  o$dat <- o$mixed <- integer()
  o$touched <- FALSE
  o$bound <- list()
  o$z_at <- o$class_at <- list()
  o$class_order <- character()
  o$classes <- classes
  o$depth <- 0L
  again <- tryCatch({
    eqs <- unlist(lapply(origin_held(o, k, rows), \(p) origin_equations(o, p)), recursive = FALSE)
    if (length(o$conditioned) > 0L) origin_check_conditioned(o, eqs)
    # 簡單的先
    for (g in eqs[order(vapply(eqs, \(g) sum(lengths(g)), 1L))]) origin_push(o, g)
    if (length(o$mixed) > 0L) list(key = origin_value_key(o, o$mixed), bound = o$bound)
  }, origin_split = identity, origin_class = identity)
  if (inherits(again, "origin_class")) for (value in again$values) origin_line(o, k, rows, c(classes, list(value)))
  if (is.null(again$key)) return(invisible())
  for (part in split(rows, again$key)) {
    # 每一列的方程式都是 bound 的組合。bound 都已經滿足時，剩下的值不會加上什麼
    if (!is.null(again$bound) && all(vapply(again$bound, \(g) length(origin_reduce(o, g)) == 0L, NA))) return(invisible())
    origin_line(o, k, part, classes)
  }
}

# 一行裡不能變的量
origin_held <- function(o, k, rows) {
  d <- o$ir$decls[[k]]
  if (!d$target %in% o$integrated || o$ir$row_obs[o$ir$gid0[k] + rows[1L]]) return(origin_held_observed(o, d, k, rows))
  if (d$dist %in% ir_discrete_dists) return(origin_held_observed(o, d, k, rows))
  origin_latent_parts(o, d, k, rows)$shape
}

origin_held_observed <- function(o, d, k, rows) {
  code <- origin_code(o, k)
  arg <- \(n) if (!is.null(code[[n]])) origin_value(o, code[[n]], k, rows)
  args <- \(n) unlist(lapply(n, \(x) origin_list(arg(x))), recursive = FALSE)
  ends <- args(intersect(c("lower_", "upper_"), names(code)))
  ends <- Filter(\(x) !origin_is_data(x), ends)
  minus <- \(a, b) origin_each(o, "-", a, b)
  times <- \(a, b) origin_each(o, "*", a, b)
  held <- switch(d$dist,
    dordlogit = , dordprobit = minus(arg("cut"), arg("eta")),
    dpcm = , dtppcm = times(arg("disc"), minus(arg("eta"), arg("cut"))),
    dcatlogit = {
      z <- origin_list(arg("z"))
      lapply(z[-1L], minus, z[[1L]])
    },
    dcat = {
      # 機率會正規化，所以只有比例算數
      p <- origin_list(arg("prob"))
      zero <- vapply(p, \(x) origin_is_data(x) && all(x == 0), NA)
      if (any(vapply(p, \(x) origin_is_data(x) && any(x == 0) && !all(x == 0), NA))) origin_split(do.call(paste, lapply(Filter(origin_is_data, p), \(x) rep_len(x == 0, o$n))))
      p <- p[!zero]
      base <- which.min(lengths(p))
      lapply(p[-base], \(x) origin_each(o, "/", x, p[[base]]))
    },
    dmnorm = {
      cov <- code$cov
      if (is.call(cov) && identical(cov[[1L]], as.name("inverse"))) cov <- cov[[2L]]
      c(origin_list(arg("mean")), origin_list(origin_value(o, cov, k, rows)))
    },
    dloglik = origin_unread("the terms inside loglik() are not read"),
    dnorm = , dlnorm = , dlogis = , dt = , dbern = , dbin = , dnegbin = , dpois = , dexp = , dgamma = , dinvgamma = , dweib = , dbeta = ,
    dunif = , ddirch = , dshash = , dald = , dzipois = args(setdiff(names(code), c("lower_", "upper_"))),
    origin_unread("%s() is not read", d$dist))
  c(origin_list(held), ends)
}

# 積掉的變數：平均、標準差（或另一種位置和尺度）和不能動的形狀
origin_latent_parts <- function(o, d, k, rows, at = 1L) {
  code <- origin_code(o, k)
  arg <- \(n) origin_value(o, code[[n]], k, rows)
  over <- \(x) origin_each(o, "/", 1, x)
  half <- \(x) origin_each(o, "^", x, .5)
  out <- switch(d$dist,
    dnorm = list(arg("mean"), arg("sd")),
    dlnorm = list(arg("meanlog"), arg("sdlog"), exp = TRUE),
    dlogis = list(arg("location"), arg("scale")),
    dt = list(arg("mu"), arg("sigma"), shape = list(arg("df"))),
    dald = list(arg("mu"), arg("sigma"), shape = list(arg("tau"))),
    dshash = list(arg("mu"), arg("sigma"), shape = list(arg("nu"), arg("tau"))),
    dexp = list(0, over(arg("rate"))),
    dgamma = list(0, arg("scale"), shape = list(arg("shape"))),
    dinvgamma = list(0, over(arg("rate")), shape = list(arg("shape"))),
    dweib = list(0, arg("scale"), shape = list(arg("shape"))),
    dbeta = list(0, 1, shape = list(arg("shape1"), arg("shape2"))),
    dunif = {
      low <- arg("min")
      list(low, origin_each(o, "-", arg("max"), low))
    },
    dmnorm = {
      cov <- code$cov
      # 給的是反矩陣時，元素的尺度是對角線的 -1/2 次方
      prec <- is.call(cov) && identical(cov[[1L]], as.name("inverse"))
      C <- origin_value(o, if (prec) cov[[2L]] else cov, k, rows)
      if (is.null(dim(C))) origin_unread("the covariance of `%s` is not a matrix", d$target)
      m <- origin_list(arg("mean"))
      n <- nrow(C)
      sd <- lapply(seq_len(n), \(j) half(C[[j, j]]))
      low <- which(lower.tri(diag(n)))
      shape <- lapply(low, \(j) origin_each(o, "/", C[[j]], origin_each(o, "*", sd[[(j - 1L) %% n + 1L]], sd[[(j - 1L) %/% n + 1L]])))
      list(m[[if (length(m) == 1L) 1L else at]], if (prec) over(sd[[at]]) else sd[[at]], shape = shape)
    },
    origin_unread("%s() is not read for an integrated variable", d$dist))
  names(out)[1:2] <- c("mean", "sd")
  # 截斷的界限，用標準化以後的單位
  for (b in intersect(c("lower_", "upper_"), names(code))) {
    end <- arg(b)
    if (origin_is_data(end) && all(is.infinite(end))) next
    if (isTRUE(out$exp)) origin_unread("a truncated lognormal() is not read for an integrated variable")
    out$shape <- c(out$shape, list(origin_each(o, "/", origin_each(o, "-", end, out$mean), out$sd)))
  }
  out
}

# ---- 式子的值 ----

# 一個宣告的引數，每個 v[...] 換成 .ref(第幾個參考, 索引...)，索引的欄用 IR 算好的
origin_code <- function(o, k) {
  if (length(o$code) >= k && !is.null(o$code[[k]])) return(o$code[[k]])
  d <- o$ir$decls[[k]]
  n <- 1L
  mark <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("["))) {
      n <<- n + 1L
      at <- n
      for (i in seq_along(e)[-(1:2)]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- mark(e[[i]])
      return(as.call(c(list(as.name(".ref"), at), as.list(e)[-(1:2)])))
    }
    for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- mark(e[[i]])
    e
  }
  args <- if (d$type == "stoch") {
    a <- as.list(d$rhs)[-1L]
    a[!startsWith(names(a) %||% character(), ".")]
  } else list(value = d$rhs)
  code <- lapply(args, mark)
  # 範圍的欄存成「第幾種範圍」，分組時不用逐列比
  refs <- lapply(d$refs, \(r) {
    r$axes <- lapply(r$axes, \(a) if (is.list(a)) list(sets = unique(a), which = match(a, unique(a))) else a)
    r
  })
  attr(code, "refs") <- refs
  o$code[[k]] <- code
  code
}

origin_list <- function(x) if (is.list(x)) x else if (is.null(x)) list() else list(x)

origin_value <- function(o, e, k, rows) {
  if (is.numeric(e) || is.logical(e)) return(as.numeric(e))
  if (is.name(e)) {
    v <- as.character(e)
    d <- o$ir$decls[[k]]
    if (v %in% d$index_names) return(as.numeric(d$grid[rows, v]))
    size <- o$ir$vars[[v]]$dims
    if (is.null(size)) origin_unread("cannot read `%s`", v)
    if (prod(size) == 1L) return(origin_element(o, v, 1L))
    out <- lapply(seq_len(prod(size)), \(el) origin_element(o, v, el))
    if (length(size) == 2L) dim(out) <- size
    return(out)
  }
  if (!is.call(e) || !is.name(e[[1L]])) origin_unread("cannot read `%s`", deparse1(e))
  f <- as.character(e[[1L]])
  if (f == ".ref") return(origin_reference(o, e, k, rows))
  if (f == "(") return(origin_value(o, e[[2L]], k, rows))
  if (f == "ifelse") {
    test <- origin_value(o, e[[2L]], k, rows)
    if (!origin_is_data(test)) origin_unread("ifelse() depends on an unknown")
    if (length(unique(test)) > 1L) origin_split(test)
    return(origin_value(o, e[[if (test[1L] != 0) 3L else 4L]], k, rows))
  }
  x <- lapply(as.list(e)[-1L], \(a) origin_value(o, a, k, rows))
  if (f %in% c("+", "-") && length(x) == 1L) return(if (f == "+") x[[1L]] else origin_each(o, "*", -1, x[[1L]]))
  if (f == "pow") f <- "^"
  if (f %in% c("+", "-", "*", "/", "^")) return(origin_each(o, f, x[[1L]], x[[2L]]))
  if (f %in% c("sum", "mean", "prod")) {
    x <- unlist(lapply(x, origin_list), recursive = FALSE)
    out <- Reduce(\(a, b) origin_each(o, if (f == "prod") "*" else "+", a, b), x)
    return(if (f == "mean") origin_each(o, "/", out, length(x)) else out)
  }
  if (f == "inprod") {
    x <- lapply(x, origin_list)
    if (length(x[[1L]]) != length(x[[2L]])) origin_unread("the sizes in `inprod()` differ")
    return(Reduce(\(a, b) origin_each(o, "+", a, b), Map(\(a, b) origin_each(o, "*", a, b), x[[1L]], x[[2L]])))
  }
  if (f %in% c("c", "cbind")) return(unlist(lapply(x, origin_list), recursive = FALSE))
  fun <- origin_functions[[f]]
  if (!is.null(fun) && length(x) == 1L) {
    one <- \(v) if (origin_is_data(v)) origin_finite(fun$data(v)) else origin_plain(fun$poly(o, v))
    if (!is.list(x[[1L]])) return(one(x[[1L]]))
    out <- lapply(x[[1L]], one)
    dim(out) <- dim(x[[1L]])
    return(out)
  }
  # 其他函數只對資料用
  if (all(vapply(x, origin_is_data, NA)) && (f %in% names(ir_builtin_funs) || f %in% origin_data_functions)) {
    env <- ir_fun_env()
    return(origin_finite(as.numeric(do.call(get(f, envir = env), x))))
  }
  origin_unread("cannot read %s() of an unknown", f)
}

origin_data_functions <- c("==", "!=", ">", "<", ">=", "<=", "&", "|", "!", "abs", "floor", "ceiling", "round", "trunc", "%%", "%/%",
  "lgamma", "gamma", "digamma", "sinh", "cosh", "tan", "asin", "acos", "log10", "log2", "as.numeric", "as.integer", "sign", "pmin", "pmax", "beta", "lbeta", "lfactorial")

origin_finite <- function(x) if (anyNA(x) || any(is.nan(x))) origin_unread("a value is missing or not a number") else x

# 兩個值逐個算。清單和一個值，或兩個一樣長的清單
origin_each <- function(o, f, a, b) {
  if (!is.list(a) && !is.list(b)) return(origin_two(o, f, a, b))
  n <- max(length(a) * is.list(a), length(b) * is.list(b))
  A <- origin_list(a)
  B <- origin_list(b)
  if (!all(c(length(A), length(B)) %in% c(1L, n))) origin_unread("two vectors of different length are combined")
  out <- Map(\(x, y) origin_two(o, f, x, y), rep_len(A, n), rep_len(B, n))
  dim(out) <- dim(a) %||% dim(b)
  out
}

origin_two <- function(o, f, a, b) {
  if (origin_is_data(a) && origin_is_data(b)) return(origin_finite(get(f, envir = baseenv())(a, b)))
  if (f == "^") {
    if (origin_is_data(b)) {
      if (length(unique(b)) > 1L) origin_split(match(b, unique(b)))
      return(origin_plain(origin_power(o, a, b[1L])))
    }
    log_a <- if (origin_is_data(a)) origin_poly(o, log(a)) else origin_log(o, a)
    return(origin_plain(origin_exp(o, origin_product(o, b, log_a))))
  }
  if (f == "/") {
    if (origin_is_data(b)) return(origin_two(o, "*", a, origin_finite(1 / b)))
    b <- origin_power(o, b, -1)
    f <- "*"
  }
  a <- origin_poly(o, a)
  b <- origin_poly(o, b)
  origin_plain(if (f == "*") origin_product(o, a, b) else origin_sum(a, b, if (f == "-") -1 else 1))
}

# v[...]：每一軸是一欄（每列一個值）、一種範圍，或要先知道類別的索引
origin_reference <- function(o, e, k, rows) {
  ref <- attr(origin_code(o, k), "refs")[[e[[2L]]]]
  v <- ref$var
  size <- o$ir$vars[[v]]$dims
  axes <- lapply(seq_along(ref$axes), \(a) {
    x <- ref$axes[[a]]
    if (is.list(x)) {
      w <- x$which[rows]
      if (any(w != w[1L])) origin_split(w)
      return(x$sets[[w[1L]]])
    }
    if (!is.null(x)) return(list(x[rows]))
    if (identical(e[[a + 2L]], quote(expr = ))) return(seq_len(size[a]))
    at <- origin_value(o, e[[a + 2L]], k, rows)
    if (!origin_is_data(at)) origin_unread("an index of `%s` is unknown", v)
    if (any(at < 1 | at > size[a])) origin_unread("an index of `%s` is outside its size", v)
    list(as.integer(at))
  })
  len <- lengths(axes)
  if (all(len == 1L)) return(origin_element(o, v, ir_linear_index(lapply(axes, \(x) if (is.list(x)) x[[1L]] else x), size)))
  g <- expand.grid(lapply(len, seq_len))
  out <- lapply(seq_len(nrow(g)), \(j) origin_element(o, v, ir_linear_index(lapply(seq_along(axes), \(a) axes[[a]][[g[j, a]]]), size)))
  if (sum(len > 1L) == 2L) dim(out) <- len[len > 1L]
  out
}

# 變數 v 的元素 el（每列一個，或全部一樣）
origin_element <- function(o, v, el) {
  ir <- o$ir
  o$reads <- o$reads + 1L
  if (o$reads > 50000L) origin_unread("the line is too large to check")
  el <- rep_len(as.integer(el), o$n)
  seen <- ir$observed[[v]][el]
  if (any(seen) && !all(seen)) origin_split(seen)
  if (all(seen)) return(as.numeric(ir$inputs[[v]][el]))
  if (v %in% o$corr) return(origin_corr(o, v, el))
  if (v %in% o$conditioned) return(origin_block_of(o, v, el))
  g <- if (is.null(ir$def[[v]])) rep(NA_integer_, o$n) else ir$def[[v]][el]
  k <- ir$row_decl[g]
  if (any(is.na(k) != is.na(k[1L])) || (!is.na(k[1L]) && any(k != k[1L]))) origin_split(ifelse(is.na(k), 0L, k))
  k <- k[1L]
  if (is.na(k)) return(origin_parameter(o, v, el))
  rows <- g - ir$gid0[k]
  d <- ir$decls[[k]]
  if (d$type == "stoch" && !v %in% o$integrated) return(origin_parameter(o, v, el))
  o$depth <- o$depth + 1L
  if (o$depth > 60L) origin_unread("`%s` is a long chain", v)
  on.exit(o$depth <- o$depth - 1L)
  # 一列定義好幾個元素時，是第幾個
  at <- 1L
  wide <- length(ir$def[[v]]) > d$n_rows && any(vapply(d$refs[[1L]]$axes, is.list, NA))
  if (wide) {
    first <- match(g, ir$def[[v]])
    step <- diff(which(ir$def[[v]] == g[1L])[1:2])
    at <- (el - first) %/% (if (is.na(step)) 1L else step) + 1L
    if (any(at != at[1L])) origin_split(at)
    at <- at[1L]
  }
  if (d$type == "determ") {
    out <- origin_value(o, origin_code(o, k)$value, k, rows)
    if (is.list(out)) out <- out[[if (length(out) == 1L) 1L else at]]
    return(out)
  }
  o$reached[g] <- TRUE
  if (d$dist %in% ir_discrete_dists) return(origin_class(o, d, k, v, el, rows))
  # 同一個元素讀兩次是同一個 z
  z <- origin_one(o, origin_symbol(o, sprintf("z %s %d", v, origin_which(o, "z_at", v, el)), "z", z = TRUE))
  parts <- origin_latent_parts(o, d, k, rows, at)
  out <- origin_each(o, "+", parts$mean, origin_each(o, "*", parts$sd, z))
  if (isTRUE(parts$exp)) out <- origin_plain(origin_exp(o, out))
  text <- paste(v, origin_text(origin_poly(o, out)))
  if (is.null(o$known[[text]])) {
    # 平均和標準差的參數一定要定住，就算它們在每一行都抵銷了（u[i] - u[j] 的 u 有自由的平均）
    o$known[[text]] <- TRUE
    for (p in parts[c("mean", "sd")]) if (!origin_is_data(p)) o$seen <- union(o$seen, names(origin_grad(o, p)))
    if (length(o$form[[v]]) < 200L) o$form[[v]] <- c(o$form[[v]], list(out))
  }
  out
}

# 這一組裡第幾個不同的元素。有些列相同、有些不同時要分開
origin_which <- function(o, where, v, el) {
  known <- o[[where]][[v]]
  for (i in seq_along(known)) {
    same <- known[[i]] == el
    if (all(same)) return(i)
    # 一個是固定的元素、另一個每列不同（theta[person] - mean(theta)）：照不同的那個分，不一個一個分
    if (any(same)) origin_split(if (length(unique(el)) == 1L) known[[i]] else if (length(unique(known[[i]])) == 1L) el else same)
  }
  o[[where]][[v]] <- c(known, list(el))
  length(known) + 1L
}

# 類別的潛在變數：現在算的是哪一類。還沒決定時，回去每一類各算一次。
# 先算它的機率，機率裡讀到的類別（馬可夫鏈的前一期）才會排在前面，每次的順序都一樣
origin_class <- function(o, d, k, v, el, rows) {
  values <- if (d$dist == "dbern") c(0, 1) else as.numeric(seq_along(origin_list(origin_value(o, origin_code(o, k)[[1L]], k, rows))))
  name <- paste(v, origin_which(o, "class_at", v, el))
  o$class_order <- union(o$class_order, name)
  now <- match(name, o$class_order)
  if (now <= length(o$classes)) return(o$classes[[now]])
  stop(structure(class = c("origin_class", "condition"), list(message = "class", call = NULL, values = values)))
}

origin_parameter <- function(o, v, el) {
  el <- origin_same(o, v, el)
  if (any(el != el[1L])) origin_split(el)
  name <- origin_name(o$ir, v, el[1L])
  if (name %in% names(o$set)) return(o$set[[name]])
  if (v %in% o$held) return(origin_one(o, origin_symbol(o, name, "held")))
  i <- origin_symbol(o, name, "par")
  o$place[[as.character(i)]] <- list(v = v, el = el[1L])
  origin_one(o, i)
}

origin_corr <- function(o, v, el) {
  n <- o$ir$vars[[v]]$dims[1L]
  diagonal <- (el - 1L) %% n == (el - 1L) %/% n
  if (any(diagonal) && !all(diagonal)) origin_split(diagonal)
  if (all(diagonal)) 1 else origin_parameter(o, v, el)
}
