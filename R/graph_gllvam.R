# Declaration-level GLLVAM 5-slot canonical view & 4-flag structural-feature bitset.
# Operates strictly on g$nodes and ir_compile_decls(g) in O(#decls) time — NEVER calls graph_ir(g).

gllvam_scan_expr_features <- function(expr, unknown_vars) {
  nonsmooth_ops <- c("abs", "max", "min", "pmax", "pmin", "step", "ifelse", "sign")
  flags <- list(nonsmooth = character(), markov = character())
  walk <- function(e) {
    if (missing(e) || !is.call(e)) return()
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn %in% nonsmooth_ops && any(all.vars(e) %in% unknown_vars)) {
      flags$nonsmooth <<- c(flags$nonsmooth, paste0(fn, "() in ", deparse1(e)))
    }
    if (fn %in% c("markov", "ar1", "random_walk")) {
      flags$markov <<- c(flags$markov, paste0(fn, "() in ", deparse1(e)))
    }
    for (a in as.list(e)[-1L]) if (!missing(a)) walk(a)
  }
  walk(expr)
  flags
}

# 文字和 factor 的索引欄換成圖編好的號碼（座標的順序）。自己重編會照字母排，人和題目就對錯了
gllvam_coded <- function(g) {
  used <- unique(unlist(lapply(g$nodes, \(x) all.vars(x$rhs))))
  words <- names(g$data)[vapply(g$data, \(v) is.character(v) || is.factor(v), NA)]
  words <- intersect(words, used)
  if (length(words) > 0L) g$data[words] <- graph_data(g)[words]
  g
}

# 交給 jaba.torch 之前的關卡：敘述裡的每一部分都要有對應的地方，沒有的就停，不能略過
gllvam_check_statements <- function(g, allow_3pl, disc_lats, inline_fn) {
  refuse <- function(v, what) {
    graph_stop(sprintf("jaba.torch does not take %s of `%s`.", what, v), more = "Fit the model with another method: ecm(), gibbs() or nuts().")
  }
  inside <- function(e, part) identical(e, part) || is.call(e) && any(vapply(as.list(e)[-1L], \(p) !identical(p, quote(expr = )) && inside(p, part), NA))
  latents <- names(graph_treated(g))
  for (x in g$nodes) {
    if (x$op != "~") next
    takes <- if (x$observed || x$name %in% latents) character() else c("ordered", "fix")
    e <- x$rhs
    while (is.call(e) && is.name(e[[1L]]) && as.character(e[[1L]]) %in% c("fix", "tie", "ordered", "cut", "censor")) {
      fn <- as.character(e[[1L]])
      if (!fn %in% takes && !(fn == "fix" && !x$observed)) refuse(x$name, sprintf("the %s()", fn))
      e <- e[[2L]]
    }
    if (is.call(e) && !identical(x$dist, "uniform")) {
      bound <- intersect(c("lower", "upper"), names(e))
      if (length(takes) > 0L && gllvam_above_0(x)) bound <- character()
      if (length(bound) > 0L) refuse(x$name, sprintf("the `%s =`", bound[1L]))
    }
    if (!x$observed) next
    lk <- gllvam_extract_outcome_link(x, allow_3pl = allow_3pl, disc_lats = disc_lats, inline_fn = inline_fn)
    if (!isTRUE(lk$ok)) next
    parts <- Filter(Negate(is.null), c(list(lk$eta), unname(lk$extra)))
    for (a in names(x$args)) {
      if (!any(vapply(parts, \(p) inside(x$args[[a]], p), NA))) refuse(x$name, sprintf("the argument `%s =` in %s()", a, x$dist))
    }
    gllvam_check_answers(g$data[[x$name]], x$name, x$dist, tryCatch(eval(x$args$n, g$data), error = \(e) NULL))
  }
}

# 參數的先驗 normal(m, s, lower = 0)：唯一支援的截斷
gllvam_above_0 <- function(x) {
  e <- x$rhs
  while (is.call(e) && as.character(e[[1L]])[1L] %in% c("fix", "ordered")) e <- e[[2L]]
  identical(x$dist, "normal") && identical(e[["lower"]], 0) && is.null(e[["upper"]])
}

# 作答要在分配的範圍裡。超出範圍的作答照樣算得出數字，而且會收斂
gllvam_check_answers <- function(y, v, dist, size = NULL) {
  y <- y[!is.na(y)]
  if (!is.numeric(y) && !is.logical(y) || length(y) == 0L) return()
  y <- as.numeric(y)
  whole <- all(y == round(y))
  want <- if (dist %in% c("bernoulli", "bernoulli_3pl")) {
    if (!all(y %in% 0:1)) "0 and 1"
  } else if (dist %in% c("poisson", "negative_binomial", "binomial")) {
    if (!whole || any(y < 0)) "whole numbers from 0" else if (dist == "binomial" && !is.null(size) && any(y > max(size))) "whole numbers from 0 to n"
  } else if (dist %in% c("ordered_logistic", "ordered_probit", "partial_credit", "categorical")) {
    if (!whole || any(y < 1)) "whole numbers from 1"
  } else if (dist == "lognormal") {
    if (any(y <= 0)) "numbers above 0"
  }
  if (is.null(want)) return()
  graded <- dist == "bernoulli" && whole && all(y >= 0)
  graph_stop(sprintf("`%s` has values from %g to %g, but %s() takes %s.", v, min(y), max(y), dist, want), more = c(
    if (graded) "Graded answers: use ordered_logistic() or partial_credit().",
    if (graded) "A column that is no item, such as an id, or a table with one row per answer? See ?jaba_data."))
}

gllvam_extract_outcome_link <- function(node, allow_3pl = TRUE, disc_lats = character(), inline_fn = identity) {
  dist <- node$dist %||% ""
  args <- node$args %||% list()
  if (dist %in% c("asymmetric_laplace", "double_exponential")) {
    return(list(ok = FALSE, flag = "has_nonsmooth",
                why = sprintf("outcome `%s` uses nonsmooth distribution `%s`", node$name, dist)))
  }
  if (dist %in% c("ising")) {
    return(list(ok = FALSE, flag = "has_undirected_or_cut",
                why = sprintf("outcome `%s` uses undirected distribution `%s`", node$name, dist)))
  }
  if (dist %in% c("markov", "ar1", "random_walk")) {
    return(list(ok = FALSE, flag = "has_markov_ssm",
                why = sprintf("outcome `%s` uses Markov/SSM distribution `%s`", node$name, dist)))
  }
  if (dist == "bernoulli") {
    if (!is.null(args$logit)) return(list(ok = TRUE, dist = "bernoulli", link = "logit", eta = args$logit, extra = list()))
    if (!is.null(args$probit)) return(list(ok = TRUE, dist = "bernoulli", link = "probit", eta = args$probit, extra = list()))
    if (!is.null(args$cloglog)) return(list(ok = TRUE, dist = "bernoulli", link = "cloglog", eta = args$cloglog, extra = list()))
    p_expr <- args$p %||% args$prob %||% args[[1L]]
    if (is.call(p_expr) && is.name(p_expr[[1L]])) {
      fn <- as.character(p_expr[[1L]])
      if (fn %in% c("plogis", "ilogit")) return(list(ok = TRUE, dist = "bernoulli", link = "logit", eta = p_expr[[2L]], extra = list()))
      if (fn %in% c("pnorm", "phi", "iprobit")) return(list(ok = TRUE, dist = "bernoulli", link = "probit", eta = p_expr[[2L]], extra = list()))
    }
    # Recognize 3PL: g + (1 - g) * plogis(eta) AND 4PL: g + (u - g) * plogis(eta)
    if (isTRUE(allow_3pl) && is.call(p_expr) && identical(p_expr[[1L]], as.name("+")) && length(p_expr) == 3L) {
      unwrap_paren <- function(e) {
        while (is.call(e) && identical(e[[1L]], as.name("(")) && length(e) == 2L) e <- e[[2L]]
        e
      }
      check_34pl <- function(g_part, mul_part) {
        if (!is.call(mul_part) || !identical(mul_part[[1L]], as.name("*")) || length(mul_part) != 3L) return(NULL)
        for (pair in list(list(mul_part[[2L]], mul_part[[3L]]), list(mul_part[[3L]], mul_part[[2L]]))) {
          coef_e <- unwrap_paren(pair[[1L]])
          fn_call <- unwrap_paren(pair[[2L]])
          if (is.call(fn_call) && is.name(fn_call[[1L]]) && as.character(fn_call[[1L]]) %in% c("plogis", "ilogit")) {
            if (is.call(coef_e) && identical(coef_e[[1L]], as.name("-")) && length(coef_e) == 3L) {
              lhs_c <- unwrap_paren(coef_e[[2L]])
              if (is.numeric(lhs_c) && length(lhs_c) == 1L && lhs_c == 1) {
                return(list(ok = TRUE, dist = "bernoulli_3pl", link = "logit_3pl", eta = fn_call[[2L]], extra = list(g = g_part)))
              }
              return(list(ok = TRUE, dist = "bernoulli_4pl", link = "logit_4pl", eta = fn_call[[2L]], extra = list(g = g_part, u = lhs_c)))
            }
            return(list(ok = TRUE, dist = "bernoulli_3pl", link = "logit_3pl", eta = fn_call[[2L]], extra = list(g = g_part)))
          }
        }
        NULL
      }
      hit <- check_34pl(p_expr[[2L]], p_expr[[3L]]) %||% check_34pl(p_expr[[3L]], p_expr[[2L]])
      if (!is.null(hit)) return(hit)
    }
    # Recognize discrete-class direct probability models (e.g. DINA/DINO/LCA, including via deterministic node m)
    if (length(disc_lats) > 0L && any(all.vars(inline_fn(p_expr)) %in% disc_lats)) {
      return(list(ok = TRUE, dist = "bernoulli", link = "identity", eta = p_expr, extra = list()))
    }
    return(list(ok = FALSE, flag = "has_nonlinear_latent",
                why = sprintf("outcome `%s` uses non-standard probability expression `%s` (not a linear GLM link)", node$name, deparse1(p_expr))))
  }
  if (dist == "bernoulli_3pl") {
    eta <- args$logit %||% args$eta %||% args[[1L]]
    g_p <- args$g %||% args$c %||% args[[2L]]
    return(list(ok = TRUE, dist = "bernoulli_3pl", link = "logit_3pl", eta = eta, extra = list(g = g_p)))
  }
  if (dist == "normal") {
    mu <- args$mean %||% args$mu %||% args[[1L]]
    sd <- args$sd %||% args$sigma %||% args[[2L]]
    return(list(ok = TRUE, dist = "normal", link = "identity", eta = mu, extra = list(sd = sd)))
  }
  if (dist == "lognormal") {
    mu <- args$meanlog %||% args$mean %||% args$mu %||% args[[1L]]
    sd <- args$sdlog %||% args$sd %||% args$sigma %||% args[[2L]]
    return(list(ok = TRUE, dist = "lognormal", link = "log", eta = mu, extra = list(sd = sd)))
  }
  if (dist %in% c("poisson", "neg_binomial", "negative_binomial")) {
    extra <- args[setdiff(names(args), c("mu", "log"))]
    if (!is.null(args$log)) return(list(ok = TRUE, dist = dist, link = "log", eta = args$log, extra = extra))
    exp_of <- is.call(args$mu) && identical(args$mu[[1L]], as.name("exp"))
    return(list(ok = TRUE, dist = dist, link = if (exp_of) "log" else "identity", eta = if (exp_of) args$mu[[2L]] else args$mu, extra = extra))
  }
  if (dist %in% c("ordered_logistic", "ordered_probit", "ordlogit", "ordprobit")) {
    eta <- args$eta %||% args$logit %||% args$mu %||% args[[1L]]
    cut <- args$cut %||% args$c %||% args$cutpoints %||% args$k %||% args[[2L]]
    return(list(ok = TRUE, dist = dist, link = dist, eta = eta, extra = list(cut = cut)))
  }
  if (dist %in% c("partial_credit", "pcm", "gpcm")) {
    eta <- args$eta %||% args$mu %||% args[[1L]]
    cut <- args$step %||% args$steps %||% args$d %||% args$cut %||% args$b %||% args[[2L]]
    disc <- args$disc %||% args$a
    ex <- if (is.null(disc)) list(cut = cut) else list(cut = cut, disc = disc)
    return(list(ok = TRUE, dist = "partial_credit", link = "partial_credit", eta = eta, extra = ex))
  }
  if (dist %in% c("categorical", "cat", "multinomial")) {
    eta <- args$logit %||% args$prob %||% args$p %||% args[[1L]]
    return(list(ok = TRUE, dist = dist, link = if (!is.null(args$logit)) "logit" else "prob", eta = eta, extra = list()))
  }
  if (dist %in% c("binomial")) {
    if (!is.null(args$logit)) return(list(ok = TRUE, dist = "binomial", link = "logit", eta = args$logit, extra = list(size = args$size %||% args$n)))
    p_expr <- args$p %||% args$prob %||% args[[2L]]
    if (is.call(p_expr) && is.name(p_expr[[1L]]) && as.character(p_expr[[1L]]) %in% c("plogis", "ilogit")) {
      return(list(ok = TRUE, dist = "binomial", link = "logit", eta = p_expr[[2L]], extra = list(size = args$size %||% args$n %||% args[[1L]])))
    }
  }
  list(ok = FALSE, flag = "has_nonlinear_latent",
       why = sprintf("outcome `%s` distribution `%s` is not certified in gllvam", node$name, dist))
}

# 引擎自己會算的非線性函數（神經網路、tanh() 等）：換成「未知的斜率 × 裡面的式子」，剩下的要是線性。
# 這裡只問潛在變項有哪些、接到哪個索引
gllvam_open_functions <- function(e, lat_syms) {
  if (!is.call(e) || !any(all.vars(e) %in% lat_syms)) return(e)
  fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  net <- fn %in% c("nn_monotone", "nn_mlp") && length(e) %in% 5:6 && !any(unlist(lapply(as.list(e)[-(1:2)], all.vars)) %in% lat_syms)
  curve <- length(e) == 2L && (fn %in% c("log_cosh", "cosh", "sinh", "tanh", "cos", "sin", "softplus") ||
    (fn == "log" && any(all.names(e[[2L]]) %in% c("cosh", "sinh", "softplus", "exp"))))
  if (net || curve) return(call("*", quote(.slope), gllvam_open_functions(e[[2L]], lat_syms)))
  for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- gllvam_open_functions(e[[i]], lat_syms)
  e
}

gllvam_bijector_of <- function(dist) {
  if (dist %in% c("lognormal", "half_normal", "half_t", "exponential", "gamma", "inv_gamma", "pc_sd", "pc_prec", "weibull", "half_flat", "normal_above_0")) "log"
  else if (dist %in% c("beta")) "logit"
  else if (dist %in% c("uniform")) "interval"
  else if (dist %in% c("dirichlet")) "simplex"
  else if (dist %in% c("lkj_corr", "lkj")) "corr"
  else if (dist %in% c("lkj_corr_cholesky")) "corr_cholesky"
  else if (dist %in% c("inv_wishart")) "cov"
  else "identity"
}

# 類別有幾個：機率那個向量的長度。逐項看式子，讀不出來時是 NA（不猜）。n 是有幾個單位：式子裡每單位一個的變數算 1
gllvam_n_classes <- function(e, dims, data, n = -1L) {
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
  size <- vapply(args, gllvam_n_classes, 1L, dims = dims, data = data, n = n)
  if (f == "c") return(sum(size))
  if (f %in% c("(", "+", "-", "*", "/", "^", "exp", "log", "softmax")) return(max(size))
  tryCatch(length(eval(e, data, baseenv())), error = \(e) NA_integer_)  # 只有資料的式子，例如 rep(1 / C, C)
}

# 哪些變數在第一層：每人（單位最多的那一種）一個的。其他就算被積掉也是參數，先驗怎麼寫都可以，它們一律保留分布
gllvam_units <- function(g, latents, dims) {
  discrete <- Filter(\(v) isTRUE(g$nodes[[v]]$dist %in% dsl_discrete), latents)
  rest <- setdiff(latents, discrete)
  if (length(latents) < 2L || length(rest) == 0L) return(latents)
  marked <- Filter(\(v) !is.null(g$nodes[[v]]$mark), latents)
  size <- vapply(latents, \(v) as.integer((dims[[v]] %||% 1L)[1L]), 1L)
  most <- max(size[if (length(marked) > 0L) marked else latents])
  top <- names(size)[size == most]
  # 人和題目剛好一樣多時，看標了 latent() 的（或第一個）用哪個索引
  cols <- lapply(graph_columns(g), graph_unit_of(g))
  own <- cols[[if (length(marked) > 0L) intersect(marked, top)[1L] else top[1L]]]
  top <- Filter(\(v) length(own) == 0L || length(cols[[v]]) == 0L || any(cols[[v]] %in% own), top)
  union(discrete, top)
}

# 先驗裡只決定位置的引數。讀到其他引數的未知數（尺度、形狀、相關）放最外層：它和它管的變數一起取最高點時沒有最高點
gllvam_shape_args <- function(x) {
  location <- if (isTRUE(x$dist %in% c("normal", "lognormal", "student_t", "logistic", "multi_normal"))) c("mu", "mean") else character()
  x$args[setdiff(names(x$args), location)]
}

gllvam_resolve_shapes <- function(nodes, dims, data) {
  shapes <- list()
  for (nm in names(nodes)) {
    nd <- nodes[[nm]]
    dm <- as.integer(dims[[nm]] %||% 1L)
    dist <- nd$dist %||% ""
    if (dist %in% c("lkj_corr", "lkj", "lkj_corr_cholesky")) {
      d_k <- as.integer(prod(dm))
      shapes[[nm]] <- c(d_k, d_k)
    } else if (dist == "inv_wishart") {
      s_arg <- nd$args$S %||% nd$args$scale %||% nd$args[[2L]]
      d_k <- tryCatch({
        sv <- eval(s_arg, envir = data)
        if (is.matrix(sv)) nrow(sv) else as.integer(sqrt(length(sv)))
      }, error = \(e) as.integer(dm[1L]))
      shapes[[nm]] <- c(as.integer(d_k), as.integer(d_k))
    } else if (dist %in% c("multi_normal", "mvnorm")) {
      n_rows <- as.integer(dm[1L])
      d_k <- NA_integer_
      mu_arg <- nd$args$mean %||% nd$args$mu %||% nd$args[[1L]]
      if (!is.null(mu_arg)) {
        if (is.name(mu_arg) && as.character(mu_arg) %in% names(shapes)) {
          d_k <- as.integer(prod(shapes[[as.character(mu_arg)]]))
        } else {
          d_k <- tryCatch(length(eval(mu_arg, envir = data)), error = \(e) NA_integer_)
        }
      }
      if (is.na(d_k) || d_k <= 1L) {
        for (a_nm in c("cov", "corr", "sd", "sigma")) {
          aa <- nd$args[[a_nm]]
          if (!is.null(aa) && is.name(aa) && as.character(aa) %in% names(shapes)) {
            d_k <- as.integer(shapes[[as.character(aa)]][1L]); break
          }
          if (!is.null(aa)) {
            vv <- tryCatch(eval(aa, envir = data), error = \(e) NULL)
            if (!is.null(vv)) { d_k <- if (is.matrix(vv)) nrow(vv) else length(vv); break }
          }
        }
      }
      shapes[[nm]] <- if (!is.na(d_k) && d_k >= 2L) c(n_rows, as.integer(d_k)) else dm
    } else if (dist == "dirichlet" && !is.null(nd$dim_expr)) {
      # dim = J 是 J 列，每列一個機率向量；長度是 alpha 的長度
      k <- tryCatch(length(eval(nd$args[["alpha"]], envir = data)), error = \(e) NA_integer_)
      shapes[[nm]] <- if (is.na(k)) dm else c(dm, as.integer(k))
    } else {
      shapes[[nm]] <- dm
    }
  }
  shapes
}

#' Build the compiled 5-slot GLLVAM view of a `jaba_graph`
#'
#' Performs declaration-level algebraic canonicalization in O(#decls) time without invoking
#' row-expanded [ir_compile()]. Returns a `jaba_gllvam_view` object (schema version `"1.0"`)
#' including both certified and uncertified diagnostics so callers can inspect all flags.
#'
#' @param g A `jaba_graph` from [jaba_graph()].
#' @param allow_3pl Logical; if `TRUE` (default), recognize 3PL guessing link expressions.
#' @return An object of class `jaba_gllvam_view`.
#' @export
graph_gllvam_view <- function(g, allow_3pl = TRUE) {
  if (!inherits(g, "jaba_graph")) stop("graph_gllvam_view: `g` must come from jaba_graph()", call. = FALSE)
  cache_key <- if (isTRUE(allow_3pl)) "gllvam_3pl" else "gllvam_strict"
  act_key <- paste(vapply(g$actions, \(a) paste(a$do, paste(a$vars, collapse = ","), a$from %||% "", sep = ":"), ""), collapse = "|")
  cached <- g$cache[[cache_key]]
  if (!is.null(cached) && identical(cached$act_key, act_key)) return(cached$view)
  g <- gllvam_coded(g)

  decl <- g$cache$decl_ir %||% ir_compile_decls(g)
  nodes <- g$nodes
  data <- g$data
  dims <- gllvam_resolve_shapes(nodes, decl$dims, data)

  unknowns <- names(nodes)[vapply(nodes, \(x) x$op == "~" && !isTRUE(x$observed), logical(1))]
  observed <- names(nodes)[vapply(nodes, \(x) x$op == "~" && isTRUE(x$observed), logical(1))]
  integrated <- graph_with(g, "integrate_out")
  marked <- names(nodes)[vapply(nodes, \(x) !is.null(x$mark), logical(1))]
  latents <- gllvam_units(g, unique(c(integrated, marked)), dims)

  bitset <- c(
    has_nonlinear_latent = FALSE,
    has_markov_ssm = FALSE,
    has_nonsmooth = FALSE,
    has_undirected_or_cut = any(vapply(g$actions, \(a) identical(a$do, "cut_from"), logical(1)))
  )
  reasons <- character()

  # Scan all nodes for structural traits
  for (x in nodes) {
    if (isTRUE(x$dist %in% c("markov", "ar1", "random_walk")) && (x$observed || x$name %in% latents || x$dist == "markov")) {
      bitset[["has_markov_ssm"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: Markov/SSM distribution `%s`", x$name, x$dist))
    }
    if (isTRUE(x$dist %in% c("ising"))) {
      bitset[["has_undirected_or_cut"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: undirected distribution `ising`", x$name))
    }
    if (isTRUE(x$dist %in% c("asymmetric_laplace", "double_exponential"))) {
      bitset[["has_nonsmooth"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: nonsmooth distribution `%s`", x$name, x$dist))
    }
    sf <- gllvam_scan_expr_features(as.call(c(list(quote(c)), unname(x$args))), unknowns)
    if (length(sf$nonsmooth) > 0L) {
      bitset[["has_nonsmooth"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: %s", x$name, paste(sf$nonsmooth, collapse = "; ")))
    }
    if (length(sf$markov) > 0L) {
      bitset[["has_markov_ssm"]] <- TRUE
      reasons <- c(reasons, sprintf("node `%s`: %s", x$name, paste(sf$markov, collapse = "; ")))
    }
  }
  if (bitset[["has_undirected_or_cut"]] && any(vapply(g$actions, \(a) identical(a$do, "cut_from"), logical(1)))) {
    reasons <- c(reasons, "graph contains cut_from() feedback cut")
  }

  # Step A: put the `<-` lines into their readers
  inline_all <- graph_inliner(g, dims)

  # Step B: Partition discrete vs continuous integrated latents; standardize continuous normal latents in topo order
  lat_order <- intersect(names(nodes), latents)
  disc_lats <- Filter(\(v) isTRUE(nodes[[v]]$dist %in% c("categorical", "cat", "bernoulli", "bern")), lat_order)
  cont_lats <- setdiff(lat_order, disc_lats)

  std_map <- list()
  std_bare <- list()
  z_syms <- character()
  for (lv in cont_lats) {
    nd <- nodes[[lv]]
    if (!isTRUE(nd$dist %in% c("normal", "multi_normal", "mvnorm"))) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("latent `%s` has non-Gaussian distribution `%s`", lv, nd$dist %||% "unknown"))
      next
    }
    if (isTRUE(nd$dist %in% c("multi_normal", "mvnorm"))) {
      z_nm <- paste0(".z_", lv)
      z_syms <- c(z_syms, z_nm)
      std_bare[[lv]] <- as.name(z_nm)
      next
    }
    mu_raw <- nd$args$mean %||% nd$args$mu %||% nd$args[[1L]] %||% quote(0)
    sd_raw <- nd$args$sd %||% nd$args$sigma %||% nd$args[[2L]] %||% quote(1)
    mu_e <- graph_substitute(graph_substitute(inline_all(mu_raw), std_map), std_bare)
    sd_e <- graph_substitute(graph_substitute(inline_all(sd_raw), std_map), std_bare)
    if (any(all.vars(sd_e) %in% z_syms)) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("latent `%s` SD depends on another latent `%s`", lv, deparse1(sd_e)))
    }
    z_nm <- paste0(".z_", lv)
    z_syms <- c(z_syms, z_nm)
    lv_len <- prod(dims[[lv]] %||% 1L)
    std_map[[lv]] <- local({
      mu_loc <- mu_e; sd_loc <- sd_e; z_loc <- as.name(z_nm); ll <- lv_len
      function(ix) {
        push_z <- function(e) {
          if (is.name(e)) {
            nm <- as.character(e)
            orig_nm <- sub("^\\.z_", "", nm)
            is_same_plate_z <- (nm %in% z_syms) && identical(as.integer(prod(dims[[orig_nm]] %||% 1L)), as.integer(ll))
            if (is_same_plate_z || (nm %in% names(data) && length(data[[nm]]) == ll && ll > 1L)) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            return(e)
          }
          if (!is.call(e) || identical(e[[1L]], as.name("["))) return(e)
          if (identical(e[[1L]], as.name("%*%"))) {
            return(as.call(c(list(as.name("["), e), ix)))
          }
          as.call(c(e[[1L]], lapply(as.list(e)[-1L], \(a) if (missing(a)) quote(expr = ) else push_z(a))))
        }
        mu_ix <- push_z(mu_loc)
        z_ix <- as.call(c(list(as.name("["), z_loc), ix))
        term <- if (is.numeric(sd_loc) && sd_loc == 1) z_ix else call("*", sd_loc, z_ix)
        if (is.numeric(mu_ix) && mu_ix == 0) term else call("+", mu_ix, term)
      }
    })
    std_bare[[lv]] <- {
      z_name <- as.name(z_nm)
      term <- if (is.numeric(sd_e) && sd_e == 1) z_name else call("*", sd_e, z_name)
      if (is.numeric(mu_e) && mu_e == 0) term else call("+", mu_e, term)
    }
  }

  # Step C: Unwrap outcomes, inline, substitute standardized latents, symbolically affine-decompose
  outcomes <- list()
  fixed_parts <- list()
  latent_parts <- list()
  for (ov in observed) {
    nd <- nodes[[ov]]
    lk <- gllvam_extract_outcome_link(nd, allow_3pl = allow_3pl, disc_lats = disc_lats, inline_fn = inline_all)
    if (!lk$ok) {
      bitset[[lk$flag %||% "has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, lk$why)
      next
    }
    eta_std <- graph_substitute(graph_substitute(inline_all(lk$eta), std_map), std_bare)
    dec <- ir_linear_form(gllvam_open_functions(eta_std, z_syms), z_syms)
    if (is.null(dec$terms)) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("outcome `%s`: %s", ov, dec$why %||% "it sums over a latent variable"))
      next
    }
    outcomes[[ov]] <- list(
      name = ov, dist = lk$dist, link = lk$link,
      extra = lapply(lk$extra, inline_all),
      observed_n = decl$observed[[ov]] %||% NA_integer_
    )
    fixed_parts[[ov]] <- dec$c0
    by_plate <- list()
    for (zk in names(dec$terms)) {
      m <- regexec("^(\\.z_[^\\[]+)\\[(.+)\\]$", zk)
      parts <- regmatches(zk, m)[[1L]]
      if (length(parts) == 3L) {
        pl_raw <- trimws(parts[3L])
        # Multi-axis indexing like u[person, block] belongs to the first (primary) plate axis
        pl <- trimws(strsplit(pl_raw, ",", fixed = TRUE)[[1L]][1L])
        zbase <- parts[2L]
      } else {
        pl <- ".global"; zbase <- zk
      }
      by_plate[[pl]][[zbase]] <- dec$terms[[zk]]$coef
    }
    latent_parts[[ov]] <- by_plate
  }

  # Step D: Plate sizes, primary Layer 1 plate, bifactor star-tree check, Layer 2 (GMRF + smooth) & Layer 3 h
  plate_sizes <- list()
  for (ov in names(latent_parts)) {
    for (pl in names(latent_parts[[ov]])) {
      if (pl %in% names(data)) plate_sizes[[pl]] <- as.integer(max(as.integer(data[[pl]]), na.rm = TRUE))
    }
  }
  primary_plate <- if (length(plate_sizes) > 0L) names(which.max(unlist(plate_sizes))) else NA_character_

  non_lat_params <- setdiff(unknowns, latents)
  hyper_vars <- unique(unlist(lapply(cont_lats, function(lv) {
    nd <- nodes[[lv]]
    cands <- Filter(Negate(is.null), list(nd$args$sd, nd$args$sigma, nd$args$cov, nd$args$corr,
                                          if (length(nd$args) >= 2L) nd$args[[2L]] else NULL))
    unique(unlist(lapply(cands, \(e) intersect(all.vars(inline_all(e)), non_lat_params))))
  })))

  # 能力的標準差不受這個限制：能力已經積掉。它們太多時（例如每組一個）和其他參數一起用常態
  wide <- sum(vapply(hyper_vars, \(v) prod(dims[[v]] %||% 1L), 1)) > 15
  if (wide) hyper_vars <- Filter(\(v) prod(dims[[v]] %||% 1L) == 1, hyper_vars)
  shaping <- unique(unlist(lapply(nodes[non_lat_params], \(x) lapply(gllvam_shape_args(x), \(e) all.vars(inline_all(e))))))
  hyper_vars <- union(hyper_vars, intersect(shaping, non_lat_params))

  layer_of <- list()
  gmrf_blocks <- list()
  smooth_blocks <- list()
  hyper_specs <- list()

  for (p in non_lat_params) {
    dist <- nodes[[p]]$dist %||% "normal"
    bij <- gllvam_bijector_of(dist)
    p_dim <- as.integer(prod(dims[[p]] %||% 1L))
    is_h <- (p %in% hyper_vars) || (p_dim == 1L && bij != "identity")
    if (is_h) {
      layer_of[[p]] <- "layer3_h"
      dm_p <- as.integer(dims[[p]] %||% 1L)
      free_d <- if (bij %in% c("corr", "corr_cholesky") && length(dm_p) == 2L) {
        as.integer(dm_p[1L] * (dm_p[1L] - 1L) / 2L)
      } else if (bij == "cov" && length(dm_p) == 2L) {
        as.integer(dm_p[1L] * (dm_p[1L] + 1L) / 2L)
      } else {
        p_dim
      }
      hyper_specs[[p]] <- list(var = p, dist = dist, dim = free_d, nat_dim = p_dim, bijector_id = bij, prior_ast = nodes[[p]]$rhs)
    } else {
      layer_of[[p]] <- "layer2_u"
      if (bij == "identity" && dist == "normal") {
        gmrf_blocks[[p]] <- list(
          var = p, dim = p_dim,
          mean_ast = nodes[[p]]$args$mean %||% nodes[[p]]$args$mu %||% nodes[[p]]$args[[1L]] %||% quote(0),
          sd_ast = nodes[[p]]$args$sd %||% nodes[[p]]$args$sigma %||% nodes[[p]]$args[[2L]] %||% quote(1),
          linear_in_eta = TRUE
        )
      } else {
        smooth_blocks[[p]] <- list(
          var = p, dim = p_dim, dist = dist,
          bijector_id = bij, log_prior_ast = nodes[[p]]$rhs,
          linear_in_eta = (bij == "identity")
        )
      }
    }
  }

  l1_cont_vars <- character()
  prim_n <- if (!is.na(primary_plate)) plate_sizes[[primary_plate]] else NA_integer_
  for (ov in names(latent_parts)) {
    for (pl in names(latent_parts[[ov]])) {
      for (zb in names(latent_parts[[ov]][[pl]])) {
        orig_v <- sub("^\\.z_", "", zb)
        v_n1 <- as.integer((dims[[orig_v]] %||% 1L)[1L])
        is_primary <- identical(pl, primary_plate) ||
          (!is.na(prim_n) && identical(v_n1, prim_n) &&
             (identical(pl, ".global") || identical(plate_sizes[[pl]], prim_n)))
        if (is_primary) {
          layer_of[[orig_v]] <- "layer1_theta_std"
          l1_cont_vars <- unique(c(l1_cont_vars, orig_v))
        } else if (!(orig_v %in% l1_cont_vars)) {
          layer_of[[orig_v]] <- "layer2_u_centered"
          if (is.null(gmrf_blocks[[orig_v]])) {
            nd <- nodes[[orig_v]]
            gmrf_blocks[[orig_v]] <- list(
              var = orig_v, dim = as.integer(prod(dims[[orig_v]] %||% 1L)),
              mean_ast = nd$args$mean %||% nd$args$mu %||% nd$args[[1L]] %||% quote(0),
              sd_ast = nd$args$sd %||% nd$args$sigma %||% nd$args[[2L]] %||% quote(1),
              linear_in_eta = TRUE, centered = TRUE
            )
          }
        }
      }
    }
  }

  # Higher-order continuous latents feeding discrete Layer 1 latents (e.g. HO-DINA theta -> alpha)
  if (length(disc_lats) > 0L) {
    disc_rhs_vars <- unique(unlist(lapply(disc_lats, \(dv) all.vars(inline_all(nodes[[dv]]$rhs)))))
    for (lv in setdiff(cont_lats, c(l1_cont_vars, names(gmrf_blocks)))) {
      if (lv %in% disc_rhs_vars) {
        layer_of[[lv]] <- "layer1_theta_std"
        l1_cont_vars <- unique(c(l1_cont_vars, lv))
      }
    }
  }

  # Bifactor star-tree check (1 general factor + 1 multi-column specific factor indexed by (person, group))
  bifactor_tree <- NULL
  if (length(l1_cont_vars) >= 2L) {
    lens_l1 <- vapply(l1_cont_vars, \(v) length(dims[[v]] %||% 1L), integer(1))
    if (sum(lens_l1 == 1L) == 1L && sum(lens_l1 >= 2L) >= 1L) {
      bifactor_tree <- list(
        general_var = l1_cont_vars[lens_l1 == 1L][1L],
        specific_vars = l1_cont_vars[lens_l1 >= 2L]
      )
    }
  }

  # Discrete Layer 1 class count (C = prod K_c for joint multi-attribute DCMs)
  C_classes <- 1L
  if (length(disc_lats) > 0L) {
    for (dv in disc_lats) {
      layer_of[[dv]] <- "layer1_disc"
      nd <- nodes[[dv]]
      k_c <- if (identical(nd$dist, "bernoulli") || identical(nd$dist, "bern")) {
        dm_d <- dims[[dv]] %||% 1L
        if (length(dm_d) >= 2L) as.integer(2L^as.integer(dm_d[2L])) else 2L
      } else {
        {
          p <- nd$args[["p"]] %||% nd$args[["logit"]]
          # 只寫一個名稱時它就是那個向量，和單位一樣長也是
          gllvam_n_classes(inline_all(p), dims, data, if (is.name(p)) -1L else as.integer((dims[[dv]] %||% 1L)[1L]))
        }
      }
      if (is.na(k_c)) {
        bitset[["has_nonlinear_latent"]] <- TRUE
        reasons <- c(reasons, sprintf("the number of classes of `%s` cannot be read from `%s`; write the probabilities as one variable, such as p or p[g, ]",
          dv, deparse1(nd$args[["p"]] %||% nd$args[["logit"]])))
        k_c <- 1L
      }
      C_classes <- as.integer(C_classes * k_c)
    }
  }

  d_theta <- as.integer(sum(vapply(l1_cont_vars, \(v) {
    dm <- dims[[v]] %||% 1L
    if (length(dm) >= 2L) as.integer(dm[2L]) else 1L
  }, integer(1))))
  dim_h <- as.integer(sum(vapply(hyper_specs, `[[`, integer(1), "dim")))

  ledger <- data.frame(
    var = names(layer_of),
    layer = as.character(unlist(layer_of, use.names = FALSE)),
    dim = vapply(names(layer_of), \(v) as.integer(prod(dims[[v]] %||% 1L)), integer(1)),
    prior = vapply(names(layer_of), \(v) nodes[[v]]$dist %||% "unknown", character(1)),
    stringsAsFactors = FALSE
  )

  certified <- !any(bitset)
  view <- structure(list(
    schema_version = "1.0",
    certified = certified,
    feature_bitset = bitset,
    counts = list(
      d_theta = d_theta,
      is_bifactor = !is.null(bifactor_tree),
      C_classes = C_classes,
      dim_h = dim_h,
      q_u = as.integer(sum(vapply(c(gmrf_blocks, smooth_blocks), `[[`, integer(1), "dim")))
    ),
    refusal_reasons = unique(reasons),
    slot1_outcomes = outcomes,
    slot2_fixed = fixed_parts,
    slot3_latent = list(
      layer1_cont = list(vars = l1_cont_vars, plate = primary_plate, d_theta = d_theta,
                         by_outcome = latent_parts, bifactor_tree = bifactor_tree),
      layer1_disc = list(vars = disc_lats, C_classes = C_classes, is_joint_dcm = length(disc_lats) > 1L),
      layer2_u = list(gmrf_blocks = gmrf_blocks, smooth_blocks = smooth_blocks)
    ),
    slot4_priors_hyper = list(names = names(hyper_specs), dim_h = dim_h, specs = hyper_specs),
    slot5_structure = list(
      primary_plate = primary_plate,
      plate_sizes = plate_sizes,
      layer_of = layer_of,
      certification_ledger = ledger
    )
  ), class = "jaba_gllvam_view")

  g$cache[[cache_key]] <- list(act_key = act_key, view = view)
  view
}

#' Validate a `jaba_gllvam_view` against structural rules and a method's capability limits
#'
#' Stops with a structured diagnostic naming offending nodes, active flags, and a runnable fallback
#' when the graph fails structural GLLVAM certification or exceeds the method's dimensional budget.
#'
#' @param view A `jaba_gllvam_view` from [graph_gllvam_view()].
#' @param method Optional `jaba_method` with `capabilities`.
#' @return Invisibly `TRUE` when valid.
#' @export
graph_gllvam_validate <- function(view, method = NULL) {
  if (!inherits(view, "jaba_gllvam_view")) {
    stop("graph_gllvam_validate: `view` must come from graph_gllvam_view()", call. = FALSE)
  }
  errs <- character()
  if (!isTRUE(view$certified)) {
    active <- names(view$feature_bitset)[view$feature_bitset]
    errs <- c(errs, sprintf("Non-GLLVAM structural flags active: %s", paste(active, collapse = ", ")))
    if (length(view$refusal_reasons) > 0L) {
      errs <- c(errs, paste0("  - ", view$refusal_reasons))
    }
  }
  caps <- if (inherits(method, "jaba_method")) method$capabilities else NULL
  if (!is.null(caps)) {
    cnt <- view$counts
    mname <- method$name %||% "method"
    if (!is.null(caps$max_d_theta) && is.finite(caps$max_d_theta) &&
        !isTRUE(cnt$is_bifactor) && cnt$d_theta > caps$max_d_theta) {
      errs <- c(errs, sprintf("%s() requires d_theta <= %d (got %d); use variational(theta = \"normal\") or jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_d_theta), as.integer(cnt$d_theta)))
    }
    if (!is.null(caps$max_C) && is.finite(caps$max_C) && cnt$C_classes > caps$max_C) {
      errs <- c(errs, sprintf("%s() requires discrete classes C <= %d (got %d); use jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_C), as.integer(cnt$C_classes)))
    }
    if (!is.null(caps$max_dim_h) && is.finite(caps$max_dim_h) && cnt$dim_h > caps$max_dim_h) {
      errs <- c(errs, sprintf("%s() requires dim(h) <= %d (got %d); use jaba.rcpp::gibbs().",
                              mname, as.integer(caps$max_dim_h), as.integer(cnt$dim_h)))
    }
  }
  if (length(errs) > 0L) {
    stop(paste(c(
      "Graph is not eligible for this GLLVAM backend:",
      errs,
      "Fallback: run fit(g, jaba.rcpp::gibbs()) (or fit(g, jaba.rcpp::ecm()) for point estimation)."
    ), collapse = "\n"), call. = FALSE)
  }
  invisible(TRUE)
}
