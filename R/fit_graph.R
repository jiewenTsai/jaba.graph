# 三個引擎共同的算圖界面：fit(圖, 方法)。方法是一個物件，帶著引擎的名稱和引數。
# 這裡只檢查圖和方法合不合，真正的計算由引擎的 fit_graph() 方法做

#' @importFrom generics fit
#' @export
generics::fit

#' Fit a graph
#'
#' `fit(g, method)` computes one target in one way. The method is a call such as `jaba.rcpp::ecm()` or `jaba.rcpp::gibbs()`, and says
#' which engine does the work. The fit stops when the graph does not say how to treat a variable that has a value for every
#' person or item, and prints the lines you can run instead.
#'
#' @param object A graph from [jaba_graph()], after [integrate_out()] and the other actions.
#' @param method A method, for example `jaba.rcpp::ecm()`.
#' @param ... Not used.
#' @return The fit of the engine.
#' @export
fit.jaba_graph <- function(object, method, ...) {
  if (missing(method) || !inherits(method, "jaba_method")) {
    stop("fit(): give a method, for example fit(g, jaba.rcpp::ecm())", call. = FALSE)
  }
  if (...length() > 0L) stop(sprintf("fit(): the settings go inside the method: fit(g, %s(...))", method$name), call. = FALSE)
  name <- substitute(object)
  graph_check_fit(object, method, if (is.name(name) && !identical(name, quote(.))) as.character(name) else graph_code(object$actions))
  graph_fit_result(fit_graph(graph_default_crossed(object, method), object), object, method)
}

#' For packages that fit graphs
#'
#' An engine makes its methods with `graph_method()` and registers a `fit_graph()` method for the class
#' `jaba_method_<name>`. `graph_marked_model()` gives the model with the integration method of every variable written in.
#' @param name Name of the method, such as `"ecm"`.
#' @param objective `"map"`, `"ml"`, or `NULL` for a method that gives the posterior.
#' @param integral `NULL`, one integration method, or a named list of them.
#' @param args Named list of the other settings.
#' @param method A method from `graph_method()`.
#' @param g A graph.
#' @param default Named list: the integration method of each variable that `integral` does not mention.
#' @details `graph_default_grid()` gives `integral` with [grid()] for each variable in which the likelihood has a kink, and
#'   for the variables of a bifactor model, when the user did not name a method for them. It says so.
#' @return `graph_method()`: an object of class `jaba_method`. `fit_graph()`: a fit. `graph_marked_model()`: a model.
#' @export
#' @keywords internal
# Legacy default capabilities for callers that invoke the 4-argument graph_method()
# (notably zero-edit frozen jaba.rtmb: direct_max, elgm, nuts).
graph_legacy_capabilities <- function(name) {
  base <- list(
    mode = "point",
    supports_actions = c("integrate_out", "profile_out", "condition_out"),
    supports_crossed_mixed = FALSE,
    requires_gllvam = FALSE,
    max_d_theta = Inf,
    max_C = Inf,
    max_dim_h = Inf,
    supports_fix_integrated = FALSE,
    has_marginal_lik = FALSE
  )
  over <- switch(name,
    ecm = list(mode = "point", supports_actions = c("integrate_out", "profile_out", "condition_out"), has_marginal_lik = TRUE),
    direct_max = list(mode = "point", supports_actions = c("integrate_out", "profile_out"), has_marginal_lik = TRUE),
    gibbs = list(mode = "mcmc", supports_actions = c("integrate_out", "condition_out", "cut_from"), supports_crossed_mixed = TRUE, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    nuts = list(mode = "mcmc", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, has_marginal_lik = FALSE),
    elgm = list(mode = "bayes", supports_actions = "integrate_out", has_marginal_lik = TRUE),
    vi = list(mode = "vi", supports_actions = "integrate_out", has_marginal_lik = FALSE),
    cvb = list(mode = "bayes", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, requires_gllvam = TRUE, max_d_theta = 6L, max_C = 64L, max_dim_h = 15L, supports_fix_integrated = TRUE, has_marginal_lik = TRUE),
    cvi = list(mode = "vi", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, requires_gllvam = TRUE, max_d_theta = 6L, max_C = 64L, max_dim_h = 15L, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    gvaq = list(mode = "vi", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, requires_gllvam = TRUE, max_d_theta = Inf, max_C = 64L, max_dim_h = 0L, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    gva = list(mode = "vi", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, requires_gllvam = TRUE, max_d_theta = Inf, max_C = 64L, max_dim_h = 0L, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    iwvi = list(mode = "vi", supports_actions = "integrate_out", supports_crossed_mixed = TRUE, requires_gllvam = TRUE, max_d_theta = Inf, max_C = 64L, max_dim_h = 0L, supports_fix_integrated = TRUE, has_marginal_lik = FALSE),
    list()
  )
  utils::modifyList(base, over)
}

graph_method <- function(name, objective = NULL, integral = NULL, args = list(), capabilities = NULL) {
  # 使用者寫的那一行，停下時照抄
  up <- sys.parent()
  call <- if (up > 0L && identical(deparse1(sys.call(up)[[1L]]), name)) match.call(sys.function(up), sys.call(up), envir = parent.frame(2L))
  caps <- graph_legacy_capabilities(name)
  if (!is.null(capabilities)) caps <- utils::modifyList(caps, capabilities)
  structure(list(name = name, objective = objective, integral = integral, args = args, capabilities = caps, call = call),
    class = c(paste0("jaba_method_", name), "jaba_method"))
}

#' @rdname graph_method
#' @export
fit_graph <- function(method, g) UseMethod("fit_graph")

#' @export
fit_graph.default <- function(method, g) stop(sprintf("fit(): no loaded package can run %s()", method$name), call. = FALSE)

#' @export
print.jaba_method <- function(x, ...) {
  show <- Filter(Negate(is.null), c(list(objective = x$objective, integral = x$integral), x$args))
  cat(sprintf("%s(%s)\n", x$name, paste(names(show), vapply(show, \(v) if (inherits(v, "jaba_integral")) format(v) else deparse1(v), ""), sep = " = ", collapse = ", ")))
  invisible(x)
}

# 每個方法能接受哪些動作
graph_can <- list(
  ecm = c("integrate_out", "profile_out", "condition_out"), direct_max = c("integrate_out", "profile_out"),
  gibbs = c("integrate_out", "condition_out", "cut_from"), nuts = "integrate_out", elgm = "integrate_out", vi = "integrate_out")

# 圖和方法合不合。不合就停下，印出可以跑的那幾行
graph_check_fit <- function(g, method, name = "g") {
  treated <- graph_treated(g)
  caps <- method$capabilities %||% graph_legacy_capabilities(method$name)
  maximises <- identical(caps$mode, "point")
  self <- sprintf("%s()", method$name)
  without <- \(do) graph_code(Filter(\(a) !a$do %in% do, g$actions))
  graph_check_predictions(g)
  if (!isTRUE(caps$supports_fix_integrated)) {
    for (v in graph_with(g, "integrate_out")) if (isTRUE(g$nodes[[v]]$fixed)) {
      graph_stop(sprintf("`%s` has elements held by fix(), and %s cannot integrate out the others alone.", v, self),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) length(a$vars) > 0L, lapply(g$actions, \(a) utils::modifyList(a, list(vars = setdiff(a$vars, v))))))))
    }
  }
  if (method$name == "vi") graph_stop("vi() is not open yet.", sprintf("fit(%s, ecm())", name))
  allowed_actions <- caps$supports_actions %||% graph_can[[method$name]] %||% names(graph_verbs)
  bad <- setdiff(treated, allowed_actions)
  if ("profile_out" %in% bad) {
    v <- paste(names(treated)[treated == "profile_out"], collapse = ", ")
    names_ <- names(treated)[treated == "profile_out"]
    graph_stop(sprintf("%s cannot follow profile_out(%s): a fit cannot maximise %s and draw the rest.", self, v, paste0("`", names_, "`", collapse = " and ")),
      sprintf("fit(%s, %s)", without("profile_out"), self))
  }
  if ("condition_out" %in% bad) {
    v <- names(treated)[treated == "condition_out"][1L]
    graph_stop(sprintf("%s cannot use the conditional likelihood from condition_out(%s).", self, v), sprintf("fit(%s, %s)", name, c("gibbs()", "ecm()")))
  }
  if ("cut_from" %in% bad) {
    a <- Filter(\(a) a$do == "cut_from", g$actions)[[1L]]
    graph_stop(sprintf("After cut_from(), only gibbs() can leave `%s` out of the step for `%s`.", a$from, a$vars), sprintf("fit(%s, gibbs())", name))
  }
  if (method$name == "nuts") graph_check_nuts(g, treated, method)
  if (maximises || identical(caps$mode, "bayes") || identical(caps$mode, "vi")) graph_check_maximised(g, method, name)
  if (isTRUE(caps$requires_gllvam)) {
    view <- graph_gllvam_view(g)
    graph_gllvam_validate(view, method)
  }
  graph_check_quantile(g)
  graph_note_missing(g)
  if (maximises) graph_note_maximised(g)
  invisible(TRUE)
}

# 沒有資料讀到的未觀察節點是預測，不能擬合
graph_check_predictions <- function(g) {
  read <- unique(unlist(lapply(g$nodes, \(x) graph_kids(g, x))))
  for (x in g$nodes) if (x$op == "~" && !x$observed && !x$name %in% names(g$data) && !x$name %in% read) {
    graph_stop(sprintf("`%s` is a prediction: it is not observed and no data read it.", x$name), more = "Take it out of the model. After the fit, use predict() or simulate().")
  }
}

# NUTS 要抽所有連續的變數，離散的要先加總
graph_check_nuts <- function(g, treated, method = NULL) {
  discrete <- vapply(g$nodes, \(x) isTRUE(x$dist %in% dsl_discrete), NA)
  out <- names(treated)[treated == "integrate_out"]
  summed <- out[discrete[out]]
  sum_out <- \(v) graph_code(if (length(v) > 0L) list(list(do = "integrate_out", vars = v)))
  if (!isTRUE(method$args$laplace)) {
    bad <- out[!discrete[out]]
    if (length(bad) > 0L) {
      graph_stop(sprintf("nuts() must also draw `%s`, but the graph has it integrated out.", bad[1L]), sprintf("fit(%s, nuts())", sum_out(summed)))
    }
  }
  left <- Filter(\(v) discrete[[v]] && !v %in% out, graph_unknown(g))
  if (length(left) > 0L) {
    graph_stop(sprintf("nuts() cannot draw `%s`, because it is discrete.", left[1L]), sprintf("fit(%s, nuts())", sum_out(c(summed, left))))
  }
}

# 缺失的作答只是拿掉那幾列
graph_note_missing <- function(g) {
  size <- graph_size(g)
  for (x in g$nodes) if (x$observed && !x$name %in% graph_unknown(g)) {
    n <- prod(size[[x$name]]$dim)
    lost <- n - size[[x$name]]$observed
    if (lost > 0) message(sprintf("%d missing value%s of `%s` left out; %d stay.", lost, if (lost == 1) "" else "s", x$name, n - lost))
  }
}

# 取最大的變數有索引欄時說一聲：每人一個值的話，係數、標準誤和 AIC 都不能用。從圖分不出來，所以一定印
graph_note_maximised <- function(g, what = NULL) {
  cols <- graph_columns(g)
  v <- Filter(\(v) length(cols[[v]]) > 0L, setdiff(graph_unknown(g), graph_with(g, c("integrate_out", "condition_out"))))
  if (length(v) == 0L) return(invisible())
  each <- paste(sprintf("`%s` (index %s)", v, vapply(cols[v], paste, "", collapse = ", ")), collapse = ", ")
  message(sprintf("Maximised: %s. If a variable here has one value per person, the coefficients are biased, and AIC and standard errors are not valid.", each))
}

# 取最大的方法：每個需要決定的變數都要處理過，而且真的有最大值
graph_check_maximised <- function(g, method, name) {
  treated <- graph_treated(g)
  removed <- names(treated)[treated %in% c("integrate_out", "condition_out")]
  profiled <- names(treated)[treated == "profile_out"]
  self <- sprintf("%s(%s)", method$name, if (identical(method$objective, "ml")) "objective = \"ml\"" else "")
  # 從還沒取最大的圖寫起，加上要積掉的
  first <- Filter(\(a) a$do != "profile_out", g$actions)
  with_int <- \(v) graph_code(c(first, list(list(do = "integrate_out", vars = v))))
  # 標準差也取最大的變數沒有最大值
  scales <- lapply(stats::setNames(nm = profiled), \(v) setdiff(graph_scale_of(g, v), removed))
  for (v in profiled) if (length(scales[[v]]) > 0L) {
    graph_stop(sprintf("`%s` cannot be maximised together with its SD `%s`: there is no maximum.", v, scales[[v]][1L]),
      sprintf("fit(%s, %s)", with_int(v), self), "Or give the SD a number in the model.")
  }
  open <- graph_undeclared(g, names(treated), removed)
  if (nrow(open) > 0L) {
    # 觀察變數缺了幾個值，又被別的節點讀到
    gaps <- Filter(\(v) isTRUE(g$nodes[[v]]$observed), open$node)
    if (length(gaps) > 0L) {
      graph_stop(sprintf("`%s` has missing values and another variable reads it, so the missing values are unknowns.", gaps[1L]),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions))),
        sprintf("Or leave out the rows without `%s`.", gaps[1L]))
    }
    what <- paste(sprintf("`%s`%s", open$node, ifelse(nzchar(open$index), sprintf(" (index %s)", open$index), "")), collapse = " and ")
    caps_m <- method$capabilities %||% graph_legacy_capabilities(method$name)
    can_max <- identical(caps_m$mode, "point") && !any(vapply(open$node, \(v) length(setdiff(graph_scale_of(g, v), removed)) > 0L, NA)) &&
      !any(vapply(open$node, \(v) g$nodes[[v]]$dist %in% dsl_discrete, NA))
    ml_stops <- identical(method$objective, "ml") && length(graph_ml_loses(g, removed, union(profiled, open$node))) > 0L
    max_self <- if (ml_stops) sprintf("%s(objective = \"map\")", method$name) else self
    nothing <- length(removed) == 0L
    choose <- if (nothing && nrow(open) > 1L) open$node else list(open$node)
    graph_stop(sprintf("The graph does not say how to treat %s.%s", what,
      if (nothing && nrow(open) > 1L) "\n  Integrate out the variable that has one value per person. Run one of these:" else ""),
      c(vapply(choose, \(v) sprintf("fit(%s, %s)", with_int(v), self), ""),
        # 單位不同的變數（人在學校裡），ecm() 不一定能一起積掉
        if (!nothing && !all(open$node %in% graph_same_unit(g, removed))) sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions))),
        if (can_max) sprintf("fit(%s, %s)", graph_code(c(g$actions, list(list(do = "profile_out", vars = open$node)))), max_self)),
      if (nothing && length(unique(open$index)) > 1L) "If all of them are fixed group effects, write them as X %*% beta in the model.")
  }
  if (identical(method$objective, "ml")) {
    lost <- graph_ml_loses(g, removed, setdiff(graph_unknown(g), removed))
    if (length(lost) > 0L) {
      nothing <- length(removed) == 0L
      graph_stop(sprintf("With objective = \"ml\", `%s` loses its distribution, and some of its values may have no finite maximum.", lost[1L]),
        c(vapply(if (nothing) lost else lost[1L], \(v) sprintf("fit(%s, %s)", with_int(v), self), ""), sprintf("fit(%s, %s(objective = \"map\"))", name, method$name)))
    }
    graph_check_left_out(g, method, name, removed)
    graph_check_origin(g, method, name)
  }
}

# mixture() 在 IR 裡換了名稱，用使用者寫的那一行
graph_line_name <- function(g, node) {
  if (node %in% names(g$nodes)) return(node)
  setdiff(names(g$nodes)[vapply(g$nodes, \(x) isTRUE(x$observed), NA)], names(graph_ir(g)$def))[1L]
}

# "ml" 時原點和尺度要定住，見 R/graph_origin.R。讀不懂的行只警告，照跑
graph_check_origin <- function(g, method, name) {
  x <- graph_origin(g)
  say <- \(v) paste0("`", v, "`", collapse = " and ")
  if (x$status == "not read") {
    of <- if (length(x$latent) > 0L) sprintf("the origin and scale of %s", say(x$latent)) else "its parameters"
    warning(sprintf("Origin not checked: the line for `%s` cannot be read, so %s may not be fixed.", graph_line_name(g, x$line$node), of), call. = FALSE)
    return(invisible())
  }
  for (b in names(x$note)) message(sprintf("`%s` is not fixed, only `%s` is. Read `%s`, not `%s`.", x$note[[b]], b, b, x$note[[b]]))
  if (x$status == "fixed") return(invisible())
  what <- unique(c(x$latent, x$moves$node))
  if (x$kind == "centring") {
    graph_stop(sprintf("With objective = \"ml\", `%s` is not fixed: its values can change together and every line stays the same.", what),
      more = if (prod(graph_size(g)[[what]]$dim) == max(graph_size(g)[[what]]$dim)) {
        sprintf("In the model, write the centring on its own line, for example %s <- %s0 - mean(%s0), then use %s.", what, what, what, what)
      } else sprintf("In the model, give `%s` a fixed value in each row that moves, with fix(), or use objective = \"map\".", what))
  }
  graph_stop(c(switch(x$kind,
    level = sprintf("With objective = \"ml\", the level of %s is not fixed.", say(what)),
    scale = sprintf("With objective = \"ml\", the scale of %s is not fixed.", say(what)),
    trade = sprintf("With objective = \"ml\", %s %s not fixed: %s and every line stays the same.", say(what), if (length(what) > 1L) "are" else "is",
      if (length(what) > 1L) "they can change together" else "its values can change together")),
    "Change the model, for example:", paste0("  ", x$fix), "Or keep the priors."),
    sprintf("fit(%s, %s(objective = \"map\"))", name, method$name))
}

# 取最大而在 "ml" 時不能取最大的變數（只看索引欄）：
#   什麼都沒處理，而且有兩個以上不同索引欄的變數取最大；或含有所有積掉的變數共同的欄；
#   或沒有共同的欄，而包含其中一個積掉的變數全部的欄，還有別的欄
graph_ml_loses <- function(g, removed, maximised) {
  cols <- graph_columns(g)
  maximised <- Filter(\(v) length(cols[[v]]) > 0L && !g$nodes[[v]]$dist %in% dsl_discrete, maximised)
  if (length(removed) == 0L) {
    sets <- unique(lapply(cols[maximised], sort))
    return(if (length(sets) > 1L) maximised else character())
  }
  held <- Filter(length, cols[removed])
  if (length(held) == 0L) return(character())
  unit <- Reduce(intersect, held)
  Filter(\(v) if (length(unit) > 0L) all(unit %in% cols[[v]]) else any(vapply(held, \(h) all(h %in% cols[[v]]) && !all(cols[[v]] %in% h), NA)), maximised)
}

# "ml" 拿掉取最大的變數的先驗，只出現在那些先驗裡的參數就不在目標裡了
graph_check_left_out <- function(g, method, name, removed) {
  unknown <- setdiff(graph_unknown(g), removed)
  size <- graph_size(g)
  in_target <- unique(unlist(lapply(Filter(\(x) x$op == "~" && (size[[x$name]]$observed > 0L || x$name %in% removed), g$nodes), \(x) graph_roots(g, x$rhs))))
  gone <- setdiff(unknown, in_target)
  if (length(gone) == 0L) return(invisible())
  readers <- Filter(\(x) x$op == "~" && gone[1L] %in% graph_roots(g, x$rhs), g$nodes)
  if (length(readers) == 0L) return(invisible())
  b <- readers[[1L]]$name
  first <- Filter(\(a) a$do != "profile_out", g$actions)
  graph_stop(sprintf("With objective = \"ml\", `%s` is no longer in the target, because `%s` was maximised and lost its distribution.", gone[1L], b),
    c(sprintf("fit(%s, %s(objective = \"ml\"))", graph_code(c(first, list(list(do = "integrate_out", vars = b)))), method$name),
      sprintf("fit(%s, %s(objective = \"map\"))", name, method$name)))
}

# v 的先驗裡，尺度那幾個引數讀到的未知數；寫在外面的 sb * z[item] 也算
graph_scale_of <- function(g, v) {
  x <- g$nodes[[v]]
  inside <- unlist(lapply(x$args[names(x$args) %in% c("sigma", "sd", "cov", "prec", "s", "scale")], \(e) graph_roots(g, e)))
  outside <- attr(graph_outer_scale(g, graph_columns(g), character()), "by")[[v]]
  unique(c(inside, outside))
}

#' @rdname graph_method
#' @export
graph_integrals <- function(g, integral) graph_integral(integral, graph_with(g, "integrate_out"))

#' @rdname graph_method
#' @export
graph_marked_model <- function(g, integral = NULL, default = list()) {
  out <- graph_with(g, "integrate_out")
  # 舊標記的變數保留它自己的方法；|> latent() 則交由引擎依分配自動選取（連續 quadrature / 離散 enumerate）
  marked <- names(g$nodes)[vapply(g$nodes, \(x) !is.null(x$mark) && !identical(x$mark, "latent"), NA)]
  how <- graph_integral(integral, out)
  spec <- lapply(stats::setNames(nm = out), \(v) {
    if (!is.null(how[[v]])) return(graph_mark(how[[v]]))
    if (v %in% marked) return(NULL)
    default[[v]] %||% if (g$nodes[[v]]$dist %in% dsl_discrete) "enumerate" else "quadrature"
  })
  spec <- Filter(Negate(is.null), spec)
  model <- if (length(spec) == 0L) g$model else do.call(dsl_set_inference, c(list(g$model), spec))
  # 引擎只積掉圖上寫的變數，其他的不能自己決定
  attr(model, "integrated") <- out
  model
}

#' @rdname graph_method
#' @export
graph_default_grid <- function(g, integral = NULL) {
  open <- setdiff(graph_with(g, "integrate_out"), names(graph_integrals(g, integral)))
  for (v in graph_kinked(g, open)) {
    message(sprintf("`%s` is integrated on one grid for everybody, because the likelihood has a kink in it: integral = grid().", v))
    integral <- c(graph_integrals(g, integral), stats::setNames(list(grid()), v))
  }
  two <- graph_bifactor(g)
  open <- setdiff(two, names(graph_integrals(g, integral)))
  if (length(open) > 0L) {
    message(sprintf("%s are integrated on one grid for everybody, because one is inside the other (a bifactor or two-level model): integral = grid().", paste(sprintf("`%s`", two), collapse = " and ")))
    integral <- c(graph_integrals(g, integral), stats::setNames(rep(list(grid()), length(open)), open))
  }
  integral
}

# 交叉的隨機效果（人和題目都積掉）：不支援混合交叉的方法才強制全用 laplace()
graph_default_crossed <- function(g, method) {
  caps <- method$capabilities %||% graph_legacy_capabilities(method$name)
  if (isTRUE(caps$supports_crossed_mixed) || identical(caps$mode, "mcmc")) return(method)
  v <- graph_crossed(g)
  if (length(v) == 0L) return(method)
  how <- graph_integrals(g, method$integral)
  other <- names(Filter(\(x) x$name != "laplace", how))
  each <- paste(sprintf("%s = laplace()", v), collapse = ", ")
  if (length(intersect(other, v)) > 0L) {
    graph_stop(sprintf("%s are crossed, so nodes for each unit do not work: only laplace() can integrate them out together.", paste0("`", v, "`", collapse = " and ")),
      c(sprintf("fit(%s, %s(%sintegral = list(%s)))", graph_code(g$actions), method$name, if (identical(method$objective, "ml")) "objective = \"ml\", " else "", each),
        sprintf("fit(%s, gibbs())", graph_code(Filter(\(a) !a$do %in% c("integrate_out", "profile_out"), g$actions)))))
  }
  open <- setdiff(v, names(how))
  if (length(open) > 0L) {
    message(sprintf("%s are integrated with laplace(), because they are crossed: integral = list(%s).", paste0("`", v, "`", collapse = " and "), each))
    method$integral <- c(how, stats::setNames(rep(list(laplace()), length(open)), open))
  }
  method
}

# 積掉的連續變數裡，互相交叉的：先用宣告層索引欄檢查，避免觸發列級 IR 展開
graph_crossed <- function(g) {
  vars <- Filter(\(v) !g$nodes[[v]]$dist %in% dsl_discrete && (is.null(g$nodes[[v]]$mark) || identical(g$nodes[[v]]$mark, "latent")), graph_with(g, "integrate_out"))
  if (length(vars) < 2L) return(character())
  cols <- graph_columns(g)
  # Fast declaration-level check when every variable maps to a single aligned observation-length index column in g$data
  n_obs_ref <- unique(vapply(Filter(\(x) isTRUE(x$observed), g$nodes), \(x) prod(graph_size(g)[[x$name]]$dim), numeric(1)))
  if (length(n_obs_ref) == 1L &&
      all(vapply(vars, \(v) length(cols[[v]]) == 1L && cols[[v]] %in% names(g$data) && length(g$data[[cols[[v]]]]) == n_obs_ref, logical(1)))) {
    many <- \(a, b) {
      ok <- !is.na(a) & !is.na(b)
      a <- a[ok]; b <- b[ok]
      if (length(a) < 2L) return(FALSE)
      key <- paste0(a, "\r", b)
      keep <- !duplicated(key)
      anyDuplicated(a[keep]) > 0L && anyDuplicated(b[keep]) > 0L
    }
    hit <- vapply(vars, \(v) any(vapply(setdiff(vars, v), \(w) many(g$data[[cols[[v]]]], g$data[[cols[[w]]]]), NA)), NA)
    return(if (any(hit)) vars else character())
  }
  ir <- graph_ir(g)
  row <- which(ir$row_obs & ir$row_stoch)
  unit <- lapply(stats::setNames(nm = vars), \(v) ir_unit_labels(ir, v)$unit_gid[row])
  many <- \(a, b) {
    p <- unique(cbind(a, b)[!is.na(a) & !is.na(b), , drop = FALSE])
    anyDuplicated(p[, 1L]) > 0L && anyDuplicated(p[, 2L]) > 0L
  }
  hit <- vapply(vars, \(v) any(vapply(setdiff(vars, v), \(w) many(unit[[v]], unit[[w]]), NA)), NA)
  # 有一對交叉時，全部都相連
  if (any(hit)) vars else character()
}

# 雙因子：先用宣告層形狀檢查（至少一個多維特定因子），無多維變數時直接回傳空集合避免展開 IR
graph_bifactor <- function(g) {
  vars <- Filter(\(v) !g$nodes[[v]]$dist %in% c(dsl_discrete, "multi_normal"), graph_with(g, "integrate_out"))
  if (length(vars) < 2L || length(vars) != length(graph_with(g, "integrate_out"))) return(character())
  sz <- graph_size(g)
  if (!any(vapply(vars, \(v) length(sz[[v]]$dim) >= 2L, logical(1)))) return(character())
  ir <- graph_ir(g)
  est <- ir_unknown_vars(ir)
  found <- if (length(vars) == 2L) ir_detect_bifactor(ir, vars, est) else ir_detect_bifactor_multi(ir, vars, est, ir_determ_templates(ir)$templates)
  if (is.null(found)) character() else vars
}

# 積掉的連續變數裡，概似對它有轉折的。每人自己的節點在那裡放不準
graph_kinked <- function(g, vars) {
  bends <- c("abs", "max", "min", "pmax", "pmin", "step", "ifelse", "sign")
  vars <- Filter(\(v) !g$nodes[[v]]$dist %in% dsl_discrete, vars)
  hit <- character()
  walk <- function(e, inside) {
    if (missing(e) || !is.call(e)) return()
    inside <- inside || (is.name(e[[1L]]) && as.character(e[[1L]]) %in% bends)
    if (inside) hit <<- c(hit, graph_roots(g, e))
    for (p in as.list(e)[-1L]) if (!missing(p)) walk(p, inside)
  }
  for (x in g$nodes) if (x$op == "~" && !x$name %in% vars) {
    walk(graph_unfold(g, x$rhs), FALSE)
    if (x$dist %in% c("asymmetric_laplace", "double_exponential")) hit <- c(hit, graph_roots(g, x$args$mu))
  }
  intersect(vars, hit)
}

# 積分方法寫成模型的標記。x$n 會部分比對到 x$name，所以用 [["n"]]
graph_mark <- function(x) {
  Filter(Negate(is.null), switch(x$name, quadrature = list("quadrature", points = x[["n"]]), grid = list("grid", nodes = x$nodes %||% if (!is.null(x[["n"]])) seq(-7, 7, length.out = x[["n"]])), list(x$name)))
}

# integral = 寫一個方法時給唯一的連續變數，寫清單時照名稱
graph_integral <- function(integral, vars) {
  if (is.null(integral)) return(list())
  if (inherits(integral, "jaba_integral")) {
    if (length(vars) != 1L) {
      stop(sprintf("fit(): %d variables are integrated out; name each one: integral = list(%s = ...)", length(vars), if (length(vars) > 0L) vars[1L] else "theta"), call. = FALSE)
    }
    return(stats::setNames(list(integral), vars))
  }
  ok <- is.list(integral) && !is.null(names(integral)) && all(vapply(integral, inherits, NA, "jaba_integral"))
  if (!ok) stop("fit(): `integral` is a method such as quadrature(21), or a list with names: list(theta = quadrature(21))", call. = FALSE)
  bad <- setdiff(names(integral), vars)
  if (length(bad) > 0L) stop(sprintf("fit(): `integral` names `%s`, which is not integrated out", bad[1L]), call. = FALSE)
  integral
}

#' How to integrate a variable
#'
#' Used inside a method: `ecm(integral = quadrature(41))`, or `ecm(integral = list(theta = quadrature(41), u = laplace()))`.
#'
#' `quadrature()` places the nodes around the posterior of each person. `grid()` uses the same nodes for all persons: more
#' nodes are needed, but it also works for a posterior with two peaks or a likelihood with a kink. `laplace()` uses the mode
#' and the curvature there.
#' @param n Number of nodes. For `grid()` in `direct_max()` and `elgm()` they are spread evenly from -7 to 7.
#' @param nodes Positions of the nodes, the same for all persons.
#' @return An object of class `jaba_integral`.
#' @name integrals
NULL

#' @rdname integrals
#' @export
quadrature <- function(n = NULL) graph_integral_of("quadrature", n = graph_count(n))

#' @rdname integrals
#' @export
grid <- function(n = NULL, nodes = NULL) {
  if (!is.null(n) && !is.null(nodes)) stop("grid(): give `n` or `nodes`, not both", call. = FALSE)
  if (!is.null(nodes) && (!is.numeric(nodes) || length(nodes) < 2L || anyNA(nodes))) stop("grid(): `nodes` must be at least two numbers", call. = FALSE)
  graph_integral_of("grid", n = graph_count(n), nodes = nodes)
}

#' @rdname integrals
#' @export
laplace <- function() graph_integral_of("laplace")

graph_count <- function(n) {
  if (is.null(n)) return()
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != round(n)) stop("the number of nodes must be one whole number", call. = FALSE)
  as.integer(n)
}

graph_integral_of <- function(kind, ...) structure(c(list(name = kind), Filter(Negate(is.null), list(...))), class = "jaba_integral")

#' @export
format.jaba_integral <- function(x, ...) {
  a <- unclass(x)[-1L]
  sprintf("%s(%s)", x$name, paste(ifelse(names(a) == "n", "", paste(names(a), "= ")), vapply(a, \(v) deparse1(if (is.integer(v)) as.numeric(v) else v), ""), sep = "", collapse = ", "))
}
#' @export
print.jaba_integral <- function(x, ...) cat(format(x), "\n", sep = "")

#' @rdname graph_method
#' @export
graph_method_dots <- function(name, ...) {
  extra <- names(list(...)) %||% rep("", ...length())
  caps <- graph_legacy_capabilities(name)
  if ("objective" %in% extra) graph_stop(sprintf("%s() has no `objective`: it %s the posterior.", name, if (identical(caps$mode, "bayes") || identical(caps$mode, "vi")) "approximates" else "draws from"), sprintf("fit(m, %s())", name))
  if (...length() > 0L) stop(sprintf("%s(): unknown argument%s", name, if (any(nzchar(extra))) paste0(" `", extra[nzchar(extra)][1L], "`") else ""), call. = FALSE)
}
