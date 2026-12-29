# Declaration-level GLLVAM 5-slot canonical view & 4-flag structural-feature bitset.
# Operates strictly on g$nodes and ir_compile_decls(g) in O(#decls) time — NEVER calls graph_ir(g).

gllvam_ast_sub <- function(expr, env_map) {
  if (is.name(expr)) {
    nm <- as.character(expr)
    if (nm %in% names(env_map) && !is.function(env_map[[nm]])) return(env_map[[nm]])
    return(expr)
  }
  if (!is.call(expr)) return(expr)
  if (identical(expr[[1L]], as.name("[")) && is.name(expr[[2L]])) {
    nm <- as.character(expr[[2L]])
    if (nm %in% names(env_map) && is.function(env_map[[nm]])) {
      ix <- as.list(expr)[-(1:2)]
      ix <- lapply(ix, gllvam_ast_sub, env_map = env_map)
      return(env_map[[nm]](ix))
    }
  }
  as.call(lapply(as.list(expr), function(a) if (missing(a)) quote(expr = ) else gllvam_ast_sub(a, env_map)))
}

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
    if (!is.null(args$log)) return(list(ok = TRUE, dist = dist, link = "log", eta = args$log, extra = args[setdiff(names(args), "log")]))
    lam <- args$lambda %||% args$mu %||% args[[1L]]
    if (is.call(lam) && is.name(lam[[1L]]) && as.character(lam[[1L]]) == "exp") {
      return(list(ok = TRUE, dist = dist, link = "log", eta = lam[[2L]], extra = list()))
    }
    return(list(ok = TRUE, dist = dist, link = "identity", eta = lam, extra = list()))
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

gllvam_affine_decompose <- function(expr, lat_syms) {
  zero <- quote(0)
  one <- quote(1)
  is_z <- function(e) is.numeric(e) && length(e) == 1L && e == 0
  is_o <- function(e) is.numeric(e) && length(e) == 1L && e == 1

  mk_add <- function(a, b) if (is_z(a)) b else if (is_z(b)) a else call("+", a, b)
  mk_sub <- function(a, b) if (is_z(b)) a else if (is_z(a)) call("-", b) else call("-", a, b)
  mk_neg <- function(a) if (is_z(a)) zero else call("-", a)
  mk_mul <- function(a, b) if (is_z(a) || is_z(b)) zero else if (is_o(a)) b else if (is_o(b)) a else call("*", a, b)
  mk_div <- function(a, b) if (is_z(a)) zero else if (is_o(b)) a else call("/", a, b)

  add_coefs <- function(c1, c2, sign = 1) {
    out <- c1
    for (k in names(c2)) {
      term <- if (sign == 1) c2[[k]] else mk_neg(c2[[k]])
      out[[k]] <- if (k %in% names(out)) mk_add(out[[k]], term) else term
    }
    out
  }
  scale_coefs <- function(c1, factor, div = FALSE) {
    lapply(c1, function(e) if (div) mk_div(e, factor) else mk_mul(factor, e))
  }

  rec <- function(e) {
    if (length(intersect(all.vars(e), lat_syms)) == 0L) {
      return(list(ok = TRUE, fixed = e, coefs = list()))
    }
    if (is.name(e)) {
      return(list(ok = TRUE, fixed = zero, coefs = stats::setNames(list(one), as.character(e))))
    }
    if (is.call(e) && identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) %in% lat_syms) {
      key <- deparse1(e)
      ix_vars <- unlist(lapply(as.list(e)[-(1:2)], all.vars))
      if (any(ix_vars %in% lat_syms)) {
        return(list(ok = FALSE, why = sprintf("latent variable used as index in `%s`", key)))
      }
      return(list(ok = TRUE, fixed = zero, coefs = stats::setNames(list(one), key)))
    }
    if (!is.call(e) || !is.name(e[[1L]])) {
      return(list(ok = FALSE, why = sprintf("non-affine expression `%s`", deparse1(e))))
    }
    op <- as.character(e[[1L]])
    if (op == "(") return(rec(e[[2L]]))
    if (op == "[") {
      ix <- as.list(e)[-(1:2)]
      ix_vars <- unlist(lapply(ix, all.vars))
      if (any(ix_vars %in% lat_syms)) {
        return(list(ok = FALSE, why = sprintf("latent variable used as index in `%s`", deparse1(e))))
      }
      inner <- rec(e[[2L]]); if (!inner$ok) return(inner)
      wrap_ix <- function(x) if (is_z(x)) zero else as.call(c(list(as.name("["), x), ix))
      return(list(ok = TRUE, fixed = wrap_ix(inner$fixed), coefs = lapply(inner$coefs, wrap_ix)))
    }
    if (op == "+" && length(e) == 2L) return(rec(e[[2L]]))
    if (op == "-" && length(e) == 2L) {
      r <- rec(e[[2L]]); if (!r$ok) return(r)
      return(list(ok = TRUE, fixed = mk_neg(r$fixed), coefs = lapply(r$coefs, mk_neg)))
    }
    if (op == "+" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      return(list(ok = TRUE, fixed = mk_add(l$fixed, r$fixed), coefs = add_coefs(l$coefs, r$coefs, 1)))
    }
    if (op == "-" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      return(list(ok = TRUE, fixed = mk_sub(l$fixed, r$fixed), coefs = add_coefs(l$coefs, r$coefs, -1)))
    }
    if (op == "*" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      if (length(l$coefs) > 0L && length(r$coefs) > 0L) {
        return(list(ok = FALSE, why = sprintf("nonlinear latent product in `%s`", deparse1(e))))
      }
      if (length(l$coefs) > 0L) return(list(ok = TRUE, fixed = mk_mul(l$fixed, r$fixed), coefs = scale_coefs(l$coefs, r$fixed)))
      return(list(ok = TRUE, fixed = mk_mul(l$fixed, r$fixed), coefs = scale_coefs(r$coefs, l$fixed)))
    }
    if (op == "/" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      if (length(r$coefs) > 0L) return(list(ok = FALSE, why = sprintf("latent variable in denominator `%s`", deparse1(e))))
      return(list(ok = TRUE, fixed = mk_div(l$fixed, r$fixed), coefs = scale_coefs(l$coefs, r$fixed, div = TRUE)))
    }
    if (op == "%*%" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      if (length(l$coefs) > 0L && length(r$coefs) > 0L) {
        return(list(ok = FALSE, why = sprintf("nonlinear latent matrix product in `%s`", deparse1(e))))
      }
      if (length(l$coefs) > 0L) {
        return(list(ok = TRUE,
                    fixed = if (is_z(l$fixed) || is_z(r$fixed)) zero else call("%*%", l$fixed, r$fixed),
                    coefs = lapply(l$coefs, \(c1) call("%*%", c1, r$fixed))))
      }
      return(list(ok = TRUE,
                  fixed = if (is_z(l$fixed) || is_z(r$fixed)) zero else call("%*%", l$fixed, r$fixed),
                  coefs = lapply(r$coefs, \(c1) call("%*%", l$fixed, c1))))
    }
    if (op == "inprod" && length(e) == 3L) {
      l <- rec(e[[2L]]); if (!l$ok) return(l)
      r <- rec(e[[3L]]); if (!r$ok) return(r)
      if (length(l$coefs) > 0L && length(r$coefs) > 0L) {
        return(list(ok = FALSE, why = sprintf("nonlinear latent inner product in `%s`", deparse1(e))))
      }
      if (length(l$coefs) > 0L) {
        return(list(ok = TRUE,
                    fixed = if (is_z(l$fixed) || is_z(r$fixed)) zero else call("inprod", l$fixed, r$fixed),
                    coefs = lapply(l$coefs, \(c1) call("inprod", c1, r$fixed))))
      }
      return(list(ok = TRUE,
                  fixed = if (is_z(l$fixed) || is_z(r$fixed)) zero else call("inprod", l$fixed, r$fixed),
                  coefs = lapply(r$coefs, \(c1) call("inprod", l$fixed, c1))))
    }
    if (op %in% c("nn_monotone", "nn_mlp") && length(e) %in% c(5L, 6L)) {
      w_args <- as.list(e)[3:length(e)]
      if (any(unlist(lapply(w_args, all.vars)) %in% lat_syms)) {
        return(list(ok = FALSE, why = sprintf("latent variable inside neural weights of `%s`", deparse1(e))))
      }
      x_dec <- rec(e[[2L]])
      if (!x_dec$ok) return(x_dec)
      return(list(ok = TRUE, fixed = e, coefs = x_dec$coefs))
    }
    if (op %in% c("log_cosh", "cosh", "sinh", "tanh", "cos", "sin", "softplus") && length(e) == 2L) {
      x_dec <- rec(e[[2L]])
      if (!x_dec$ok) return(x_dec)
      return(list(ok = TRUE, fixed = e, coefs = x_dec$coefs))
    }
    if (op == "log" && length(e) == 2L && any(all.names(e[[2L]]) %in% c("cosh", "sinh", "softplus", "exp"))) {
      x_dec <- rec(e[[2L]])
      if (!x_dec$ok) return(x_dec)
      return(list(ok = TRUE, fixed = e, coefs = x_dec$coefs))
    }
    if (op == "^" && length(e) == 3L) {
      return(list(ok = FALSE, why = sprintf("nonlinear latent power term `%s`", deparse1(e))))
    }
    list(ok = FALSE, why = sprintf("nonlinear function `%s()` applied to latent variable in `%s`", op, deparse1(e)))
  }
  rec(expr)
}

gllvam_bijector_of <- function(dist) {
  if (dist %in% c("lognormal", "half_normal", "half_t", "exponential", "gamma", "inv_gamma", "pc_sd", "pc_prec")) "log"
  else if (dist %in% c("beta")) "logit"
  else if (dist %in% c("uniform")) "interval"
  else if (dist %in% c("dirichlet")) "simplex"
  else if (dist %in% c("lkj_corr", "lkj")) "corr"
  else if (dist %in% c("lkj_corr_cholesky")) "corr_cholesky"
  else if (dist %in% c("inv_wishart")) "cov"
  else "identity"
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

  decl <- g$cache$decl_ir %||% ir_compile_decls(g)
  nodes <- g$nodes
  data <- g$data
  dims <- gllvam_resolve_shapes(nodes, decl$dims, data)

  unknowns <- names(nodes)[vapply(nodes, \(x) x$op == "~" && !isTRUE(x$observed), logical(1))]
  observed <- names(nodes)[vapply(nodes, \(x) x$op == "~" && isTRUE(x$observed), logical(1))]
  integrated <- graph_with(g, "integrate_out")
  marked <- names(nodes)[vapply(nodes, \(x) !is.null(x$mark), logical(1))]
  latents <- unique(c(integrated, marked))

  bitset <- c(
    has_nonlinear_latent = FALSE,
    has_markov_ssm = FALSE,
    has_nonsmooth = FALSE,
    has_undirected_or_cut = any(vapply(g$actions, \(a) identical(a$do, "cut_from"), logical(1)))
  )
  reasons <- character()

  # Scan all nodes for structural traits
  for (x in nodes) {
    if (isTRUE(x$dist %in% c("markov", "ar1", "random_walk"))) {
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
    sf <- gllvam_scan_expr_features(x$rhs, unknowns)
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

  # Step A: Topological inline of deterministic nodes (`<-`)
  det_nodes <- names(nodes)[vapply(nodes, \(x) x$op == "<-", logical(1))]
  det_map <- list()
  bare_so_far <- list()
  for (dn in det_nodes) {
    rhs1 <- gllvam_ast_sub(nodes[[dn]]$rhs, det_map)
    rhs <- if (length(bare_so_far) > 0L) gllvam_ast_sub(rhs1, bare_so_far) else rhs1
    d_dim <- dims[[dn]] %||% 1L
    det_map[[dn]] <- local({
      r_expr <- rhs
      d_len <- prod(d_dim)
      function(ix) {
        push_ix <- function(e) {
          if (is.name(e)) {
            nm <- as.character(e)
            if (nm %in% names(dims) && !anyNA(dims[[nm]]) && prod(dims[[nm]]) == d_len && d_len > 1L) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            if (nm %in% names(data) && length(data[[nm]]) == d_len && d_len > 1L) {
              return(as.call(c(list(as.name("["), e), ix)))
            }
            return(e)
          }
          if (!is.call(e) || identical(e[[1L]], as.name("["))) return(e)
          if (identical(e[[1L]], as.name("%*%"))) {
            return(as.call(c(list(as.name("["), e), ix)))
          }
          as.call(lapply(as.list(e), \(a) if (missing(a)) quote(expr = ) else push_ix(a)))
        }
        push_ix(r_expr)
      }
    })
    det_map[[paste0(".bare_", dn)]] <- rhs
    bare_so_far[[dn]] <- rhs
  }
  inline_all <- function(e) {
    if (length(det_nodes) == 0L) return(e)
    e1 <- gllvam_ast_sub(e, det_map[det_nodes])
    gllvam_ast_sub(e1, bare_so_far)
  }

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
    mu_e <- gllvam_ast_sub(gllvam_ast_sub(inline_all(mu_raw), std_map), std_bare)
    sd_e <- gllvam_ast_sub(gllvam_ast_sub(inline_all(sd_raw), std_map), std_bare)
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
          as.call(lapply(as.list(e), \(a) if (missing(a)) quote(expr = ) else push_z(a)))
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
    eta_std <- gllvam_ast_sub(gllvam_ast_sub(inline_all(lk$eta), std_map), std_bare)
    dec <- gllvam_affine_decompose(eta_std, z_syms)
    if (!dec$ok) {
      bitset[["has_nonlinear_latent"]] <- TRUE
      reasons <- c(reasons, sprintf("outcome `%s`: %s", ov, dec$why))
      next
    }
    outcomes[[ov]] <- list(
      name = ov, dist = lk$dist, link = lk$link,
      extra = lapply(lk$extra, inline_all),
      observed_n = decl$observed[[ov]] %||% NA_integer_
    )
    fixed_parts[[ov]] <- dec$fixed
    by_plate <- list()
    for (zk in names(dec$coefs)) {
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
      by_plate[[pl]][[zbase]] <- dec$coefs[[zk]]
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
        p_arg <- nd$args$prob %||% nd$args$p %||% nd$args$logit %||% nd$args[[1L]]
        if (is.name(p_arg) && as.character(p_arg) %in% names(dims) && !anyNA(dims[[as.character(p_arg)]])) {
          as.integer(prod(dims[[as.character(p_arg)]]))
        } else {
          as.integer(tryCatch({
            ev <- eval(p_arg, envir = data)
            if (is.matrix(ev)) ncol(ev) else length(ev)
          }, error = \(e) 2L))
        }
      }
      C_classes <- as.integer(C_classes * max(2L, k_c))
    }
  }

  d_theta <- as.integer(sum(vapply(l1_cont_vars, \(v) {
    dm <- dims[[v]] %||% 1L
    if (length(dm) >= 2L) as.integer(dm[2L]) else 1L
  }, integer(1))))
  dim_h <- as.integer(sum(vapply(hyper_specs, `[[`, integer(1), "dim")))

  # Slot 5 posterior_hessian_pattern descriptor (union of prior edges + Layer-1 moral cliques)
  u_vars <- c(names(gmrf_blocks), names(smooth_blocks))
  moral_cliques <- lapply(observed, function(ov) {
    used_u <- intersect(all.vars(inline_all(nodes[[ov]]$rhs)), u_vars)
    list(outcome = ov, u_vars = used_u)
  })
  names(moral_cliques) <- observed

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
      posterior_hessian_pattern = list(prior_blocks = names(gmrf_blocks), moral_cliques = moral_cliques),
      certification_ledger = ledger
    )
  ), class = "jaba_gllvam_view")

  g$cache[[cache_key]] <- list(act_key = act_key, view = view)
  view
}

#' Compute the 4-flag structural-feature bitset and dimensional counts of a `jaba_graph`
#'
#' @param g A `jaba_graph` from [jaba_graph()].
#' @param allow_3pl Logical; passed to [graph_gllvam_view()].
#' @return A list with `flags` (named logical vector of 4 structural traits), `counts`,
#'   `gllvam_certified` (logical), and `reasons` (character vector).
#' @export
graph_feature_bitset <- function(g, allow_3pl = TRUE) {
  v <- graph_gllvam_view(g, allow_3pl = allow_3pl)
  list(
    flags = v$feature_bitset,
    counts = v$counts,
    gllvam_certified = v$certified,
    reasons = v$refusal_reasons
  )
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
      errs <- c(errs, sprintf("%s() requires d_theta <= %d (got %d); use gvaq(), gva(), iwvi(), or jaba.rcpp::gibbs().",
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
