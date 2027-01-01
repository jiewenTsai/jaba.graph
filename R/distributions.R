# 分配的事實，一個分配一筆。兩張表，因為幾個詞共用一個密度（half_normal 是切過的 dnorm，beta_proportion 是 dbeta）：
# dist_spec 是密度（IR 的名稱），dsl_dists 是詞（使用者寫的名稱）。登記的分配（R/register.R）寫的是同一種紀錄。
# 其他檔案不再列分配的名稱，用 ir_dist()、dist_of_word() 讀這裡。
# 對數密度不在這裡，在 R/ir_logjoint.R：它是獨立的對照，和這裡不共用任何東西。Stan 的名稱、torch 的類別、共軛的步驟也不在這裡

# ---- 密度 ----

# 一個密度的事實；欄名寫錯會停。沒有一個欄名是另一個的開頭（$ 會比對名稱的開頭）
# - args：引數名稱，等於 R/ir_logjoint.R 裡密度的引數名稱
# - support：x 的範圍。discrete：x 是整數。classes(a)：x 是 1..K 時的 K
# - location、scale：用引數寫的式子，x = location + scale * z；log = TRUE 時是 log(x) = location + scale * z
# - vec：收向量或矩陣的引數。out：一次抽出的形狀（scalar、vector、matrix）
# - rand(n, a)：抽 n 個；mean(n, a)：平均。a 是已經求值的引數。有 vec 的密度一次算一列，n 是 1
# - prob(a)：類別 1..K 的機率，平均是 sum(k * prob)
# - bugs：BUGS 的寫法和 args 不一樣時，list(pos = 位置引數的順序, alt = 替代名稱)。alt 的值是 dist_alt(標準名稱, 換算式)，
#   換算式可以用同一個敘述裡的其他引數（dweib 的 lambda 換成 scale 要用到 shape）
density_of <- function(args, support = c(-Inf, Inf), discrete = FALSE, classes = NULL, location = NULL, scale = NULL, log = FALSE,
    vec = NULL, out = "scalar", rand = NULL, mean = NULL, prob = NULL, bugs = NULL) {
  mget(names(formals()))
}

dist_alt <- function(to, expr) list(to = to, expr = expr)

sim_category <- function(z) sample.int(length(z), 1L, prob = exp(z - max(z)))
mean_softmax <- function(z) exp(z - max(z)) / sum(exp(z - max(z)))

dist_spec <- list(
  dnorm = density_of(c("mean", "sd"), location = quote(mean), scale = quote(sd),
    rand = \(n, a) stats::rnorm(n, a$mean, a$sd), mean = \(n, a) a$mean,
    bugs = list(pos = c("mean", "tau"), alt = list(tau = dist_alt("sd", quote(1 / sqrt(tau))), var = dist_alt("sd", quote(sqrt(var)))))),
  dlnorm = density_of(c("meanlog", "sdlog"), c(0, Inf), location = quote(meanlog), scale = quote(sdlog), log = TRUE,
    rand = \(n, a) stats::rlnorm(n, a$meanlog, a$sdlog), mean = \(n, a) exp(a$meanlog + a$sdlog^2 / 2),
    bugs = list(pos = c("meanlog", "taulog"), alt = list(taulog = dist_alt("sdlog", quote(1 / sqrt(taulog))),
      varlog = dist_alt("sdlog", quote(sqrt(varlog)))))),
  dlogis = density_of(c("location", "scale"), location = quote(location), scale = quote(scale),
    rand = \(n, a) stats::rlogis(n, a$location, a$scale), mean = \(n, a) a$location,
    bugs = list(pos = c("location", "rate"), alt = list(rate = dist_alt("scale", quote(1 / rate))))),
  dt = density_of(c("df", "mu", "sigma"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) a$mu + a$sigma * stats::rt(n, a$df), mean = \(n, a) ifelse(a$df > 1, a$mu, NaN),
    bugs = list(pos = c("mu", "tau", "df"), alt = list(tau = dist_alt("sigma", quote(1 / sqrt(tau))),
      sigma2 = dist_alt("sigma", quote(sqrt(sigma2)))))),
  dbern = density_of("prob", c(0, 1), discrete = TRUE, rand = \(n, a) stats::rbinom(n, 1, a$prob), mean = \(n, a) a$prob),
  dbin = density_of(c("prob", "size"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) stats::rbinom(n, a$size, a$prob), mean = \(n, a) a$size * a$prob),
  dnegbin = density_of(c("prob", "size"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) stats::rnbinom(n, size = a$size, prob = a$prob), mean = \(n, a) a$size * (1 - a$prob) / a$prob),
  dpois = density_of("lambda", c(0, Inf), discrete = TRUE, rand = \(n, a) stats::rpois(n, a$lambda), mean = \(n, a) a$lambda),
  # 類別 1 到 K
  dcat = density_of("prob", c(1, Inf), discrete = TRUE, classes = \(a) length(a$prob), vec = "prob",
    rand = \(n, a) sample.int(length(a$prob), 1L, prob = as.numeric(a$prob)), prob = \(a) as.numeric(a$prob) / sum(a$prob)),
  dexp = density_of("rate", c(0, Inf), location = 0, scale = quote(1 / rate),
    rand = \(n, a) stats::rexp(n, a$rate), mean = \(n, a) 1 / a$rate,
    bugs = list(pos = "rate", alt = list(scale = dist_alt("rate", quote(1 / scale))))),
  dgamma = density_of(c("shape", "scale"), c(0, Inf), location = 0, scale = quote(scale),
    rand = \(n, a) stats::rgamma(n, a$shape, scale = a$scale), mean = \(n, a) a$shape * a$scale,
    bugs = list(pos = c("shape", "rate"), alt = list(rate = dist_alt("scale", quote(1 / rate))))),
  # 1 / x ~ Gamma(shape, rate = 1 / rate)
  dinvgamma = density_of(c("shape", "rate"), c(0, Inf), location = 0, scale = quote(1 / rate),
    rand = \(n, a) 1 / stats::rgamma(n, a$shape, rate = 1 / a$rate),
    mean = \(n, a) ifelse(a$shape > 1, 1 / (a$rate * (a$shape - 1)), Inf),
    bugs = list(pos = c("shape", "scale"), alt = list(scale = dist_alt("rate", quote(1 / scale))))),
  dweib = density_of(c("shape", "scale"), c(0, Inf), location = 0, scale = quote(scale),
    rand = \(n, a) stats::rweibull(n, a$shape, a$scale), mean = \(n, a) a$scale * gamma(1 + 1 / a$shape),
    bugs = list(pos = c("shape", "lambda"), alt = list(lambda = dist_alt("scale", quote(lambda^(-1 / shape))),
      rate = dist_alt("scale", quote(1 / rate))))),
  dbeta = density_of(c("shape1", "shape2"), c(0, 1), location = 0, scale = 1,
    rand = \(n, a) stats::rbeta(n, a$shape1, a$shape2), mean = \(n, a) a$shape1 / (a$shape1 + a$shape2)),
  # 範圍是 (min, max)，兩端是引數，所以不寫在 support；讀的地方（ir_var_support()、stan_limits()）自己放進去
  dunif = density_of(c("min", "max"), location = quote(min), scale = quote(max - min),
    rand = \(n, a) stats::runif(n, a$min, a$max), mean = \(n, a) (a$min + a$max) / 2),
  dflat = density_of(character()),
  dhalfflat = density_of(character(), c(0, Inf)),
  ddirch = density_of("alpha", c(0, 1), vec = "alpha", out = "vector", rand = \(n, a) {
    x <- stats::rgamma(length(a$alpha), a$alpha)
    x / sum(x)
  }),
  # 多變量：ir_standardize_mv() 已經把 BUGS 的寫法換成這裡的引數。一列是左邊的所有元素（行優先）
  dmnorm = density_of(c("mean", "cov"), location = quote(mean), vec = c("mean", "cov"), out = "vector",
    rand = \(n, a) as.vector(a$mean + t(chol(as.matrix(a$cov))) %*% stats::rnorm(length(a$mean))), mean = \(n, a) as.vector(a$mean)),
  dwish = density_of(c("df", "scale"), vec = "scale", out = "matrix",
    rand = \(n, a) as.vector(stats::rWishart(1, a$df, as.matrix(a$scale))[, , 1])),
  dinvwish = density_of(c("df", "scale"), vec = "scale", out = "matrix",
    rand = \(n, a) as.vector(solve(stats::rWishart(1, a$df, solve(as.matrix(a$scale)))[, , 1]))),
  # 自訂對數概似（內嵌語法的 loglik()）：每列的對數密度就是 ll
  dloglik = density_of("ll"),
  # 設限資料：c ~ dinterval(t, cut)。不是密度，引擎換成區間機率。代碼 0 是 t <= c[1]，k 是 c[k] < t <= c[k + 1]
  dinterval = density_of(c("t", "c"), vec = "c", rand = \(n, a) findInterval(a$t, a$c, left.open = TRUE)),
  # 序位（GRM）：類別 1..K，P(x <= k) = F(cut[k] - eta)
  dordlogit = density_of(c("eta", "cut"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) 1L + sum(a$eta + stats::rlogis(1) > a$cut), prob = \(a) diff(c(0, stats::plogis(a$cut - a$eta), 1))),
  dordprobit = density_of(c("eta", "cut"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) 1L + sum(a$eta + stats::rnorm(1) > a$cut), prob = \(a) diff(c(0, stats::pnorm(a$cut - a$eta), 1))),
  # 部分給分（PCM／GPCM）：類別 1..K，log P(k) ∝ disc * sum_{h < k} (eta - cut[h])
  dpcm = density_of(c("eta", "cut", "disc"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = "cut",
    rand = \(n, a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
    prob = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut))))),
  dtppcm = density_of(c("eta", "cut", "disc"), c(1, Inf), discrete = TRUE, classes = \(a) length(a$cut) + 1L, vec = c("cut", "disc"),
    rand = \(n, a) sim_category(c(0, cumsum(a$disc * (a$eta - a$cut)))),
    prob = \(a) mean_softmax(c(0, cumsum(a$disc * (a$eta - a$cut))))),
  dcatlogit = density_of("z", c(1, Inf), discrete = TRUE, classes = \(a) length(a$z), vec = "z",
    rand = \(n, a) sim_category(as.numeric(a$z)), prob = \(a) mean_softmax(as.numeric(a$z))),
  # SHASHo：sinh(tau * asinh((x - mu) / sigma) - nu) ~ N(0, 1)
  dshash = density_of(c("mu", "sigma", "nu", "tau"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) a$mu + a$sigma * sinh((asinh(stats::rnorm(n)) + a$nu) / a$tau)),
  # 非對稱 Laplace：(x - mu) / sigma 有 1 - tau 的機率是 Exp(tau)，其他是 -Exp(1 - tau)
  dald = density_of(c("mu", "sigma", "tau"), location = quote(mu), scale = quote(sigma),
    rand = \(n, a) {
      tau <- rep_len(a$tau, n)
      a$mu + a$sigma * ifelse(stats::runif(n) > tau, stats::rexp(n, tau), -stats::rexp(n, 1 - tau))
    }, mean = \(n, a) a$mu + a$sigma * ((1 - a$tau) / a$tau - a$tau / (1 - a$tau))),
  dzipois = density_of(c("lambda", "zi"), c(0, Inf), discrete = TRUE,
    rand = \(n, a) ifelse(stats::runif(n) < a$zi, 0L, stats::rpois(n, a$lambda)), mean = \(n, a) (1 - a$zi) * a$lambda),
  # sd ~ Exp(rate)，精準度是 1 / sd^2
  dpc_sd = density_of(c("u", "alpha"), c(0, Inf), rand = \(n, a) stats::rexp(n, -log(a$alpha) / a$u)),
  dpc_prec = density_of(c("u", "alpha"), c(0, Inf), rand = \(n, a) 1 / stats::rexp(n, -log(a$alpha) / a$u)^2)
)

# ---- 詞 ----

# 分配：引數名稱（PyMC／Stan 的名稱，依位置順序）、哪些引數是向量（vec）或矩陣（mat）、
# 每次抽出的形狀（out：scalar 一個數、vector 長度 K、matrix K × K、series 連續序列、markov 一階離散馬可夫鏈），
# 以及翻成 IR 標準形式分配的函數（ir；引數是已翻好的式子）。
# 每個引數都要寫，除了 default 裡的（沒寫就補上那個值；NULL 是可以不寫，也不補）和 one_of 裡的（剛好寫其中一組）。
# dsl_match() 檢查並補上，後面的步驟拿到的引數是齊的。
# symmetric：密度對它的位置對稱。寫在詞上，因為 dald 只有 double_exponential()（tau = 0.5）是對稱的
dsl_dists <- list(
  normal = list(args = c("mu", "sigma"), symmetric = TRUE, ir = \(a) call("dnorm", mean = a$mu, sd = a$sigma)),
  lognormal = list(args = c("mu", "sigma"), ir = \(a) call("dlnorm", meanlog = a$mu, sdlog = a$sigma)),
  half_normal = list(args = "sigma", ir = \(a) call("T", call("dnorm", mean = 0, sd = a$sigma), 0, Inf)),
  student_t = list(args = c("nu", "mu", "sigma"), symmetric = TRUE, ir = \(a) call("dt", df = a$nu, mu = a$mu, sigma = a$sigma)),
  exponential = list(args = "lam", ir = \(a) call("dexp", rate = a$lam)),
  pc_sd = list(args = c("u", "alpha"), default = list(alpha = 0.01), ir = \(a) call("dpc_sd", u = a$u, alpha = a$alpha)),
  pc_prec = list(args = c("u", "alpha"), default = list(alpha = 0.01), ir = \(a) call("dpc_prec", u = a$u, alpha = a$alpha)),
  flat = list(args = character(0), ir = \(a) call("dflat")),
  half_flat = list(args = character(0), ir = \(a) call("dhalfflat")),
  gamma = list(args = c("alpha", "beta"), ir = \(a) call("dgamma", shape = a$alpha, scale = call("/", 1, a$beta))),
  # 逆 Gamma（Stan 的 inv_gamma(alpha, beta)）：密度 ∝ x^(-alpha-1) exp(-beta / x)，beta 是尺度。
  # IR 的 dinvgamma 是 (shape, rate)，密度裡的尺度是 1 / rate，所以 rate = 1 / beta
  inv_gamma = list(args = c("alpha", "beta"), ir = \(a) call("dinvgamma", shape = a$alpha, rate = call("/", 1, a$beta))),
  beta = list(args = c("alpha", "beta"), ir = \(a) call("dbeta", shape1 = a$alpha, shape2 = a$beta)),
  uniform = list(args = c("lower", "upper"), ir = \(a) call("dunif", min = a$lower, max = a$upper)),
  bernoulli = list(args = c("p", "logit", "probit"), one_of = list("p", "logit", "probit"),
    ir = \(a) call("dbern", prob = dsl_prob(a))),
  binomial = list(args = c("n", "p", "logit", "probit"), one_of = list("p", "logit", "probit"),
    ir = \(a) call("dbin", prob = dsl_prob(a), size = a$n)),
  # 序位反應（GRM、累積 logit／probit）：類別 1..K，P(y <= k) = F(cutpoints[k] - eta)
  # scale =（HETOP、異質序位）：P(y <= k) = F((cutpoints[k] - eta) / scale)
  ordered_logistic = list(args = c("eta", "cutpoints", "scale"), default = list(scale = NULL), vec = "cutpoints",
    ir = \(a) dsl_ord("dordlogit", a)),
  ordered_probit = list(args = c("eta", "cutpoints", "scale"), default = list(scale = NULL), vec = "cutpoints",
    ir = \(a) dsl_ord("dordprobit", a)),
  # 部分給分（PCM；給 disc 就是 GPCM）：類別 1..K，log P(y = k) ∝ sum_{h < k} disc * (eta - steps[h])；
  # disc 是整列（a[item, ]）時每個步驟一個斜率（TPPCM）
  partial_credit = list(args = c("eta", "steps", "disc"), default = list(disc = NULL), vec = "steps", vec_maybe = "disc",
    ir = \(a) call(if (dsl_has_range(a$disc)) "dtppcm" else "dpcm", eta = a$eta, cut = a$steps, disc = a$disc %||% 1)),
  # sinh-arcsinh（Jones & Pewsey 2009）：skew 偏態（0 對稱）、tail 尾部（1 常態，< 1 厚尾）
  shash = list(args = c("mu", "sigma", "skew", "tail"), default = list(skew = 0, tail = 1),
    ir = \(a) call("dshash", mu = a$mu, sigma = a$sigma, nu = a$skew, tau = a$tail)),
  # 非對稱 Laplace（分量迴歸的工作概似）：mu 是 p 分量
  # Laplace（Stan 的 double_exponential(mu, sigma)）：密度 exp(-|x - mu| / sigma) / (2 sigma)。
  # 等於 dald(mu, sigma / 2, tau = 0.5)：tau (1 - tau) / s * exp(-0.5 |x - mu| / s)，s = sigma / 2
  double_exponential = list(args = c("mu", "sigma"), symmetric = TRUE,
    ir = \(a) call("dald", mu = a$mu, sigma = call("/", a$sigma, 2), tau = 0.5)),
  asymmetric_laplace = list(args = c("mu", "sigma", "p"), ir = \(a) call("dald", mu = a$mu, sigma = a$sigma, tau = a$p)),
  poisson = list(args = c("mu", "log"), one_of = list("mu", "log"), ir = \(a) call("dpois", lambda = dsl_mean(a))),
  # 負二項（Stan 的 neg_binomial_2、glm.nb 的 theta）：平均 mu，變異數 mu + mu^2 / phi
  negative_binomial = list(args = c("mu", "phi", "log"), one_of = list("mu", "log"),
    ir = \(a) call("dnegbin", prob = call("/", a$phi, call("+", a$phi, dsl_mean(a))), size = a$phi)),
  # 零膨脹 Poisson：zi 是結構零的機率
  zero_inflated_poisson = list(args = c("mu", "zi", "log"), one_of = list("mu", "log"),
    ir = \(a) call("dzipois", lambda = dsl_mean(a), zi = a$zi)),
  # Weibull（R 的 shape、scale）
  weibull = list(args = c("shape", "scale"), ir = \(a) call("dweib", shape = a$shape, scale = a$scale)),
  logistic = list(args = c("mu", "s"), symmetric = TRUE, ir = \(a) call("dlogis", location = a$mu, scale = a$s)),
  # Beta 迴歸（betareg、glmmTMB 的 beta_family）：平均 mu、精準度 phi
  beta_proportion = list(args = c("mu", "phi"), ir = \(a) {
    call("dbeta", shape1 = call("*", a$mu, a$phi), shape2 = call("*", call("-", 1, a$mu), a$phi))
  }),
  # 類別：p = 機率（會正規化），或 logit = 每個類別的 logit（nominal response model、多項 logit）
  categorical = list(args = c("p", "logit"), one_of = list("p", "logit"), vec = c("p", "logit"),
    ir = \(a) if (is.null(a$logit)) call("dcat", prob = a$p) else call("dcatlogit", z = a$logit)),
  # 相關矩陣（LKJ；Lewandowski et al. 2009）：R ~ lkj_corr(eta, dim = K)
  lkj_corr = list(args = "eta", default = list(eta = 1), out = "corr"),
  dirichlet = list(args = "alpha", vec = "alpha", out = "vector", ir = \(a) call("ddirch", alpha = a$alpha)),
  # 多變量常態：支援 cov =、prec =、或 (sd =, corr =) 組合（直接接 lkj_corr）
  # sd 和 corr 在 dsl_dist_stmt() 先組成 cov，到 ir 時只剩 cov 或 prec
  multi_normal = list(args = c("mu", "cov", "prec", "sd", "corr"), one_of = list("cov", "prec", c("sd", "corr")),
    vec = c("mu", "sd"), mat = c("cov", "prec", "corr"), out = "vector",
    ir = \(a) call("dmnorm", mean = a$mu, cov = a$cov %||% call("inverse", a$prec))),
  # Stan 的 wishart(nu, Sigma)、inv_wishart(nu, Sigma)：Sigma 是尺度矩陣
  wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix", ir = \(a) call("dwish", df = a$nu, scale = a$Sigma)),
  inv_wishart = list(args = c("nu", "Sigma"), mat = "Sigma", out = "matrix",
    ir = \(a) call("dinvwish", df = a$nu, scale = a$Sigma)),
  # 自訂對數概似（SAS NLMIXED 的 general(ll)）：y ~ loglik(expr, observed = TRUE)
  loglik = list(args = "ll", ir = \(a) call("dloglik", ll = a$ll)),
  # 平穩的 AR(1)，平均 0：第一期 N(0, sigma / sqrt(1 - rho^2))，之後 N(rho * x[t - 1], sigma)
  ar1 = list(args = c("rho", "sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = call("/", a$sigma, call("sqrt", call("-", 1, call("^", a$rho, 2))))),
    step = \(a, prev) call("dnorm", mean = call("*", a$rho, prev), sd = a$sigma))),
  # 隨機漫步：第一期 N(0, init_sigma)，之後 N(x[t - 1], sigma)
  random_walk = list(args = c("sigma", "init_sigma"), out = "series", ir = list(
    first = \(a) call("dnorm", mean = 0, sd = a$init_sigma),
    step = \(a, prev) call("dnorm", mean = prev, sd = a$sigma))),
  # 一階離散馬可夫鏈（LTA / HMM）：z ~ markov(init = pi0, trans = P, dim = T 或 c(N, T)) |> enumerate()
  markov = list(args = c("init", "trans"), vec = "init", mat = "trans", out = "markov")
)


# 內建的詞加上登記的（register_distribution()），登記的翻成 IR 的 d_<名稱>(引數 = ...)
dsl_dist_table <- function() {
  c(dsl_dists, lapply(stats::setNames(ls(registered), sub("^d_", "", ls(registered))), \(nm) {
    args <- registered[[nm]]$args
    list(args = args, symmetric = registered[[nm]]$symmetric, ir = \(a) as.call(c(list(as.name(nm)), a[args])))
  }))
}

# ---- 讀這兩張表 ----

# IR 名稱的那一筆，內建的和登記的一樣（匯出給引擎）。沒有這個名稱就停
ir_dist <- function(dist) {
  named <- is.character(dist) && length(dist) == 1L && !is.na(dist) && nzchar(dist)
  (if (named) dist_spec[[dist]] %||% registered[[dist]]) %||% stop(sprintf("jaba: unknown distribution %s()", toString(dist)), call. = FALSE)
}

# 密度本身的範圍（截斷之前）
ir_dist_support <- function(dist) if (is.na(dist) || !nzchar(dist)) c(-Inf, Inf) else ir_dist(dist)$support

# 值可以一個一個列出來的密度：1..K（有 classes），或範圍有限的整數（dbern 的 0 和 1）
ir_dist_listed <- function(dist) {
  r <- ir_dist(dist)
  r$discrete && (!is.null(r$classes) || all(is.finite(r$support)))
}

# 一個詞的事實：把引數名稱放進 ir，讀出密度那一筆；範圍照 T() 切，location、scale 改用詞的引數寫。只讀式子，不試任何值。
# 沒有單一個 ir 的詞（lkj_corr、markov、ar1、random_walk）只知道 out。不是詞的名稱（沒有分配的節點）是 NULL
dist_of_word <- function(word, table = dsl_dist_table()) {
  w <- if (length(word) == 1L) table[[word]]
  if (is.null(w)) return(NULL)
  out <- w$out %||% "scalar"
  if (!is.function(w$ir)) return(list(support = c(-Inf, Inf), discrete = out == "markov", symmetric = FALSE, out = out))
  e <- w$ir(lapply(stats::setNames(nm = w$args), as.name))
  cut <- identical(e[[1L]], as.name("T"))
  d <- if (cut) e[[2L]] else e
  r <- ir_dist(as.character(d[[1L]]))
  for (f in c("location", "scale")) if (!is.null(r[[f]])) r[[f]] <- do.call(substitute, list(r[[f]], as.list(d)[-1L]))
  if (cut) r$support <- c(max(r$support[1L], e[[3L]]), min(r$support[2L], e[[4L]]))
  c(r[c("support", "discrete", "classes", "location", "scale", "log")], list(symmetric = isTRUE(w$symmetric), out = out, vec = w$vec))
}

# 每個名稱一個答案；不是詞的名稱是 FALSE
dist_is_discrete <- function(dist) {
  table <- dsl_dist_table()
  vapply(dist, \(d) isTRUE(dist_of_word(d, table)$discrete), NA, USE.NAMES = FALSE)
}

# 連續的詞的範圍。整數的不給：0 有機率，下限是 0 也不能當成正的
dist_range <- function(dist) {
  w <- dist_of_word(dist)
  if (isFALSE(w$discrete)) w$support else c(-Inf, Inf)
}

# 值一定是正的：連續，範圍是 (0, Inf)
dist_is_positive <- function(dist) vapply(dist, \(d) identical(dist_range(d), c(0, Inf)), NA, USE.NAMES = FALSE)

# 每個元素自己一個先驗：一次抽一個數，引數也都是一個數
dist_by_element <- function(dist) {
  w <- dist_of_word(dist)
  isFALSE(w$discrete) && w$out == "scalar" && is.null(w$vec)
}

# 只決定位置的引數：在 location 裡、不在 scale 裡（uniform() 的 lower 也決定尺度，不算）
dist_place_args <- function(dist) {
  w <- dist_of_word(dist)
  setdiff(all.vars(w$location), all.vars(w$scale))
}

# 分配每次抽出什麼（dsl_dists 的 out），每個名稱一個；不是向量、矩陣、序列的是 "scalar"
dist_out <- function(dist) vapply(dist, \(d) dsl_dists[[d]]$out %||% "scalar", "", USE.NAMES = FALSE)
dist_is_chain <- function(dist) dist_out(dist) %in% c("series", "markov")

# ---- BUGS 的寫法 → 標準的引數 ----

# 一個分配呼叫 → list(dist, args)，args 依標準參數化命名
# 位置參數依序填入還沒被具名參數（或其替代名稱）佔掉的位置：dnorm(0, sd = 1) 的 0 是 mean
standardize_dist <- function(call) {
  dist <- as.character(call[[1]])
  spec <- ir_dist(dist)
  canon <- spec$args
  alt <- spec$bugs$alt
  args <- as.list(call)[-1]
  arg_names <- names(args)
  if (is.null(arg_names)) arg_names <- rep("", length(args))
  named <- arg_names[arg_names != ""]
  # 給了標準名稱 sd，就等於佔掉以 sd 為目標的替代名稱（tau、var）的位置
  covers <- unlist(lapply(names(alt), \(a) if (alt[[a]]$to %in% named) a))
  free_pos <- setdiff(spec$bugs$pos %||% canon, c(named, covers))
  unnamed <- which(arg_names == "")
  if (length(unnamed) > length(free_pos)) {
    stop(sprintf("jaba: too many arguments in %s", deparse1(call)), call. = FALSE)
  }
  arg_names[unnamed] <- free_pos[seq_along(unnamed)]
  names(args) <- arg_names
  unknown <- setdiff(arg_names, c(canon, names(alt)))
  if (length(unknown) > 0) {
    stop(sprintf("jaba: %s() has no parameter `%s`", dist, unknown[1]), call. = FALSE)
  }
  out <- list()
  for (nm in canon) {
    if (nm %in% arg_names) {
      out[[nm]] <- args[[nm]]
      next
    }
    alt_nm <- names(alt)[vapply(alt, \(a) a$to == nm, logical(1))]
    alt_nm <- intersect(alt_nm, arg_names)
    if (length(alt_nm) == 0) {
      stop(sprintf("jaba: %s needs `%s`", deparse1(call), nm), call. = FALSE)
    }
    out[[nm]] <- do.call(substitute, list(alt[[alt_nm[1]]]$expr, args))
  }
  list(dist = dist, args = out)
}
