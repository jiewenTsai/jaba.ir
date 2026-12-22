# jaba 前端用的分配表：BUGS 寫法 → 標準參數化
#
# 每個分配一筆：
# - pos：BUGS 的位置參數順序（`dnorm(0, 1)` 的第二個是 tau）
# - canon：標準參數名稱，等於 densities.R 裡 vec_dist 函數的引數名稱（沿用 nimble 的標準化名稱，
#   早期版本由 nimble 剖析，名稱相同才能逐一比對）
# - alt：替代參數化。名稱是 BUGS 裡可寫的替代名稱，值是 dist_alt(標準名稱, 換算式)；
#   換算式可以用同一個敘述裡的其他參數（例如 dweib 的 lambda 換成 scale 要用到 shape）
#
# 密度本身不在這裡：一律用 vec_dist（盡量是 RTMB 的 d* 函數，見 densities.R）。
# 使用者用 jaba_register(dist = ) 登記的分配不必列在這裡：沒有這張表的資料時，
# 位置參數和標準參數都取密度函數 x 之後的引數名稱。

dist_alt <- function(to, expr) list(to = to, expr = expr)

dist_spec <- list(
  dnorm = list(pos = c("mean", "tau"), canon = c("mean", "sd"),
    alt = list(tau = dist_alt("sd", quote(1 / sqrt(tau))), var = dist_alt("sd", quote(sqrt(var))))),
  dlnorm = list(pos = c("meanlog", "taulog"), canon = c("meanlog", "sdlog"),
    alt = list(taulog = dist_alt("sdlog", quote(1 / sqrt(taulog))),
      varlog = dist_alt("sdlog", quote(sqrt(varlog))))),
  dlogis = list(pos = c("location", "rate"), canon = c("location", "scale"),
    alt = list(rate = dist_alt("scale", quote(1 / rate)))),
  dt = list(pos = c("mu", "tau", "df"), canon = c("df", "mu", "sigma"),
    alt = list(tau = dist_alt("sigma", quote(1 / sqrt(tau))), sigma2 = dist_alt("sigma", quote(sqrt(sigma2))))),
  dbern = list(pos = "prob", canon = "prob", alt = list()),
  dbin = list(pos = c("prob", "size"), canon = c("prob", "size"), alt = list()),
  dnegbin = list(pos = c("prob", "size"), canon = c("prob", "size"), alt = list()),
  dpois = list(pos = "lambda", canon = "lambda", alt = list()),
  dcat = list(pos = "prob", canon = "prob", alt = list()),
  dexp = list(pos = "rate", canon = "rate", alt = list(scale = dist_alt("rate", quote(1 / scale)))),
  dgamma = list(pos = c("shape", "rate"), canon = c("shape", "scale"),
    alt = list(rate = dist_alt("scale", quote(1 / rate)))),
  dinvgamma = list(pos = c("shape", "scale"), canon = c("shape", "rate"),
    alt = list(scale = dist_alt("rate", quote(1 / scale)))),
  dweib = list(pos = c("shape", "lambda"), canon = c("shape", "scale"),
    alt = list(lambda = dist_alt("scale", quote(lambda^(-1 / shape))), rate = dist_alt("scale", quote(1 / rate)))),
  dbeta = list(pos = c("shape1", "shape2"), canon = c("shape1", "shape2"), alt = list()),
  dunif = list(pos = c("min", "max"), canon = c("min", "max"), alt = list()),
  dflat = list(pos = character(), canon = character(), alt = list()),
  dhalfflat = list(pos = character(), canon = character(), alt = list()),
  ddirch = list(pos = "alpha", canon = "alpha", alt = list()),
  # 多變量：ir_standardize_mv() 已經把 BUGS 的寫法換成這裡的標準參數
  dmnorm = list(pos = c("mean", "cov"), canon = c("mean", "cov"), alt = list()),
  dwish = list(pos = c("df", "scale"), canon = c("df", "scale"), alt = list()),
  dinvwish = list(pos = c("df", "scale"), canon = c("df", "scale"), alt = list()),
  # 自訂對數概似（內嵌語法的 loglik()）：每列的對數密度就是 ll
  dloglik = list(pos = "ll", canon = "ll", alt = list()),
  # 設限資料：c ~ dinterval(t, cut)。不是密度，由 censor_lines()（build.R）換成區間機率
  dinterval = list(pos = c("t", "c"), canon = c("t", "c"), alt = list()),
  # jaba 自己的分配（密度見 densities.R）
  dordlogit = list(pos = c("eta", "cut"), canon = c("eta", "cut"), alt = list()),
  dordprobit = list(pos = c("eta", "cut"), canon = c("eta", "cut"), alt = list()),
  # 部分給分（PCM／GPCM）：類別 1..K，log P(k) ∝ disc * sum_{h < k} (eta - cut[h])
  dpcm = list(pos = c("eta", "cut", "disc"), canon = c("eta", "cut", "disc"), alt = list()),
  dtppcm = list(pos = c("eta", "cut", "disc"), canon = c("eta", "cut", "disc"), alt = list()),
  dcatlogit = list(pos = "z", canon = "z", alt = list()),
  dshash = list(pos = c("mu", "sigma", "nu", "tau"), canon = c("mu", "sigma", "nu", "tau"), alt = list()),
  dald = list(pos = c("mu", "sigma", "tau"), canon = c("mu", "sigma", "tau"), alt = list()),
  dzipois = list(pos = c("lambda", "zi"), canon = c("lambda", "zi"), alt = list()),
  dpc_sd = list(pos = c("u", "alpha"), canon = c("u", "alpha"), alt = list()),
  dpc_prec = list(pos = c("u", "alpha"), canon = c("u", "alpha"), alt = list())
)

# 查分配表；表上沒有時，看使用者登記的密度函數（引數名稱就是參數名稱）
dist_spec_of <- function(dist) {
  spec <- dist_spec[[dist]]
  if (!is.null(spec)) return(spec)
  reg <- jaba_side(".jaba_reg")
  fn <- if (!is.null(reg)) reg$dist[[dist]]
  # 模型語言登記的分配（options(jaba.ir.custom_dists = )）：IR 名稱是 d_<名稱>，引數名稱就是參數名稱
  custom <- getOption("jaba.ir.custom_dists", list())
  if (is.null(fn) && startsWith(dist, "d_") && !is.null(custom[[substring(dist, 3)]])) {
    par_names <- as.character(custom[[substring(dist, 3)]])
    return(list(pos = par_names, canon = par_names, alt = list()))
  }
  if (is.null(fn)) {
    stop(sprintf("jaba: unknown distribution %s(); add it with jaba_register(dist = )", dist), call. = FALSE)
  }
  par_names <- setdiff(names(formals(fn))[-1], "...")
  list(pos = par_names, canon = par_names, alt = list())
}

# 一個分配呼叫 → list(dist, args)，args 依標準參數化命名
# 位置參數依序填入還沒被具名參數（或其替代名稱）佔掉的位置：dnorm(0, sd = 1) 的 0 是 mean
standardize_dist <- function(call) {
  dist <- as.character(call[[1]])
  spec <- dist_spec_of(dist)
  args <- as.list(call)[-1]
  arg_names <- names(args)
  if (is.null(arg_names)) arg_names <- rep("", length(args))
  named <- arg_names[arg_names != ""]
  # 給了標準名稱 sd，就等於佔掉以 sd 為目標的替代名稱（tau、var）的位置
  covers <- unlist(lapply(names(spec$alt), \(a) if (spec$alt[[a]]$to %in% named) a))
  free_pos <- setdiff(spec$pos, c(named, covers))
  unnamed <- which(arg_names == "")
  if (length(unnamed) > length(free_pos)) {
    stop(sprintf("jaba: too many arguments in %s", deparse1(call)), call. = FALSE)
  }
  arg_names[unnamed] <- free_pos[seq_along(unnamed)]
  names(args) <- arg_names
  unknown <- setdiff(arg_names, c(spec$canon, names(spec$alt)))
  if (length(unknown) > 0) {
    stop(sprintf("jaba: %s() has no parameter `%s`", dist, unknown[1]), call. = FALSE)
  }
  out <- list()
  for (nm in spec$canon) {
    if (nm %in% arg_names) {
      out[[nm]] <- args[[nm]]
      next
    }
    alt_nm <- names(spec$alt)[vapply(spec$alt, \(a) a$to == nm, logical(1))]
    alt_nm <- intersect(alt_nm, arg_names)
    if (length(alt_nm) == 0) {
      stop(sprintf("jaba: %s needs `%s`", deparse1(call), nm), call. = FALSE)
    }
    out[[nm]] <- do.call(substitute, list(spec$alt[[alt_nm[1]]]$expr, args))
  }
  list(dist = dist, args = out)
}
