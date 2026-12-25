# 前端的檢查：敘述是一列一列算的，所以式子裡只能有逐元素的函數，加上真的支援的列內彙總函數。
# 看不懂或會改變意思的寫法在這裡停下來，不交給引擎猜。

# 逐元素的函數（每列一個數進、一個數出）。引擎不一定每個都有；沒有的由引擎自己報錯
dsl_elementwise <- c(
  "+", "-", "*", "/", "^", "(", "%%", "%/%", "==", "!=", "<", "<=", ">", ">=", "&", "|", "!", "xor",
  "exp", "expm1", "log", "log1p", "log2", "log10", "sqrt", "abs", "sign", "floor", "ceiling", "round", "trunc", "signif",
  "sin", "cos", "tan", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh",
  "sinpi", "cospi", "tanpi", "gamma", "lgamma", "digamma", "trigamma", "beta", "lbeta", "choose", "lchoose",
  "factorial", "lfactorial", "besselI", "besselJ", "besselK", "besselY",
  "ifelse", "pmin", "pmax", "is.na", "as.numeric", "as.double", "as.integer",
  "ilogit", "expit", "logit", "iprobit", "phi", "probit", "icloglog", "cloglog", "pow", "equals", "step", "logfact",
  "loggam", "stukel", "log_mix", "log_mix_k",
  # R 的密度、分布與分量函數
  as.vector(outer(c("d", "p", "q"), c("norm", "lnorm", "gamma", "beta", "exp", "t", "logis", "nbinom", "binom", "pois",
    "unif", "weibull", "chisq", "cauchy", "f", "geom"), paste0))
)

# 連結函數與 R 分布函數的引數順序（dsl_rename_funs() 用；exp() 之類只收一個引數）
dsl_link_args <- list(
  pnorm = c("q", "mean", "sd", "lower.tail", "log.p"),
  plogis = c("q", "location", "scale", "lower.tail", "log.p"),
  qnorm = c("p", "mean", "sd", "lower.tail", "log.p"),
  qlogis = c("p", "location", "scale", "lower.tail", "log.p"),
  log = c("x", "base")
)
dsl_one_arg <- c("exp", "expm1", "log1p", "log2", "log10", "sqrt", "abs", "sign", "floor", "ceiling", "lgamma", "digamma",
  "trigamma", "tanh", "sinh", "cosh", "sin", "cos", "tan", "icloglog", "cloglog", "logfact", "loggam", "step")

# 有額外引數的連結函數改寫成標準形式：pnorm(x, m, s) → phi((x - m) / s)，lower.tail = FALSE 變號，
# qnorm(p, m, s) → m + s * probit(p)，log(x, base) → log(x) / log(base)。引數已經改寫過
dsl_link_call <- function(e, fn) {
  args <- as.list(e)[-1]
  nm <- names(args) %||% rep("", length(args))
  if (fn %in% dsl_one_arg) {
    if (length(args) != 1L) {
      stop(sprintf("jaba_model: `%s()` takes one argument in a model: %s", fn, deparse1(e)), call. = FALSE)
    }
    return(e)
  }
  canon <- dsl_fun_alias[fn]
  form <- if (!is.na(canon)) names(dsl_fun_canonical)[match(canon, dsl_fun_canonical)] else fn
  spec <- dsl_link_args[[form]]
  if (is.null(spec)) return(e)
  if (length(args) == 1L && nm[1] %in% c("", spec[1])) {
    names(e) <- NULL
    return(e)
  }
  bad <- setdiff(nm[nzchar(nm)], spec)
  free <- setdiff(spec, nm)
  if (length(bad) > 0L || anyDuplicated(nm[nzchar(nm)]) || sum(!nzchar(nm)) > length(free) || length(args) == 0L) {
    stop(sprintf("jaba_model: `%s()` takes the arguments %s: %s", fn, paste(spec, collapse = ", "), deparse1(e)), call. = FALSE)
  }
  nm[!nzchar(nm)] <- free[seq_len(sum(!nzchar(nm)))]
  names(args) <- nm
  x <- args[[spec[1]]]
  if (is.null(x)) stop(sprintf("jaba_model: `%s()` needs the argument %s: %s", fn, spec[1], deparse1(e)), call. = FALSE)
  if (form == "log") return(call("/", call("log", x), call("log", args$base)))
  flag <- function(a, default) {
    v <- args[[a]]
    if (is.null(v)) return(default)
    if (!is.logical(v) || length(v) != 1L || is.na(v)) {
      stop(sprintf("jaba_model: `%s` in `%s()` must be TRUE or FALSE: %s", a, fn, deparse1(e)), call. = FALSE)
    }
    v
  }
  if (flag("log.p", FALSE)) {
    stop(sprintf("jaba_model: `log.p = TRUE` is not available in `%s()`; write log(%s(...)): %s", fn, form, deparse1(e)), call. = FALSE)
  }
  upper <- !flag("lower.tail", TRUE)
  loc <- args[[spec[2]]]
  scl <- args[[spec[3]]]
  par <- function(v) if (is.call(v) && !identical(v[[1]], as.name("("))) call("(", v) else v
  if (startsWith(form, "p")) {
    if (!is.null(loc)) x <- call("-", par(x), par(loc))
    if (!is.null(scl)) x <- call("/", par(x), par(scl))
    if (upper) x <- call("-", par(x))
    return(call(canon, x))
  }
  out <- call(canon, x)
  if (!is.null(scl)) out <- call("*", par(scl), out)
  if (upper) return(call("-", loc %||% 0, out))
  if (is.null(loc)) out else call("+", par(loc), out)
}

# 只用到資料的式子的求值環境：資料，加上 IR 的函數（式子裡的 plogis 已改名成 ilogit）
dsl_fold_env <- function(ctx) {
  up <- parent.env(ctx$env)
  if (identical(up, baseenv())) up <- asNamespace("stats")
  funs <- list2env(ir_builtin_funs, parent = up)
  list2env(as.list(ctx$env, all.names = TRUE), parent = funs)
}

# 使用者的函數：options(jaba.ir.custom_funs = )、jaba.rtmb 登記的、或模式所在環境裡的函數（R 內建套件的不算）
dsl_user_fun <- function(fn, ctx) {
  f <- getOption("jaba.ir.custom_funs", list())[[fn]]
  if (is.null(f) && !fn %in% names(ir_builtin_funs)) f <- (jaba_table("fun") %||% list())[[fn]]
  if (is.null(f) && is.environment(ctx$fun_env)) {
    f <- get0(fn, envir = ctx$fun_env, mode = "function")
    if (!is.null(f) && (is.primitive(f) || dsl_base_fun(f))) f <- NULL
  }
  f
}
dsl_base_fun <- function(f) {
  e <- topenv(environment(f) %||% baseenv())
  environmentName(e) %in% c("base", "stats", "utils", "methods", "graphics", "grDevices", "tools", "parallel")
}

# 使用者的函數是不是逐元素：同一組數一次給向量、一次一個一個給，結果要一樣。
# 試不出來（報錯、或給一個數時回傳的不是一個數）就放行，由引擎決定
dsl_probe_fun <- function(f, args) {
  try1 <- function(vals) {
    at <- function(j) lapply(vals, \(v) if (length(v) == 3L) v[j] else v)
    res <- tryCatch(suppressWarnings(list(
      each = lapply(1:3, \(j) do.call(f, at(j))),
      full = do.call(f, vals)
    )), error = function(err) NULL)
    if (is.null(res)) return(TRUE)
    ok1 <- all(vapply(res$each, \(v) is.numeric(v) && length(v) == 1L && is.finite(v), logical(1)))
    if (!ok1) return(TRUE)
    is.numeric(res$full) && length(res$full) == 3L &&
      isTRUE(all.equal(as.vector(res$full), unlist(res$each), tolerance = 1e-8, check.attributes = FALSE))
  }
  mk <- function(base) {
    k <- 0
    lapply(args, \(a) {
      if (!is.call(a) && !is.name(a)) return(a)
      k <<- k + 1
      base + (k - 1) * 0.05 * (base[1] < 1)
    })
  }
  try1(mk(c(0.31, 0.62, 0.47))) && try1(mk(c(1, 3, 2)))
}

# 檢查式子裡的函數，回傳改寫後的式子。
# - 逐元素的函數與彙總函數：往裡面檢查
# - 其他函數（cumsum、rev、sort ……）只用到資料時，照 R 的意思在整份資料上算一次，換成常數
# - 其他函數用到模式裡的量：停下來，說明怎麼寫
# in_red：在彙總函數裡（名稱是整個向量）；in_idx：在 [ ] 裡
dsl_check_funs <- function(e, ctx, where, in_red = FALSE, in_idx = FALSE) {
  if (!is.call(e)) return(e)
  walk <- function(x, red = in_red, idx = in_idx) if (dsl_is_empty(x)) x else dsl_check_funs(x, ctx, where, red, idx)
  head <- e[[1]]
  user <- NULL
  if (is.call(head) && as.character(head[[1]]) %in% c("::", ":::")) {
    fn <- as.character(head[[3]])
    user <- tryCatch(eval(head, baseenv()), error = function(err) {
      stop(sprintf("jaba_model: cannot find `%s` in `%s`", deparse1(head), where), call. = FALSE)
    })
    if (is.primitive(user) || dsl_base_fun(user)) user <- NULL
  } else if (is.name(head)) {
    fn <- as.character(head)
  } else {
    stop(sprintf("jaba_model: call a function by its name in `%s`: %s", where, deparse1(e)), call. = FALSE)
  }
  if (fn == "[") {
    for (k in seq_along(e)[-(1:2)]) {
      if (dsl_is_empty(e[[k]])) next
      ix <- e[[k]]
      if (is.call(ix) && identical(ix[[1]], as.name(":"))) {
        for (m in 2:3) e[[k]][[m]] <- walk(ix[[m]], FALSE, TRUE)
      } else {
        e[[k]] <- walk(ix, in_red, TRUE)
      }
    }
    return(e)
  }
  if (fn %in% dsl_reducers || startsWith(fn, "lpdf_") || fn %in% dsl_elementwise) {
    red <- in_red || dsl_is_reducer(e)
    if (fn %in% dsl_round_funs) dsl_check_rounding(e, ctx, where)
    for (k in seq_along(e)[-1]) e[k] <- list(walk(e[[k]], red))
    return(e)
  }
  user <- user %||% dsl_user_fun(fn, ctx)
  if (!is.null(user)) {
    dsl_check_rounding(e, ctx, where, user)
    if (!in_red && !dsl_probe_fun(user, as.list(e)[-1])) {
      stop(sprintf(paste0("jaba_model: `%s()` in `%s` does not work element by element: f(c(a, b)) differs from ",
        "c(f(a), f(b)). A statement is computed row by row, so this function would change its meaning. ",
        "Compute it before the model and give the result in `data`, or write an elementwise function"), fn, where), call. = FALSE)
    }
    for (k in seq_along(e)[-1]) e[k] <- list(walk(e[[k]]))
    return(e)
  }
  if (fn == "c") return(e)
  vars <- all.vars(e)
  unknown <- setdiff(vars, ctx$data_names)
  if (fn == "softmax") {
    stop(sprintf("jaba_model: `softmax()` in `%s` is not available; write categorical(logit = ...) or divide by the sum: exp(x[row, ]) / sum(exp(x[row, ]))",
      where), call. = FALSE)
  }
  by_row <- dsl_has_empty(e) || (in_red && any(all.names(e) == "["))
  if (length(unknown) == 0L && !by_row && !(in_red && in_idx)) return(dsl_fold(e, ctx, where, fn))
  exists_fn <- exists(fn, mode = "function", envir = asNamespace("stats"))
  if (!exists_fn) {
    stop(sprintf("jaba_model: `%s` uses `%s()`, which is not a known function; register your own with options(jaba.ir.custom_funs = list(%s = %s))",
      where, fn, fn, fn), call. = FALSE)
  }
  why <- if (length(unknown) > 0L) {
    sprintf("it needs %s, which %s not in `data`", paste0("`", unknown, "`", collapse = ", "), if (length(unknown) == 1L) "is" else "are")
  } else {
    "it is applied to a slice of each row"
  }
  stop(sprintf(paste0("jaba_model: `%s()` in `%s` works on a whole vector, but a statement is computed row by row, and %s: %s. ",
    "Use elementwise functions and %s, or index the elements you need"), fn, where, why, deparse1(e),
  paste0(dsl_reducers, "()", collapse = ", ")), call. = FALSE)
}

# 取整數與取餘數：對連續的未知數是一段一段的常數，中間是跳躍，梯度到處是 0。類別變數可以（(z - 1) %% 2）。
# user：使用者的函數，看它的內容裡有沒有用到
dsl_round_funs <- c("round", "signif", "floor", "ceiling", "trunc", "as.integer", "%%", "%/%")
dsl_discrete <- c("bernoulli", "binomial", "categorical", "poisson", "negative_binomial", "zero_inflated_poisson",
  "ordered_logistic", "ordered_probit", "partial_credit", "markov")

dsl_check_rounding <- function(e, ctx, where, user = NULL) {
  roots <- unique(unlist(ctx$cont_roots[intersect(all.vars(e), names(ctx$cont_roots))]))
  if (length(roots) == 0L) return(invisible())
  fn <- as.character(e[[1]])
  if (is.call(e[[1]])) fn <- deparse1(e[[1]])
  used <- if (is.null(user)) fn else if (is.primitive(user)) character() else intersect(all.names(body(user)), dsl_round_funs)
  if (length(used) == 0L) return(invisible())
  show <- function(f) if (grepl("^%", f)) paste0("`", f, "`") else paste0("`", f, "()`")
  stop(sprintf(paste0("jaba_model: `%s` in `%s` %s the unknown `%s`. The result jumps and is flat between the jumps, ",
    "so an optimizer or quadrature cannot use it. Write a smooth function of `%s`, or a variable with a few values: ",
    "`z ~ categorical(p) |> enumerate()`. For cond_gibbs() write comparisons, for example (%s > 0) + (%s > 1)"),
  deparse1(e), where, if (is.null(user)) paste("applies", show(used), "to") else paste("uses", show(used[1]), "on"),
  paste(roots, collapse = "`, `"), roots[1], roots[1], roots[1]), call. = FALSE)
}

# fix() 的值要在先驗的範圍裡：lower、upper、uniform() 的兩端，與分配本身的範圍。範圍外的密度是 0，各引擎的處理不一樣，
# 所以在這裡停。界限上的值可以（lognormal() 與 inv_gamma() 的 0 除外，那裡密度是 0）。界限含未知數時不檢查
dsl_check_fix <- function(name, vals, dims, stmt, dist, ctx) {
  vals <- as.vector(vals)
  set <- which(!is.na(vals))
  if (length(set) == 0L) return(invisible())
  loops <- list()
  while (is.call(stmt) && identical(stmt[[1]], as.name("for"))) {
    loops[[as.character(stmt[[2]])]] <- seq_len(as.integer(stmt[[3]][[3]]))
    stmt <- stmt[[4]]
  }
  d <- stmt[[3]]
  env <- dsl_index_env(ctx)
  grid <- if (length(loops) > 0L) as.list(expand.grid(loops[order(match(names(loops), as.character(as.list(stmt[[2]])[-(1:2)])))]))
  at <- function(b) {
    x <- tryCatch(suppressWarnings(as.numeric(eval(b, grid, env))), error = \(err) NA_real_)
    if (length(x) %in% c(1L, length(vals))) rep_len(x, length(vals)) else rep(NA_real_, length(vals))
  }
  unit <- dist %in% c("beta", "beta_proportion")
  pos <- unit || dist %in% c("lognormal", "exponential", "gamma", "inv_gamma", "weibull", "half_normal", "half_flat", "pc_sd", "pc_prec")
  lo <- rep(if (pos) 0 else -Inf, length(vals))
  hi <- rep(if (unit) 1 else Inf, length(vals))
  narrow <- function(a, b) {
    lo <<- pmax(lo, at(a), na.rm = TRUE)
    hi <<- pmin(hi, at(b), na.rm = TRUE)
  }
  if (identical(d[[1]], as.name("T"))) {
    narrow(d[[3]], d[[4]])
    d <- d[[2]]
  }
  if (dist == "uniform") narrow(d$min, d$max)
  tol <- 1e-10 * pmax(1, abs(vals))
  out <- set[vals[set] < (lo - tol)[set] | vals[set] > (hi + tol)[set] | (dist %in% c("lognormal", "inv_gamma") & vals[set] <= 0)]
  if (length(out) == 0L) return(invisible())
  shown <- vapply(utils::head(out, 3L), \(k) {
    el <- if (length(vals) == 1L) name else sprintf("%s[%s]", name, paste(arrayInd(k, dims), collapse = ", "))
    range <- if (is.finite(hi[k]) && is.finite(lo[k])) sprintf("between %.4g and %.4g", lo[k], hi[k]) else
      if (is.finite(lo[k])) sprintf("%s %.4g", if (vals[k] == lo[k]) "above" else "from", lo[k]) else sprintf("up to %.4g", hi[k])
    sprintf("%s = %.4g, but its prior allows values %s", el, vals[k], range)
  }, "")
  stop(sprintf("jaba_model: fix() for `%s` is outside the range of its prior: %s%s. Fix it inside the range, or change the prior",
    name, paste(shown, collapse = "; "), if (length(out) > 3L) sprintf(" (and %d more)", length(out) - 3L) else ""), call. = FALSE)
}

dsl_random_funs <- c("sample", "sample.int", paste0("r", c("norm", "unif", "exp", "gamma", "beta", "binom", "pois", "t", "chisq",
  "cauchy", "logis", "lnorm", "nbinom", "geom", "hyper", "weibull", "f", "multinom", "Wishart", "signrank", "wilcox")))

# 只用到資料、但不是逐元素的函數：在整份資料上算一次，存成常數，回傳它的名稱（長度 1 時直接回傳數字）
dsl_fold <- function(e, ctx, where, fn) {
  advice <- sprintf("compute it before the model and give the result in `data`: %s", deparse1(e))
  if (any(all.names(e) %in% dsl_random_funs)) {
    stop(sprintf("jaba_model: `%s` in `%s` draws random numbers; %s", deparse1(e), where, advice), call. = FALSE)
  }
  raw <- vapply(all.vars(e), \(v) is.character(ctx$env[[v]]) || is.factor(ctx$env[[v]]), logical(1))
  if (any(raw)) {
    stop(sprintf("jaba_model: `%s()` in `%s` is applied to the labels in `%s`; %s", fn, where, names(raw)[raw][1], advice), call. = FALSE)
  }
  value <- tryCatch(suppressWarnings(eval(e, dsl_fold_env(ctx))), error = function(err) {
    stop(sprintf("jaba_model: cannot evaluate `%s()` in `%s` (%s); %s", fn, where, conditionMessage(err), advice), call. = FALSE)
  })
  if (is.logical(value)) value <- value + 0
  if (!is.numeric(value) || length(value) == 0L || anyNA(value)) {
    stop(sprintf("jaba_model: `%s()` in `%s` does not give numbers without missing values; %s", fn, where, advice), call. = FALSE)
  }
  if (length(value) == 1L) return(as.numeric(value))
  nm <- dsl_new_name(ctx, make.names(paste0(where, "_", if (fn == ":") "seq" else fn)))
  d <- dim(value)
  value <- if (is.null(d) || sum(d > 1L) <= 1L) as.vector(value) else array(as.vector(value), d)
  ctx$constants[[nm]] <- value
  ctx$dims[[nm]] <- as.integer(dim(value) %||% length(value))
  ctx$folded <- c(ctx$folded, nm)
  as.name(nm)
}

# 式子在一列裡的形狀：len 是長度（不知道時 NA），wide 是有沒有切片或整個向量，by_row 是有沒有逐列的索引。
# 順便檢查彙總函數（引數在一列裡算，名稱是整個向量）：
# - sum(a[p])、sum(X %*% a) 在每一列只剩一個數，不是整個向量的和
# - 長度不同時不循環補齊
# n 是逐列索引的列數
dsl_shape <- function(e, ctx, where, in_red = FALSE) {
  one <- list(len = 1L, wide = FALSE, by_row = FALSE, n = 1L)
  if (is.name(e) && nzchar(as.character(e))) {
    d <- ctx$dims[[as.character(e)]]
    if (is.null(d) || !in_red) return(one)
    return(list(len = if (length(d) == 1L) d else NA_integer_, wide = length(d) != 1L || d > 1L, by_row = FALSE, n = 1L))
  }
  if (!is.call(e)) return(one)
  merge <- function(ss, what) {
    lens <- vapply(ss, `[[`, 1L, "len")
    k <- unique(lens[!is.na(lens) & lens != 1L])
    if (length(k) > 1L) {
      stop(sprintf("jaba_model: the parts of `%s` in `%s` have the lengths %s; they must have the same length",
        dsl_show(what, ctx), where, paste(k, collapse = " and ")), call. = FALSE)
    }
    list(len = if (anyNA(lens)) NA_integer_ else if (length(k) > 0L) k else 1L, wide = any(vapply(ss, `[[`, NA, "wide")),
      by_row = any(vapply(ss, `[[`, NA, "by_row")), n = max(vapply(ss, `[[`, 1L, "n")))
  }
  if (identical(e[[1]], as.name("["))) {
    d <- if (is.name(e[[2]])) ctx$dims[[as.character(e[[2]])]]
    out <- one
    for (a in seq_along(e)[-(1:2)]) {
      ix <- if (dsl_is_empty(e[[a]])) NULL else e[[a]]
      if (is.null(ix)) {
        k <- if (length(d) == length(e) - 2L) d[a - 2L] else NA_integer_
      } else if (dsl_is_range(ix)) {
        ends <- if (all(all.vars(ix) %in% ctx$data_names)) {
          tryCatch(suppressWarnings(lapply(as.list(ix)[-1], eval, dsl_index_env(ctx))), error = \(err) NULL)
        }
        k <- if (!is.null(ends) && all(lengths(ends) == 1L)) as.integer(abs(ends[[2]] - ends[[1]]) + 1) else NA_integer_
      } else {
        dsl_shape(ix, ctx, where)
        rows <- tryCatch(dsl_rows(ix, ctx$dims), error = \(err) 1L)
        if (rows > 1L) out[c("by_row", "n")] <- list(TRUE, rows)
        next
      }
      out$len <- if (out$wide) NA_integer_ else k
      out$wide <- TRUE
    }
    return(out)
  }
  fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
  args <- as.list(e)[-1]
  if (!dsl_is_reducer(e)) {
    ss <- lapply(args, dsl_shape, ctx = ctx, where = where, in_red = in_red)
    if (length(ss) == 0L) return(one)
    if (!in_red || !fn %in% dsl_elementwise) {
      # 不在彙總函數裡（長度由 dsl_rows() 看），或使用者的函數（長度不知道）
      return(list(len = if (in_red) NA_integer_ else 1L, wide = in_red && any(vapply(ss, `[[`, NA, "wide")),
        by_row = any(vapply(ss, `[[`, NA, "by_row")), n = max(vapply(ss, `[[`, 1L, "n"))))
    }
    return(merge(ss, e))
  }
  if (fn == "mean" && length(args) != 1L) {
    stop(sprintf("jaba_model: `mean()` takes one argument in a model: %s", dsl_show(e, ctx)), call. = FALSE)
  }
  ss <- lapply(args, dsl_shape, ctx = ctx, where = where, in_red = TRUE)
  if (fn == "inprod" && length(ss) == 2L && !anyNA(c(ss[[1]]$len, ss[[2]]$len)) && ss[[1]]$len != ss[[2]]$len) {
    stop(sprintf("jaba_model: the two parts of the product `%s` in `%s` have the lengths %d and %d; they must have the same length",
      dsl_show(e, ctx), where, ss[[1]]$len, ss[[2]]$len), call. = FALSE)
  }
  for (k in seq_along(ss)) {
    s <- ss[[k]]
    if (s$by_row && (!s$wide || (!dsl_row_slice(args[[k]], ctx) && identical(s$len, s$n)))) {
      stop(sprintf(paste0("jaba_model: `%s` in `%s` is computed in every row, where `%s` is the value of that row and not the whole vector. ",
        "To use all rows, give it a name first: v <- %s, then %s(v)"), dsl_show(e, ctx), where, dsl_show(args[[k]], ctx), dsl_show(args[[k]], ctx), fn),
      call. = FALSE)
    }
  }
  list(len = 1L, wide = FALSE, by_row = any(vapply(ss, `[[`, NA, "by_row")), n = max(vapply(ss, `[[`, 1L, "n")))
}

# 訊息裡的式子：dsl_matmul() 改寫成的 inprod(X[X_row, ], b) 還原成使用者寫的 X %*% b
dsl_show <- function(e, ctx) {
  back <- function(x) {
    if (!is.call(x)) return(x)
    for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]]) && !is.null(x[[k]])) x[[k]] <- back(x[[k]])
    a <- if (identical(x[[1]], as.name("inprod")) && length(x) == 3L) x[[2]]
    if (is.call(a) && length(a) == 4L && is.name(a[[3]]) && as.character(a[[3]]) %in% setdiff(names(ctx$constants), ctx$folded)) {
      return(call("%*%", a[[2]], x[[3]]))
    }
    x
  }
  deparse1(back(e))
}

# 有沒有一個切片跟著列走（X[row, ]）
dsl_row_slice <- function(e, ctx) {
  if (!is.call(e) || dsl_is_reducer(e)) return(FALSE)
  if (identical(e[[1]], as.name("["))) {
    s <- dsl_shape(e, ctx, "")
    return(s$wide && s$by_row)
  }
  any(vapply(as.list(e)[-1], dsl_row_slice, NA, ctx = ctx))
}

# 一個敘述的全部式子。只用到資料的向量、矩陣引數由 dsl_constant() 整個算好，不在這裡拆
dsl_check_stmt <- function(s, ctx) {
  where <- if (isTRUE(s$standalone_ll) && length(s$lhs_vars) > 0L) paste(s$lhs_vars, collapse = "_") else s$name
  chk <- function(e) {
    if (is.null(e)) return(NULL)
    e <- dsl_check_index(dsl_check_funs(e, ctx, where), ctx, where)
    dsl_shape(e, ctx, where)
    e
  }
  if (!is.null(s$value)) s$value <- chk(s$value)
  if (length(s$args) > 0L) {
    spec <- dsl_dist_table()[[s$dist]]
    whole <- c(spec$vec, spec$vec_maybe, spec$mat, if (identical(spec$out, "corr")) names(s$args))
    if (identical(spec$out, "markov")) whole <- names(s$args)
    for (a in names(s$args)) {
      e <- s$args[[a]]
      data_only <- is.call(e) && !identical(e[[1]], as.name("[")) && all(all.vars(e) %in% ctx$data_names) && !dsl_has_empty(e)
      if (a %in% whole && data_only) next
      s$args[a] <- list(chk(e))
    }
  }
  if (!is.null(s$mixture)) {
    w <- s$mixture$weight
    if (!(is.call(w) && !identical(w[[1]], as.name("[")) && all(all.vars(w) %in% ctx$data_names) && !dsl_has_empty(w))) {
      s$mixture$weight <- chk(w)
    }
    s$mixture$comps <- lapply(s$mixture$comps, chk)
  }
  for (b in c("lower", "upper")) if (!is.null(s[[b]])) s[[b]] <- chk(s[[b]])
  s
}

# 只用到資料的索引在這裡求值，檢查它落在變數的維度裡。模式裡有敘述的變數（可能有缺失）不檢查缺失
dsl_check_index <- function(e, ctx, where) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
    v <- as.character(e[[2]])
    d <- ctx$dims[[v]]
    idx <- as.list(e)[-(1:2)]
    for (a in seq_along(idx)) {
      if (dsl_is_empty(idx[[a]])) next
      ix <- idx[[a]]
      dsl_check_index(ix, ctx, where)
      if (length(d) != length(idx)) next
      vars <- all.vars(ix)
      if (!all(vars %in% c(ctx$data_names, names(ctx$constants)))) next
      ends <- if (is.call(ix) && identical(ix[[1]], as.name(":"))) as.list(ix)[-1] else list(ix)
      if (any(vapply(ends, dsl_has_empty, logical(1)))) next
      for (en in ends) {
        val <- tryCatch(suppressWarnings(eval(en, dsl_index_env(ctx))), error = function(err) NULL)
        if (is.null(val)) next
        ir_check_index(val, d[a], deparse1(en), v, if (length(d) > 1L) a, where, allow_na = any(vars %in% ctx$stoch_names))
        dsl_check_unit(val, d[a], ix, e, v, a, ctx)
      }
    }
    return(e)
  }
  for (k in seq_along(e)[-1]) if (!dsl_is_empty(e[[k]])) dsl_check_index(e[[k]], ctx, where)
  e
}

# 一列一個值的向量（或矩陣的列）卻用單位的索引去讀：curve[person] 的 curve 應該一人一個值。
# 維度檢查抓不到，因為索引沒有超出範圍。每個索引值都重複、而且只讀到前半的時候才警告（y[prev] 這種往前一列的不算）
dsl_check_unit <- function(val, size, ix, e, v, axis, ctx) {
  if (axis != 1L || !is.name(ix) || !v %in% c(ctx$data_names, ctx$determ_names) || size < 4 || length(val) != size) return(invisible())
  top <- suppressWarnings(max(as.numeric(val), na.rm = TRUE))
  if (!isTRUE(top <= size / 2)) return(invisible())
  warning(sprintf(paste("jaba_model: `%s` has %d values, one per row of `%s`, but `%s` reads only the first %d.",
    "Give one value per `%s` (%d values), or write `%s` without the index `%s`"),
  v, as.integer(size), as.character(ix), deparse1(e), as.integer(top), as.character(ix), as.integer(top), v, as.character(ix)), call. = FALSE)
}

# 索引的求值環境：資料與常數；x[i, j] 逐元素取
dsl_index_env <- function(ctx) {
  env <- dsl_fold_env(ctx)
  for (nm in names(ctx$constants)) env[[nm]] <- ctx$constants[[nm]]
  env[["["]] <- ir_elementwise_bracket
  env
}

# 一維敘述裡名稱的軸：有軸名的長度 n 向量要和左邊（與彼此）同一軸。回傳這一軸的名稱（沒有就是 NULL）
dsl_row_axis <- function(e, ctx, n, where, axis = NULL) {
  from <- where
  walk <- function(x) {
    if (is.name(x)) {
      v <- as.character(x)
      d <- ctx$dims[[v]]
      if (length(d) != 1L || d == 1L) return(invisible())
      ax <- ctx$dim_names[[v]][1L] %||% ctx$row_axis[[v]]
      if (is.null(ax) || is.na(ax) || !nzchar(ax)) return(invisible())
      if (is.null(axis)) {
        axis <<- ax
        from <<- v
      } else if (!identical(axis, ax)) {
        stop(sprintf(paste0("jaba_model: in `%s`, `%s` runs over the axis `%s` but `%s` runs over `%s`; ",
          "index it, as in %s[index]"), where, v, ax, from, axis, v), call. = FALSE)
      }
      return(invisible())
    }
    if (!is.call(x) || identical(x[[1]], as.name("[")) || dsl_is_reducer(x)) return(invisible())
    for (k in seq_along(x)[-1]) if (!dsl_is_empty(x[[k]])) walk(x[[k]])
  }
  if (n > 1L) walk(e)
  axis
}
