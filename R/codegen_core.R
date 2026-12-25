# 轉譯核心：把 jaba_model() 寫的模式轉成 Stan（cmdstanr）與 PyMC 程式碼（2026-12-21 由原型 jaba2ppl 併入；
# 原型與驗證在 lab20261214/work20261221_codegen/，評估見 jaba.torch 實驗日誌 TE340）
#
# 做法：直接用 jaba.ir 的敘述剖析器 dsl_statement() / dsl_order()，在「向量化敘述」層級轉譯，
# 不走展開到逐元素的圖 IR（那一層已經展成 N 列，轉出來的程式會很長）。
#
#   out <- jaba_to_stan(model, data)    # list(code, data)
#   out <- jaba_to_pymc(model, data)    # list(code, data)
#
# 主要規則：
#   - 參數的支撐（lognormal、half_normal、pc_sd 等）轉成 Stan 的 <lower=0> 與 PyMC 對應分配
#   - 管線 |> quadrature() / laplace() / latent() 在 Stan / PyMC 裡就是一般參數（全貝氏抽樣）；
#     預設把這些潛在變數改成非中心化寫法（noncentered = TRUE），因為 NUTS 在階層漏斗上需要
#   - 兩個向量索引 x[a, b] 在 DSL 是逐列配對，Stan 用 helper 函數 gather2()，PyMC 用 numpy 進階索引
#   - PyMC 是 0-based：當索引用的資料減 1，序位 / 類別結果也減 1
#   - 還不支援的語法直接報錯，不靜默亂轉：|> cut()（全貝氏沒有 cut 後驗）、|> tie()、mixture()、markov()、
#     random_walk()、wishart()、flat()、多個 |> enumerate() 變數、enumerate(bernoulli()) 的 K > 6

j2p_stop <- function(...) stop("jaba_to_stan/jaba_to_pymc: ", ..., call. = FALSE)

# ---- 1. 剖析 ----
j2p_parse <- function(model, data, strict = TRUE) {
  if (!inherits(model, "jaba_dsl")) j2p_stop("`model` must come from jaba_model()")
  body <- model$expr
  stmts <- lapply(as.list(body)[-1], \(e) j2p_drop_bounds(dsl_statement(e, strict = strict), data))
  for (s in stmts) {
    j2p_check_fix(s)
    if (!is.null(s$cut)) {
      j2p_stop("`|> cut()` on `", s$name, "` is a two-step cut-posterior estimator and has no full-Bayes Stan / PyMC equivalent")
    }
    if (!is.null(s$method) && s$method$name == "enumerate" && !(s$dist %in% c("categorical", "bernoulli", "markov"))) {
      j2p_stop("`", s$name, " |> enumerate()` is only supported for categorical(), bernoulli(), and markov()")
    }
    if (s$kind == "stoch" && identical(s$dist, "markov") && (is.null(s$method) || !identical(s$method$name, "enumerate"))) {
      j2p_stop("`", s$name, " ~ markov(...)` requires `|> enumerate()` for Stan / PyMC marginalization")
    }
  }
  stmts <- dsl_order(stmts)
  for (k in seq_along(stmts)) {
    s <- stmts[[k]]
    if (s$kind == "stoch") {
      is_mix <- !is.null(s$mixture)
      if (is_mix || identical(s$dist, "loglik")) {
        stmts[[k]]$role <- "obs"
        if (is.na(s$name) || !nzchar(s$name)) {
          stmts[[k]]$name <- sprintf("mix_obs_%d", k)
        }
      } else {
        stmts[[k]]$role <- if (!is.null(data[[s$name]])) "obs" else "param"
      }
    } else {
      stmts[[k]]$role <- "determ"
    }
  }
  stmts
}

# 變數寫好以後才算的程式碼：dims 是它的形狀，vars 是原式裡的名稱
j2p_code <- function(code, dims, vars = character()) {
  structure(list(code = code, shape = list(type = "real", dims = dims), vars = vars), class = "j2p_code")
}
j2p_vars <- function(e) if (inherits(e, "j2p_code")) e$vars else all.vars(e)

# 分配本來就在的界限（gamma 的 lower = 0）不是截斷，拿掉：Stan 的 gamma_lccdf() 收到負的界限會停
j2p_drop_bounds <- function(s, data) {
  at_most <- function(b, end) !is.null(b) && is.numeric(v <- j2p_const(b, data)) && length(v) > 0L && all(!is.na(v) & end(v))
  if (s$kind != "stoch" || !(s$dist %in% c("lognormal", "exponential", "gamma", "beta"))) return(s)
  if (at_most(s$lower, \(v) v <= 0)) s["lower"] <- list(NULL)
  if (s$dist == "beta" && at_most(s$upper, \(v) v >= 1)) s["upper"] <- list(NULL)
  s
}

# 程式自己產生的名稱都經過這裡：用過的加上數字（Stan 不收結尾是兩個底線的名稱，所以不用 dsl_new_name()）
j2p_new_name <- function(ctx, v) {
  out <- v
  k <- 1L
  while (out %in% ctx$taken) out <- paste0(v, k <- k + 1L)
  ctx$taken <- c(ctx$taken, out)
  out
}

# 不能再用的名稱：資料、模式的變數，和程式裡固定的
j2p_taken <- function(stmts, data, target) {
  v <- c(names(data), unlist(lapply(stmts, \(s) c(s$name, s$lhs_vars))))
  if (target == "pymc") v <- c(v, vapply(v, j2p_py_id, ""), paste0(names(data), "_idx"), paste0("data_", names(data)), "pm", "np", "pt", "json", "data", "model")
  unique(v[!is.na(v)])
}

# 同一個名稱寫了兩次的程式：Python 後面的會蓋掉前面的而沒有訊息，Stan 不能編譯。在這裡停
j2p_stop_twice <- function(v) {
  if (length(v) == 0L) return(invisible())
  j2p_stop("the program needs the name `", v[1L], "` for a quantity of its own, and the model or the data has it too. ",
    "Give your variable another name")
}

# ---- 2. 形狀 ----
# shape = list(type = "int"/"real", dims = integer())；dims 長度 0 純量、1 向量、2 矩陣
j2p_data_shape <- function(x) {
  d <- dim(x) %||% length(x)
  whole <- is.numeric(x) && all(is.na(x) | x == round(x))
  list(type = if (whole) "int" else "real", dims = if (length(x) == 1L && is.null(dim(x))) integer() else as.integer(d))
}

j2p_eval_dim <- function(e, data) {
  if (is.null(e)) return(NULL)
  v <- eval(e, envir = data, enclos = baseenv())
  if (is.character(v)) j2p_stop("named dims (dim = \"person\") are not supported yet; use dim = N")
  as.integer(v)
}

j2p_const <- function(e, data) {
  tryCatch(eval(e, envir = data, enclos = baseenv()), error = \(err) NULL)
}

# 參數的支撐 → 下界、上界（程式碼）。ctx：使用者寫的式子要轉譯（R 的 2^3 在 Python 是別的運算）
j2p_bounds <- function(s, ctx) {
  code <- function(b) if (is.numeric(b)) deparse1(b) else j2p_expr(b, ctx)$code
  pos <- c("lognormal", "exponential", "gamma", "inv_gamma", "half_normal", "pc_sd", "pc_prec", "half_flat", "weibull")
  lo <- NULL; hi <- NULL
  if (s$dist %in% pos) lo <- "0"
  if (s$dist %in% c("beta", "beta_proportion")) { lo <- "0"; hi <- "1" }
  if (s$dist == "uniform") { lo <- code(s$args$lower); hi <- code(s$args$upper) }
  if (!is.null(s$lower)) lo <- code(s$lower)
  if (!is.null(s$upper)) hi <- code(s$upper)
  list(lo = lo, hi = hi)
}
j2p_has_bounds <- function(s) !is.null(s$lower) || !is.null(s$upper)

# ---- 3. 運算式轉譯（共用骨架，target = "stan" / "pymc"） ----
j2p_fun_stan <- c(ilogit = "inv_logit", inv_logit = "inv_logit", phi = "Phi", logit = "logit", probit = "inv_Phi", exp = "exp",
                  log = "log", log1p = "log1p", sqrt = "sqrt", abs = "abs", sum = "sum", mean = "mean",
                  tanh = "tanh", lgamma = "lgamma")
j2p_fun_pymc <- c(ilogit = "pm.math.invlogit", inv_logit = "pm.math.invlogit", phi = "pm.math.invprobit", logit = "pm.math.logit",
                  probit = "pm.math.probit", exp = "pm.math.exp", log = "pm.math.log", log1p = "pm.math.log1p",
                  sqrt = "pm.math.sqrt", abs = "pm.math.abs", sum = "pm.math.sum", mean = "pm.math.mean",
                  tanh = "pm.math.tanh", lgamma = "pt.gammaln")

j2p_num <- function(x) {
  s <- format(x, digits = 15)
  if (!grepl("[.eE]", s) && !grepl("Inf", s)) s <- paste0(s, ".0")
  s
}

# Python 保留字清單（例如因素負荷量常叫 lambda）：Python 變數名加底線，但 PyMC RV 名稱維持原名
j2p_py_kw <- c(
  "False", "None", "True", "and", "as", "assert", "async", "await", "break",
  "class", "continue", "def", "del", "elif", "else", "except", "finally",
  "for", "from", "global", "if", "import", "in", "is", "lambda", "nonlocal",
  "not", "or", "pass", "raise", "return", "try", "while", "with", "yield"
)
j2p_py_id <- function(nm) if (nm %in% j2p_py_kw) paste0(nm, "_") else nm

# ctx：sym（名稱 → shape）、target、idx_names（PyMC 裡當索引用的資料）
j2p_expr <- function(e, ctx, index_ctx = FALSE) {
  if (inherits(e, "j2p_code")) return(unclass(e))
  tgt <- ctx$target
  if (is.numeric(e)) {
    if (length(e) != 1L) j2p_stop("literal vectors are not supported in expressions; put them in data")
    if (index_ctx) {
      v <- as.integer(e) - if (tgt == "pymc") 1L else 0L
      return(list(code = as.character(v), shape = list(type = "int", dims = integer())))
    }
    return(list(code = j2p_num(e), shape = list(type = "real", dims = integer())))
  }
  if (is.name(e)) {
    nm <- as.character(e)
    c_nms <- ctx$enum_c_names %||% ctx$enum_c_name
    if (!is.null(c_nms) && nm %in% c_nms) {
      if (tgt == "pymc" && !index_ctx) {
        return(list(code = sprintf("(%s + 1)", nm), shape = list(type = "int", dims = integer())))
      }
      return(list(code = nm, shape = list(type = "int", dims = integer())))
    }
    sh <- ctx$sym[[nm]]
    if (is.null(sh)) j2p_stop("unknown name `", nm, "`")
    if (index_ctx) {
      if (tgt == "pymc") { ctx$idx_names <- union(ctx$idx_names, nm); return(list(code = paste0(nm, "_idx"), shape = sh)) }
      ctx$stan_int <- union(ctx$stan_int, nm)
      return(list(code = nm, shape = sh))
    }
    code <- if (tgt == "pymc") j2p_py_id(nm) else nm
    if (tgt == "stan" && !index_ctx && isTRUE(sh$is_data) && sh$type == "int" && length(sh$dims) == 2L) {
      ctx$stan_real <- union(ctx$stan_real, nm)
    }
    if (tgt == "stan" && isTRUE(sh$is_data) && sh$type == "int" && length(sh$dims) == 1L) {
      ctx$stan_int <- union(ctx$stan_int, nm)
      code <- sprintf("to_vector(%s)", nm)
    }
    if (tgt == "pymc" && isTRUE(sh$is_data)) code <- sprintf("data_%s", nm)
    if (tgt == "pymc" && isTRUE(sh$is_data) && length(sh$dims) == 0L) code <- j2p_py_id(nm)
    return(list(code = code, shape = sh))
  }
  if (!is.call(e)) j2p_stop("cannot translate `", deparse1(e), "`")
  fn <- as.character(e[[1]])
  args <- as.list(e)[-1]

  if (fn == "(") {
    a <- j2p_expr(args[[1]], ctx, index_ctx)
    return(list(code = paste0("(", a$code, ")"), shape = a$shape))
  }
  if (fn == "[") return(j2p_index(e, ctx, index_ctx))
  if (fn %in% c("+", "-", "*", "/", "^")) {
    if (length(args) == 1L) {
      a <- j2p_expr(args[[1]], ctx, index_ctx)
      return(list(code = paste0(fn, a$code), shape = a$shape))
    }
    a <- j2p_expr(args[[1]], ctx, index_ctx)
    b <- j2p_expr(args[[2]], ctx, index_ctx)
    da <- a$shape$dims; db <- b$shape$dims
    # 逐列廣播：(1D [N], 2D [N, K]) 或 (2D [N, K], 1D [N])
    if (length(da) == 1L && length(db) == 2L && da[1] == db[1]) {
      op <- if (tgt == "stan" && fn %in% c("*", "/", "^")) paste0(".", fn) else if (tgt == "pymc" && fn == "^") "**" else fn
      code <- if (tgt == "stan") {
        sprintf("(rep_matrix(%s, cols(%s)) %s %s)", a$code, b$code, op, b$code)
      } else {
        sprintf("((%s)[:, None] %s %s)", a$code, op, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = db)))
    }
    if (length(da) == 2L && length(db) == 1L && da[1] == db[1]) {
      op <- if (tgt == "stan" && fn %in% c("*", "/", "^")) paste0(".", fn) else if (tgt == "pymc" && fn == "^") "**" else fn
      code <- if (tgt == "stan") {
        sprintf("(%s %s rep_matrix(%s, cols(%s)))", a$code, op, b$code, a$code)
      } else {
        sprintf("(%s %s (%s)[:, None])", a$code, op, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = da)))
    }
    if (length(da) > 0L && length(db) > 0L && !identical(da, db)) {
      j2p_stop("shapes do not match in `", deparse1(e), "`: [", paste(da, collapse = ","), "] vs [",
               paste(db, collapse = ","), "]")
    }
    dims <- if (length(da) > 0L) da else db
    type <- if (a$shape$type == "int" && b$shape$type == "int" && fn != "/") "int" else "real"
    op <- fn
    if (tgt == "stan" && length(da) > 0L && length(db) > 0L && fn %in% c("*", "/", "^")) op <- paste0(".", fn)
    if (tgt == "stan" && fn == "^" && length(dims) > 0L) op <- ".^"
    if (tgt == "pymc" && fn == "^") op <- "**"
    return(list(code = paste(a$code, op, b$code), shape = list(type = type, dims = dims)))
  }
  if (fn == "%*%") {
    a <- j2p_expr(args[[1]], ctx); b <- j2p_expr(args[[2]], ctx)
    dims <- c(a$shape$dims[1], if (length(b$shape$dims) > 1L) b$shape$dims[2])
    op <- if (tgt == "stan") "*" else "@"
    return(list(code = paste(a$code, op, b$code), shape = list(type = "real", dims = dims[!is.na(dims)])))
  }
  if (fn == "inprod") {
    if (length(args) != 2L) j2p_stop("inprod() expects 2 arguments")
    a <- j2p_expr(args[[1]], ctx)
    b <- j2p_expr(args[[2]], ctx)
    da <- a$shape$dims
    db <- b$shape$dims
    if (length(da) == 2L && length(db) == 2L) {
      code <- if (tgt == "stan") {
        sprintf("rows_dot_product(%s, %s)", a$code, b$code)
      } else {
        sprintf("pt.sum(%s * %s, axis=1)", a$code, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = da[1])))
    }
    if (length(da) == 2L && length(db) == 1L) {
      code <- if (tgt == "stan") {
        sprintf("(%s * %s)", a$code, b$code)
      } else {
        sprintf("(%s @ %s)", a$code, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = da[1])))
    }
    if (length(da) == 1L && length(db) == 2L) {
      code <- if (tgt == "stan") {
        sprintf("(%s * %s)", b$code, a$code)
      } else {
        sprintf("(%s @ %s)", b$code, a$code)
      }
      return(list(code = code, shape = list(type = "real", dims = db[1])))
    }
    if (length(da) == 1L && length(db) == 1L) {
      code <- if (tgt == "stan") {
        sprintf("dot_product(%s, %s)", a$code, b$code)
      } else {
        sprintf("pt.dot(%s, %s)", a$code, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = integer())))
    }
    j2p_stop("unsupported shapes in inprod(): [", paste(da, collapse = ","), "] and [", paste(db, collapse = ","), "]")
  }
  if (fn %in% c("max", "min")) {
    if (length(args) == 1L) {
      a <- j2p_expr(args[[1]], ctx)
      return(list(code = sprintf("%s(%s)", if (tgt == "stan") fn else paste0("pt.", fn), a$code),
                  shape = list(type = "real", dims = integer())))
    }
    if (length(args) == 2L) {
      a <- j2p_expr(args[[1]], ctx)
      b <- j2p_expr(args[[2]], ctx)
      dims <- if (length(a$shape$dims) > 0L) a$shape$dims else b$shape$dims
      code <- if (tgt == "stan") {
        sprintf("f%s(%s, %s)", fn, a$code, b$code)
      } else {
        sprintf("pt.%s(%s, %s)", if (fn == "max") "maximum" else "minimum", a$code, b$code)
      }
      return(list(code = code, shape = list(type = "real", dims = dims)))
    }
    j2p_stop(fn, "() expects 1 or 2 arguments")
  }
  if (fn == "c") {
    els <- lapply(args, j2p_expr, ctx = ctx)
    if (!all(vapply(els, \(r) length(r$shape$dims) == 0L, logical(1)))) {
      j2p_stop("c() only supports scalar elements")
    }
    K <- as.integer(length(els))
    codes <- vapply(els, `[[`, "", "code")
    code <- if (tgt == "stan") {
      if (length(unique(codes)) == 1L) {
        sprintf("rep_vector(%s, %d)", codes[1], K)
      } else {
        sprintf("[%s]'", paste(codes, collapse = ", "))
      }
    } else {
      if (all(vapply(args, is.numeric, logical(1)))) {
        sprintf("np.array([%s])", paste(codes, collapse = ", "))
      } else {
        sprintf("pt.stack([%s])", paste(codes, collapse = ", "))
      }
    }
    return(list(code = code, shape = list(type = "real", dims = K)))
  }
  if (fn == "rep") {
    if (length(args) != 2L) j2p_stop("rep() expects 2 arguments")
    x_r <- j2p_expr(args[[1]], ctx)
    n_val <- j2p_const(args[[2]], ctx$data)
    if (is.null(n_val) || length(n_val) != 1L) j2p_stop("rep() length must be a constant scalar")
    n_code <- if (is.name(args[[2]])) {
      if (tgt == "pymc") j2p_py_id(as.character(args[[2]])) else as.character(args[[2]])
    } else {
      as.character(as.integer(n_val))
    }
    code <- if (tgt == "stan") {
      sprintf("rep_vector(%s, %s)", x_r$code, n_code)
    } else if (is.numeric(args[[1]])) {
      sprintf("np.full(%s, %s)", n_code, x_r$code)
    } else {
      sprintf("pt.repeat(%s, %s)", x_r$code, n_code)
    }
    return(list(code = code, shape = list(type = "real", dims = as.integer(n_val))))
  }
  if (fn == "diag" && length(args) == 1L) {
    k_val <- j2p_const(args[[1]], ctx$data)
    if (is.null(k_val) || length(k_val) != 1L) j2p_stop("diag() size must be a constant scalar")
    k_code <- if (is.name(args[[1]])) {
      if (tgt == "pymc") j2p_py_id(as.character(args[[1]])) else as.character(args[[1]])
    } else {
      as.character(as.integer(k_val))
    }
    code <- if (tgt == "stan") {
      sprintf("diag_matrix(rep_vector(1.0, %s))", k_code)
    } else {
      sprintf("np.eye(%s)", k_code)
    }
    ki <- as.integer(k_val)
    return(list(code = code, shape = list(type = "real", dims = c(ki, ki))))
  }
  if (fn == "prod" && length(args) == 1L) {
    inner <- args[[1]]
    if (is.call(inner) && (identical(inner[[1]], as.name("^")) || identical(inner[[1]], as.name("pow"))) && length(inner) == 3L) {
      base_r <- j2p_expr(inner[[2]], ctx)
      exp_r <- j2p_expr(inner[[3]], ctx)
      db <- base_r$shape$dims; de <- exp_r$shape$dims
      if (length(db) == 1L && length(de) == 2L && db[1] == de[2]) {
        if (tgt == "stan") {
          ctx$need_pow_prod <- TRUE
          return(list(code = sprintf("row_pow_prod(%s, %s)", exp_r$code, base_r$code),
                      shape = list(type = "real", dims = de[1])))
        } else {
          return(list(code = sprintf("pt.prod(pt.where(pt.eq(%s, 0.0), 1.0, (%s)[None, :] ** %s), axis=1)",
                                     exp_r$code, base_r$code, exp_r$code),
                      shape = list(type = "real", dims = de[1])))
        }
      }
      if (length(db) == 2L && length(de) == 2L && identical(db, de)) {
        if (tgt == "stan") {
          ctx$need_pow_prod_mat <- TRUE
          return(list(code = sprintf("mat_pow_prod(%s, %s)", base_r$code, exp_r$code),
                      shape = list(type = "real", dims = db[1])))
        } else {
          return(list(code = sprintf("pt.prod(pt.where(pt.eq(%s, 0.0), 1.0, %s ** %s), axis=1)",
                                     exp_r$code, base_r$code, exp_r$code),
                      shape = list(type = "real", dims = db[1])))
        }
      }
    }
    a <- j2p_expr(inner, ctx)
    code <- if (tgt == "stan") sprintf("prod(%s)", a$code) else sprintf("pt.prod(%s, axis=-1)", a$code)
    dims <- if (length(a$shape$dims) <= 1L) integer() else a$shape$dims[1]
    return(list(code = code, shape = list(type = "real", dims = dims)))
  }
  if (fn == "pow" && length(args) == 2L) {
    a <- j2p_expr(args[[1]], ctx)
    b <- j2p_expr(args[[2]], ctx)
    da <- a$shape$dims; db <- b$shape$dims
    dims <- if (length(da) > 0L) da else db
    code <- if (tgt == "stan") {
      if (length(da) > 0L || length(db) > 0L) sprintf("(%s .^ %s)", a$code, b$code) else sprintf("pow(%s, %s)", a$code, b$code)
    } else {
      sprintf("(%s ** %s)", a$code, b$code)
    }
    return(list(code = code, shape = list(type = "real", dims = dims)))
  }
  map <- if (tgt == "stan") j2p_fun_stan else j2p_fun_pymc
  if (fn %in% names(map)) {
    a <- lapply(args, j2p_expr, ctx = ctx)
    dims <- if (fn %in% c("sum", "mean")) integer() else a[[1]]$shape$dims
    return(list(code = sprintf("%s(%s)", map[[fn]], paste(vapply(a, `[[`, "", "code"), collapse = ", ")),
                shape = list(type = "real", dims = dims)))
  }
  j2p_stop("function `", fn, "()` is not supported yet")
}

j2p_index <- function(e, ctx, index_ctx = FALSE) {
  tgt <- ctx$target
  x <- j2p_expr(e[[2]], ctx)
  int_data <- tgt == "stan" && grepl("^to_vector\\(", x$code)
  if (int_data) x$code <- as.character(e[[2]])
  idx <- as.list(e)[-(1:2)]
  xd <- x$shape$dims
  if (tgt == "stan" && !index_ctx && length(xd) == 2L && isTRUE(x$shape$is_data) && x$shape$type == "int" && is.name(e[[2]])) {
    ctx$stan_real <- union(ctx$stan_real, as.character(e[[2]]))
  }
  if (length(idx) != length(xd)) j2p_stop("`", deparse1(e), "` has ", length(idx), " indices for ", length(xd), " dims")
  parts <- character(length(idx))
  out_dims <- integer()
  vec_axes <- integer()
  vec_len <- NA_integer_
  empty <- vapply(idx, \(z) is.symbol(z) && !nzchar(as.character(z)), logical(1))
  for (k in seq_along(idx)) {
    if (empty[k]) {
      parts[k] <- ":"
      out_dims <- c(out_dims, xd[k])
      next
    }
    ik <- idx[[k]]
    r <- j2p_expr(ik, ctx, index_ctx = TRUE)
    # 巢狀索引（dim_of[item]）的值是 1-based 的位置：PyMC 要再減 1
    if (tgt == "pymc" && is.call(ik)) {
      r$code <- if (identical(ik[[1]], as.name("["))) sprintf("(%s - 1)", r$code) else sprintf("(%s)", r$code)
    }
    parts[k] <- r$code
    if (length(r$shape$dims) == 1L) {
      vec_axes <- c(vec_axes, k)
      if (!is.na(vec_len) && vec_len != r$shape$dims) j2p_stop("index vectors differ in length in `", deparse1(e), "`")
      vec_len <- r$shape$dims
    }
  }
  if (length(vec_axes) > 0L) out_dims <- c(vec_len, out_dims)
  type <- x$shape$type
  # 兩個向量索引：DSL 是逐列配對（x[a[i], b[i]]）
  if (length(vec_axes) == 2L && length(idx) == 2L) {
    if (tgt == "stan") {
      ctx$need_gather2 <- TRUE
      return(list(code = sprintf("gather2(%s, %s, %s)", x$code, parts[1], parts[2]),
                  shape = list(type = "real", dims = vec_len)))
    }
    return(list(code = sprintf("%s[%s]", x$code, paste(parts, collapse = ", ")),
                shape = list(type = type, dims = vec_len)))
  }
  if (length(vec_axes) > 2L) j2p_stop("more than two index vectors in `", deparse1(e), "`")
  code <- sprintf("%s[%s]", x$code, paste(parts, collapse = ", "))
  # 整數資料被索引後拿去做運算（不是當索引）：Stan 要轉成 vector
  if (int_data && !index_ctx && length(out_dims) == 1L) code <- sprintf("to_vector(%s)", code)
  list(code = code, shape = list(type = type, dims = out_dims))
}

# ---- 4. 共用：建立符號表 ----
j2p_symbols <- function(stmts, data) {
  sym <- list()
  for (nm in names(data)) { sh <- j2p_data_shape(data[[nm]]); sh$is_data <- TRUE; sym[[nm]] <- sh }
  sym
}

j2p_param_shape <- function(s, data, sym) {
  d <- j2p_eval_dim(s$dim, data)
  if (s$dist == "lkj_corr") return(list(type = "real", dims = c(d, d)))
  if (s$dist %in% c("inv_wishart", "wishart")) {
    sg <- s$args$Sigma
    K <- NULL
    if (is.name(sg) && !is.null(sym[[as.character(sg)]])) {
      K <- sym[[as.character(sg)]]$dims[1]
    } else if (is.call(sg) && identical(sg[[1]], as.name("diag")) && length(sg) >= 2L) {
      K <- j2p_const(sg[[2]], data)
    }
    if (is.null(K) || is.na(K)) j2p_stop("cannot find the dimension K of ", s$dist, " `", s$name, "`")
    return(list(type = "real", dims = c(as.integer(K), as.integer(K))))
  }
  if (s$dist %in% c("ar1", "random_walk")) return(list(type = "real", dims = d))
  if (s$dist == "markov") return(list(type = "int", dims = d))
  if (s$dist == "dirichlet") {
    K <- NULL
    al <- s$args$alpha
    if (is.name(al) && !is.null(sym[[as.character(al)]])) {
      K <- sym[[as.character(al)]]$dims[1]
    } else if (is.call(al) && identical(al[[1]], as.name("rep")) && length(al) >= 3L) {
      K <- j2p_const(al[[3]], data)
    } else if (is.call(al) && identical(al[[1]], as.name("c"))) {
      K <- length(al) - 1L
    }
    if (is.null(K) || is.na(K)) j2p_stop("cannot find the dimension K of dirichlet `", s$name, "`")
    return(list(type = "real", dims = if (is.null(d)) as.integer(K) else c(d, as.integer(K))))
  }
  if (s$dist == "multi_normal") {
    K <- NULL
    for (a in c("mu", "sd")) if (is.null(K) && !is.null(s$args[[a]])) {
      v <- s$args[[a]]
      if (is.name(v) && !is.null(sym[[as.character(v)]])) {
        K <- sym[[as.character(v)]]$dims[1]
      } else if (is.call(v) && identical(v[[1]], as.name("c"))) {
        K <- length(v) - 1L
      } else if (is.call(v) && identical(v[[1]], as.name("rep")) && length(v) >= 3L) {
        K <- as.integer(j2p_const(v[[3]], data))
      }
    }
    if (is.null(K)) {
      for (a in c("cov", "corr")) if (is.null(K) && !is.null(s$args[[a]])) {
        v <- s$args[[a]]
        if (is.name(v) && !is.null(sym[[as.character(v)]])) K <- sym[[as.character(v)]]$dims[1]
      }
    }
    if (is.null(K)) j2p_stop("cannot find the dimension K of multi_normal `", s$name, "`")
    return(list(type = "real", dims = if (is.null(d)) as.integer(K) else c(d, as.integer(K))))
  }
  # 具名的軸（dim = c(item = J, k = K)）：兩軸一樣長時靠名稱對
  list(type = "real", dims = d %||% integer(), dnames = names(j2p_const(s$dim, data)))
}

# ---- 4b. 統一 fix() 與 tie() 映射規格（1D / 2D，兩者可單獨或疊用） ----
# 規則和 dsl_translate() 一樣：固定的元素沒有先驗；fix(as_data = TRUE) 的固定值是同一個先驗的觀測值。
# 沒有寫法的組合在這裡停
j2p_check_fix <- function(s) {
  if (is.null(s$fix) && is.null(s$tie)) return(invisible(NULL))
  if (!is.null(s$fix)) dsl_check_fix_dist(s)
  what <- if (is.null(s$fix)) "tie()" else "fix()"
  if (!is.null(s$ordered)) j2p_stop(what, " with ordered() on `", s$name, "` is not written in Stan or PyMC yet")
  if (!is.null(dsl_dist_table()[[s$dist]]$out)) {
    j2p_stop(what, " on `", s$name, " ~ ", s$dist, "()` is not written in Stan or PyMC yet")
  }
}

# 長度 len 的引數對到矩陣參數的哪一軸（規則同 dsl_broadcast_arg()）：只有一軸一樣長就是它，兩軸一樣長時要有軸名
j2p_axis_of <- function(e, len, sh, ctx, name) {
  hit <- which(sh$dims == len)
  if (length(hit) > 1L && !is.null(sh$dnames)) {
    ax <- unique(unlist(lapply(j2p_vars(e), \(v) if (identical(as.integer(ctx$sym[[v]]$dims), as.integer(len))) ctx$sym[[v]]$dnames)))
    hit <- which(sh$dnames %in% ax)
  }
  if (length(hit) != 1L) {
    j2p_stop("a prior argument or bound of `", name, "` has ", len, " values, and it is not clear to which axis of ",
      paste(sh$dims, collapse = " x "), " they belong")
  }
  hit
}

# 先驗的每個引數與界限（沒有寫的不動）經過 f
j2p_map_args <- function(s, f) {
  s$args <- lapply(s$args, \(e) if (is.null(e)) NULL else f(e))
  for (b in c("lower", "upper")) if (!is.null(s[[b]])) s[[b]] <- f(s[[b]])
  s
}

# 先驗的引數與界限只留 idx 的元素（idx：程式裡的索引向量名稱，每軸一個）。純量不動；一個元素、一列或一欄一個值的取子集
j2p_args_at <- function(s, ctx, sh, idx, has_tie) {
  dims <- as.integer(sh$dims)
  j2p_map_args(s, \(e) {
    r <- j2p_expr(e, ctx)
    d <- as.integer(r$shape$dims)
    if (length(d) == 0L) return(e)
    if (has_tie) j2p_stop("tie() on `", s$name, "` needs prior arguments and bounds with one value")
    code <- if (length(dims) == 2L && identical(d, dims)) {
      if (ctx$target == "stan") {
        ctx$need_gather2 <- TRUE
        sprintf("gather2(%s, %s, %s)", r$code, idx[1L], idx[2L])
      } else sprintf("(%s)[%s, %s]", r$code, idx[1L], idx[2L])
    } else if (length(dims) == 2L && length(d) == 1L) {
      sprintf("(%s)[%s]", r$code, idx[j2p_axis_of(e, d, sh, ctx, s$name)])
    } else if (length(dims) == 1L && identical(d, dims)) {
      sprintf("(%s)[%s]", r$code, idx)
    } else {
      j2p_stop("a prior argument or bound of `", s$name, "` has ", paste(d, collapse = " x "), " values, not one per element")
    }
    j2p_code(code, NA_integer_, j2p_vars(e))
  })
}

# 矩陣參數（沒有 fix()）：一列或一欄一個值的引數與界限寫成整個矩陣的形狀
j2p_matrix_args <- function(s, ctx, sh) {
  if (length(sh$dims) != 2L) return(s)
  j2p_map_args(s, \(e) {
    r <- j2p_expr(e, ctx)
    if (length(r$shape$dims) != 1L) return(e)
    ax <- j2p_axis_of(e, r$shape$dims, sh, ctx, s$name)
    code <- if (ctx$target == "stan") {
      if (ax == 1L) sprintf("rep_matrix(%s, %d)", r$code, sh$dims[2L]) else sprintf("rep_matrix((%s)', %d)", r$code, sh$dims[1L])
    } else if (ax == 1L) sprintf("(%s)[:, None]", r$code) else r$code
    j2p_code(code, sh$dims, j2p_vars(e))
  })
}

# ordered()：兩種語言都只寫「每列遞增」，而且沒有使用者的界限
j2p_check_ordered <- function(s, sh, data) {
  if (j2p_has_bounds(s)) j2p_stop("ordered() with `lower` or `upper` on `", s$name, "` is not written in Stan or PyMC yet")
  if (length(sh$dims) == 2L && !is.null(s$ordered$axis)) {
    ax <- j2p_const(s$ordered$axis, data)
    if (is.character(ax)) ax <- match(ax, sh$dnames)
    if (!isTRUE(ax == 2)) j2p_stop("ordered(axis = 1) on the matrix `", s$name, "` is not written in Stan or PyMC yet; transpose it")
  }
}

# 觀測敘述的 censor() 與 lower、upper 沒有寫法的地方
j2p_check_obs <- function(stmts, summed) {
  for (k in seq_along(stmts)) {
    s <- stmts[[k]]
    if (s$role != "obs") next
    if (j2p_has_bounds(s) && !is.null(s$censor)) {
      j2p_stop("`lower` or `upper` together with censor() on `", s$name, "` is not written in Stan or PyMC yet")
    }
    if (k %in% summed && (j2p_has_bounds(s) || !is.null(s$censor))) {
      j2p_stop("`", s$name, "` reads an enumerated variable; `lower`, `upper` and censor() are not written there yet")
    }
  }
}

j2p_fix_tie_spec <- function(s, sh, data) {
  nm <- s$name
  dims <- sh$dims
  scalar <- length(dims) == 0L
  if (scalar) dims <- 1L
  if (!(length(dims) %in% c(1L, 2L))) {
    j2p_stop("fix() / tie() on `", nm, "` only supports 1D or 2D parameters")
  }
  n_el <- as.integer(prod(dims))

  fix_vec <- rep(NA_real_, n_el)
  if (!is.null(s$fix)) {
    fraw <- eval(s$fix, envir = data, enclos = baseenv())
    if (!is.numeric(fraw) && !all(is.na(fraw))) j2p_stop("fix() mask for `", nm, "` must be numeric")
    if (!is.null(dim(fraw)) && !identical(as.integer(dim(fraw)), dims)) {
      j2p_stop("fix() mask dims mismatch for `", nm, "`")
    }
    if (length(fraw) == 1L) fraw <- rep(fraw, n_el)
    if (length(fraw) != n_el) j2p_stop("fix() mask length mismatch for `", nm, "`")
    fix_vec <- as.numeric(as.vector(fraw))
  }

  tie_vec <- rep(NA, n_el)
  if (!is.null(s$tie)) {
    traw <- eval(s$tie, envir = data, enclos = baseenv())
    if (!is.null(dim(traw)) && !identical(as.integer(dim(traw)), dims)) {
      j2p_stop("tie() map dims mismatch for `", nm, "`")
    }
    if (length(traw) == 1L) traw <- rep(traw, n_el)
    if (length(traw) != n_el) j2p_stop("tie() map length mismatch for `", nm, "`")
    tie_vec <- as.vector(traw)
  }

  is_fixed <- !is.na(fix_vec)
  if (!is.null(s$fix) && !is.null(s$tie) && any(is_fixed) && any(!is_fixed)) {
    fix_lbls <- unique(as.character(tie_vec[is_fixed & !is.na(tie_vec)]))
    free_lbls <- unique(as.character(tie_vec[!is_fixed & !is.na(tie_vec)]))
    clash <- intersect(fix_lbls, free_lbls)
    if (length(clash) > 0L) {
      j2p_stop("tie() label `", clash[1L], "` on `", nm, "` mixes fixed and free elements")
    }
  }

  free_map <- rep(0L, n_el)
  keys <- character()
  for (pos in seq_len(n_el)) {
    if (is_fixed[pos]) next
    lbl <- tie_vec[pos]
    key <- if (is.na(lbl)) paste0("F:", pos) else paste0("T:", as.character(lbl))
    m <- match(key, keys)
    if (is.na(m)) {
      keys <- c(keys, key)
      m <- length(keys)
    }
    free_map[pos] <- m
  }
  M <- as.integer(length(keys))
  fill_pos <- which(!is_fixed)
  n_fill <- as.integer(length(fill_pos))
  fix_val <- ifelse(is_fixed, fix_vec, 0.0)
  if (length(dims) == 2L) dim(fix_val) <- dims
  # as.array()：長度 1 的索引寫成 JSON 後仍是陣列
  src_idx <- as.array(as.integer(free_map[fill_pos]))

  out <- list(
    n_free = M, n_fill = n_fill, fix_val = fix_val,
    src_idx = src_idx, has_tie = !is.null(s$tie), scalar = scalar, dims = dims, dnames = sh$dnames,
    free_pos = fill_pos
  )
  if (isTRUE(s$as_data) && any(is_fixed) && !(s$dist %in% c("flat", "half_flat"))) {
    out$held_idx <- dsl_held_once(nm, fix_vec, tie_vec)
    out$held_val <- fix_vec[out$held_idx]
  }
  out
}

# ---- 5. 離散潛在變數（|> enumerate()：單一、多重笛卡兒積、以及 markov LTA/HMM） ----
j2p_enum_info <- function(stmts) {
  eidx <- which(vapply(stmts, \(s) !is.null(s$method) && identical(s$method$name, "enumerate"), logical(1)))
  if (length(eidx) == 0L) return(NULL)
  dists_e <- vapply(stmts[eidx], `[[`, "", "dist")
  if (any(dists_e == "markov")) {
    if (length(eidx) > 1L) {
      j2p_stop("combining markov() |> enumerate() with another enumerate() variable is not supported yet")
    }
    ei <- eidx[1L]
    es <- stmts[[ei]]
    z_nm <- es$name
    dep_vars <- z_nm
    det_idx <- integer()
    obs_idx <- integer()
    for (k in seq_along(stmts)) {
      if (k == ei) next
      s <- stmts[[k]]
      if (s$role == "determ") {
        if (any(all.vars(s$value) %in% dep_vars)) {
          det_idx <- c(det_idx, k)
          dep_vars <- union(dep_vars, s$name)
        }
      } else if (s$role == "obs") {
        av <- unique(c(unlist(lapply(s$args, all.vars)),
                       if (!is.null(s$mixture)) c(all.vars(s$mixture$weight), unlist(lapply(s$mixture$comps, all.vars)))))
        if (any(av %in% dep_vars)) obs_idx <- c(obs_idx, k)
      } else {
        av <- unique(unlist(lapply(s$args, all.vars)))
        if (any(av %in% dep_vars)) {
          j2p_stop("`", s$name, "` depends on markov latent `", z_nm, "`, which is not supported yet")
        }
      }
    }
    return(list(mode = "markov", enum_idx = eidx, enum_ss = stmts[eidx], enum_s = es,
                z_nms = z_nm, z_nm = z_nm, det_idx = det_idx, obs_idx = obs_idx))
  }

  z_nms <- vapply(stmts[eidx], `[[`, "", "name")
  dep_vars <- z_nms
  det_idx <- integer()
  obs_idx <- integer()
  for (k in seq_along(stmts)) {
    if (k %in% eidx) next
    s <- stmts[[k]]
    if (s$role == "determ") {
      if (any(all.vars(s$value) %in% dep_vars)) {
        det_idx <- c(det_idx, k)
        dep_vars <- union(dep_vars, s$name)
      }
    } else if (s$role == "obs") {
      av <- unique(c(unlist(lapply(s$args, all.vars)),
                     if (!is.null(s$mixture)) c(all.vars(s$mixture$weight), unlist(lapply(s$mixture$comps, all.vars)))))
      if (any(av %in% dep_vars)) obs_idx <- c(obs_idx, k)
    } else {
      av <- unique(unlist(lapply(s$args, all.vars)))
      if (any(av %in% dep_vars)) {
        j2p_stop("`", s$name, "` depends on enumerated latent, which is not supported yet")
      }
    }
  }
  list(mode = "grid", enum_idx = eidx, enum_ss = stmts[eidx], enum_s = stmts[[eidx[1L]]],
       z_nms = z_nms, z_nm = z_nms[1L], det_idx = det_idx, obs_idx = obs_idx)
}

# markov() AST 代換：z[u, t]（2D 面板 LTA）、z[t]（1D HMM）、或裸 z（1D HMM 且 N_obs == T）
j2p_markov_subst <- function(e, z_nm, c_sym, ut_env, is_panel) {
  if (is.name(e)) {
    if (identical(as.character(e), z_nm)) {
      if (is_panel) j2p_stop("2D markov `", z_nm, "` must be indexed as `", z_nm, "[unit, time]`")
      return(as.name(c_sym))
    }
    return(e)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && identical(as.character(e[[2]]), z_nm)) {
    if (is_panel) {
      if (length(e) != 4L) j2p_stop("2D markov `", z_nm, "` must be indexed as `", z_nm, "[unit, time]`")
      u <- e[[3]]; t <- e[[4]]
      if (is.null(ut_env$u_expr)) ut_env$u_expr <- u
      else if (!identical(deparse1(ut_env$u_expr), deparse1(u))) {
        j2p_stop("markov `", z_nm, "` indexed by multiple different units")
      }
      if (is.null(ut_env$t_expr)) ut_env$t_expr <- t
      else if (!identical(deparse1(ut_env$t_expr), deparse1(t))) {
        j2p_stop("markov `", z_nm, "` indexed by multiple different time variables")
      }
      return(as.name(c_sym))
    } else {
      if (length(e) != 3L) j2p_stop("1D markov `", z_nm, "` must be indexed as `", z_nm, "[time]`")
      t <- e[[3]]
      if (is.null(ut_env$t_expr)) ut_env$t_expr <- t
      else if (!identical(deparse1(ut_env$t_expr), deparse1(t))) {
        j2p_stop("markov `", z_nm, "` indexed by multiple different time variables")
      }
      return(as.name(c_sym))
    }
  }
  as.call(lapply(as.list(e), j2p_markov_subst, z_nm = z_nm, c_sym = c_sym, ut_env = ut_env, is_panel = is_panel))
}

# ---- 6. mixture() 成分表達式（lpdf_<d>(obs, ...) 與 + 組合）轉譯 ----
j2p_mix_comp <- function(e, ctx, stan_decls = NULL, N_nm = NULL, idx_i = "mix_i", tag = "c1") {
  tgt <- ctx$target
  if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3L) {
    a <- j2p_mix_comp(e[[2]], ctx, stan_decls, N_nm, idx_i, paste0(tag, "a"))
    b <- j2p_mix_comp(e[[3]], ctx, stan_decls, N_nm, idx_i, paste0(tag, "b"))
    return(sprintf("(%s + %s)", a, b))
  }
  if (!is.call(e) || !is.name(e[[1]])) {
    j2p_stop("unsupported mixture() component expression: `", deparse1(e), "`")
  }
  fn <- as.character(e[[1]])
  if (!startsWith(fn, "lpdf_")) j2p_stop("unexpected call `", fn, "` in mixture() component")
  d_nm <- sub("^lpdf_", "", fn)
  obs_e <- e[[2]]
  obs_nm <- as.character(obs_e)
  if (!is.null(ctx$data[[obs_nm]]) && anyNA(ctx$data[[obs_nm]])) {
    j2p_stop("mixture() observed variable `", obs_nm, "` contains NA; drop missing rows before exporting")
  }
  a_raw <- as.list(e)[-(1:2)]
  disc_d <- c("dbern", "dbern_logit", "dbern_probit", "dbin", "dpois", "dpois_log", "dnegbin")
  if (tgt == "stan") {
    if (d_nm %in% disc_d) ctx$stan_int <- union(ctx$stan_int, obs_nm)
    else ctx$stan_real <- union(ctx$stan_real, obs_nm)
    bind_s <- function(anm, expr_a) {
      r <- j2p_expr(expr_a, ctx)
      if (length(r$shape$dims) > 0L) {
        vn <- sprintf("mix_%s_%s_%s", tag, obs_nm, anm)
        stan_decls$lines <- c(stan_decls$lines, sprintf("  vector[%s] %s = %s;", N_nm, vn, r$code))
        sprintf("%s[%s]", vn, idx_i)
      } else {
        r$code
      }
    }
    yi <- sprintf("%s[%s]", obs_nm, idx_i)
    return(switch(d_nm,
      dnorm = sprintf("normal_lpdf(%s | %s, %s)", yi, bind_s("mu", a_raw$mean), bind_s("sd", a_raw$sd)),
      dlnorm = sprintf("lognormal_lpdf(%s | %s, %s)", yi, bind_s("ml", a_raw$meanlog), bind_s("sl", a_raw$sdlog)),
      dt = sprintf("student_t_lpdf(%s | %s, %s, %s)", yi, bind_s("df", a_raw$df), bind_s("mu", a_raw$mu), bind_s("sd", a_raw$sigma)),
      dexp = sprintf("exponential_lpdf(%s | %s)", yi, bind_s("rt", a_raw$rate)),
      dgamma = sprintf("gamma_lpdf(%s | %s, 1.0 / (%s))", yi, bind_s("sh", a_raw$shape), bind_s("sc", a_raw$scale)),
      dbeta = sprintf("beta_lpdf(%s | %s, %s)", yi, bind_s("s1", a_raw$shape1), bind_s("s2", a_raw$shape2)),
      dunif = sprintf("uniform_lpdf(%s | %s, %s)", yi, bind_s("lo", a_raw$min), bind_s("hi", a_raw$max)),
      dweib = sprintf("weibull_lpdf(%s | %s, %s)", yi, bind_s("sh", a_raw$shape), bind_s("sc", a_raw$scale)),
      dlogis = sprintf("logistic_lpdf(%s | %s, %s)", yi, bind_s("lc", a_raw$location), bind_s("sc", a_raw$scale)),
      dbern = sprintf("bernoulli_lpmf(%s | %s)", yi, bind_s("p", a_raw$prob)),
      dbern_logit = sprintf("bernoulli_logit_lpmf(%s | %s)", yi, bind_s("et", a_raw$eta)),
      dbern_probit = sprintf("bernoulli_lpmf(%s | Phi(%s))", yi, bind_s("et", a_raw$eta)),
      dbin = sprintf("binomial_lpmf(%s | %s, %s)", yi, sub("^to_vector\\((.*)\\)$", "\\1", j2p_expr(a_raw$size, ctx)$code), bind_s("p", a_raw$prob)),
      dpois = sprintf("poisson_lpmf(%s | %s)", yi, bind_s("lm", a_raw$lambda)),
      dpois_log = sprintf("poisson_log_lpmf(%s | %s)", yi, bind_s("ll", a_raw$log_lambda)),
      j2p_stop("Stan mixture(): component distribution `", d_nm, "` is not supported yet")
    ))
  } else {
    ep <- function(expr_a) j2p_expr(expr_a, ctx)$code
    oy <- sprintf("data_%s", obs_nm)
    dist_c <- switch(d_nm,
      dnorm = sprintf("pm.Normal.dist(mu=%s, sigma=%s)", ep(a_raw$mean), ep(a_raw$sd)),
      dlnorm = sprintf("pm.LogNormal.dist(mu=%s, sigma=%s)", ep(a_raw$meanlog), ep(a_raw$sdlog)),
      dt = sprintf("pm.StudentT.dist(nu=%s, mu=%s, sigma=%s)", ep(a_raw$df), ep(a_raw$mu), ep(a_raw$sigma)),
      dexp = sprintf("pm.Exponential.dist(lam=%s)", ep(a_raw$rate)),
      dgamma = sprintf("pm.Gamma.dist(alpha=%s, beta=1.0 / (%s))", ep(a_raw$shape), ep(a_raw$scale)),
      dbeta = sprintf("pm.Beta.dist(alpha=%s, beta=%s)", ep(a_raw$shape1), ep(a_raw$shape2)),
      dunif = sprintf("pm.Uniform.dist(lower=%s, upper=%s)", ep(a_raw$min), ep(a_raw$max)),
      dweib = sprintf("pm.Weibull.dist(alpha=%s, beta=%s)", ep(a_raw$shape), ep(a_raw$scale)),
      dlogis = sprintf("pm.Logistic.dist(mu=%s, s=%s)", ep(a_raw$location), ep(a_raw$scale)),
      dbern = sprintf("pm.Bernoulli.dist(p=%s)", ep(a_raw$prob)),
      dbern_logit = sprintf("pm.Bernoulli.dist(logit_p=%s)", ep(a_raw$eta)),
      dbern_probit = sprintf("pm.Bernoulli.dist(p=pm.math.invprobit(%s))", ep(a_raw$eta)),
      dbin = sprintf("pm.Binomial.dist(n=%s, p=%s)", ep(a_raw$size), ep(a_raw$prob)),
      dpois = sprintf("pm.Poisson.dist(mu=%s)", ep(a_raw$lambda)),
      dpois_log = sprintf("pm.Poisson.dist(mu=pm.math.exp(%s))", ep(a_raw$log_lambda)),
      j2p_stop("PyMC mixture(): component distribution `", d_nm, "` is not supported yet")
    )
    return(sprintf("pm.logp(%s, %s)", dist_c, oy))
  }
}

# 把運算式裡的 z[u]、z[u, ] 或 z 代換為狀態符號 c_sym 或狀態列 state_row_sym，並記錄單位索引 u
j2p_enum_subst <- function(e, z_nm, c_sym, state_row_sym, unit_env) {
  if (is.name(e)) {
    if (identical(as.character(e), z_nm)) return(as.name(c_sym))
    return(e)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && identical(as.character(e[[2]]), z_nm)) {
    if (length(e) == 3L) {
      u <- e[[3]]
      if (is.null(unit_env$unit_expr)) {
        unit_env$unit_expr <- u
      } else if (!identical(deparse1(unit_env$unit_expr), deparse1(u))) {
        j2p_stop("enumerated variable `", z_nm, "` is indexed by multiple different units: `",
                 deparse1(unit_env$unit_expr), "` vs `", deparse1(u), "`")
      }
      return(as.name(c_sym))
    }
    if (length(e) == 4L && is.symbol(e[[4]]) && !nzchar(as.character(e[[4]]))) {
      u <- e[[3]]
      if (is.null(unit_env$unit_expr)) {
        unit_env$unit_expr <- u
      } else if (!identical(deparse1(unit_env$unit_expr), deparse1(u))) {
        j2p_stop("enumerated variable `", z_nm, "` is indexed by multiple different units: `",
                 deparse1(unit_env$unit_expr), "` vs `", deparse1(u), "`")
      }
      return(state_row_sym)
    }
    j2p_stop("unsupported indexing on enumerated variable `", z_nm, "`: `", deparse1(e), "`")
  }
  as.call(lapply(as.list(e), j2p_enum_subst, z_nm = z_nm, c_sym = c_sym,
                 state_row_sym = state_row_sym, unit_env = unit_env))
}

# 判斷 categorical(logit = ...) 的形式：共享向量 [C] 或外積 k01 * lin_vec ([N_u, C])
j2p_enum_cat_info <- function(es, sym, data) {
  if (!is.null(es$args$p)) {
    pr <- es$args$p
    if (is.name(pr) && !is.null(sym[[as.character(pr)]])) {
      C <- as.integer(sym[[as.character(pr)]]$dims[1])
      return(list(kind = "p", C = C, unit_varying = FALSE, expr = pr))
    }
    j2p_stop("enumerate(categorical(p = ...)) expects a named probability vector")
  }
  lg <- es$args$logit
  if (is.null(lg)) j2p_stop("enumerate(categorical()) needs p = or logit =")
  # 常見外積：k * expr 或 expr * k（一邊長度 C，一邊純量或長度 N_u）
  N_u <- j2p_eval_dim(es$dim, data)[1]
  if (is.call(lg) && identical(lg[[1]], as.name("*")) && length(lg) == 3L) {
    a <- lg[[2]]; b <- lg[[3]]
    da <- if (is.name(a) && !is.null(sym[[as.character(a)]])) sym[[as.character(a)]]$dims else NULL
    db <- if (is.name(b) && !is.null(sym[[as.character(b)]])) sym[[as.character(b)]]$dims else NULL
    av_b <- all.vars(b); av_a <- all.vars(a)
    b_is_u <- any(vapply(av_b, \(v) !is.null(sym[[v]]) && identical(sym[[v]]$dims, N_u), logical(1)))
    a_is_u <- any(vapply(av_a, \(v) !is.null(sym[[v]]) && identical(sym[[v]]$dims, N_u), logical(1)))
    if (length(da) == 1L && da[1] != N_u) {
      return(list(kind = "logit_outer", C = as.integer(da[1]), unit_varying = b_is_u, k_expr = a, lin_expr = b))
    }
    if (length(db) == 1L && db[1] != N_u) {
      return(list(kind = "logit_outer", C = as.integer(db[1]), unit_varying = a_is_u, k_expr = b, lin_expr = a))
    }
  }
  j2p_stop("unsupported categorical(logit = ...) shape in enumerate(): `", deparse1(lg), "`")
}

# 這條敘述的潛在變數要不要非中心化：有積分管線、常態分配、尺度引數裡有參數
j2p_noncenter <- function(s, sym, noncentered) {
  # 有界限的不行：mu + s * z 會越過界限
  if (!isTRUE(noncentered) || is.null(s$method) || j2p_has_bounds(s)) return(FALSE)
  if (s$dist == "multi_normal") {
    if (!is.null(s$args$sd) && !is.null(s$args$corr)) return(TRUE)
    cv <- all.vars(s$args$cov %||% quote(1))
    return(any(vapply(cv, \(v) !isTRUE(sym[[v]]$is_data), logical(1))))
  }
  if (s$dist != "normal") return(FALSE)
  sv <- all.vars(s$args$sigma %||% quote(1))
  any(vapply(sv, \(v) !isTRUE(sym[[v]]$is_data), logical(1)))
}
