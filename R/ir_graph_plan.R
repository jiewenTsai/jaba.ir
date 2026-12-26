# 宣告級別靜態計算圖計畫 ir_graph_plan() 與符號表達式特徵（零 jitter_values 數值猜測、百萬列 O(#decls)）
# 一次服務 jaba、jaba.torch、jaba 三個前端。

# ---- 1. 符號 AST 化簡與決定性節點展開（不改寫原始 ir$decls） ----

ir_ast_simplify <- function(e) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_ast_simplify(e[[i]])
  }
  fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  is_num <- \(x, val) is.numeric(x) && length(x) == 1L && isTRUE(x == val)
  if (fn == "(" && (!is.call(e[[2L]]) || is.numeric(e[[2L]]) || is.name(e[[2L]]))) return(e[[2L]])
  if (length(e) == 2L && fn == "+") return(e[[2L]])
  if (length(e) == 2L && fn == "-" && is.numeric(e[[2L]])) return(-e[[2L]])
  if (length(e) == 3L) {
    a <- e[[2L]]
    b <- e[[3L]]
    if (fn == "+") {
      if (is_num(a, 0)) return(b)
      if (is_num(b, 0)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a + b)
    } else if (fn == "-") {
      if (is_num(b, 0)) return(a)
      if (is_num(a, 0)) return(ir_ast_simplify(call("-", b)))
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a - b)
    } else if (fn == "*") {
      if (is_num(a, 0) || is_num(b, 0)) return(0)
      if (is_num(a, 1)) return(b)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a * b)
    } else if (fn == "/") {
      if (is_num(a, 0)) return(0)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L && b != 0) return(a / b)
    } else if (fn %in% c("^", "pow")) {
      if (is_num(b, 0)) return(1)
      if (is_num(b, 1)) return(a)
      if (is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L) return(a^b)
    }
  }
  e
}

# 跳過呼叫開頭 e[[1]] 的安全符號代換（避免名為 c / exp 的變數把函數名稱換壞）
ir_subst_symbols <- function(e, map) {
  if (is.name(e)) {
    nm <- as.character(e)
    if (nm %in% names(map)) return(map[[nm]])
    return(e)
  }
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_subst_symbols(e[[i]], map)
  }
  e
}

# 建立單一模板決定性宣告的展開表（分段遞迴定義如 mu[1] <- 0; mu[t] <- rho * mu[t-1] 自動標記為不可單一代入）
ir_determ_templates <- function(ir) {
  det_ks <- which(vapply(ir$decls, \(d) identical(d$type, "determ"), logical(1)))
  if (length(det_ks) == 0L) return(list(templates = list(), piecewise = character()))
  tgs <- vapply(ir$decls[det_ks], `[[`, character(1), "target")
  counts <- table(tgs)
  templates <- list()
  piecewise <- character()
  # 按 ir$order 的拓撲順序建立，讓下游決定性節點自動展開上游決定性節點
  ord_det <- intersect(ir$order, det_ks)
  for (k in ord_det) {
    d <- ir$decls[[k]]
    v <- d$target
    if (counts[[v]] > 1L || v %in% all.vars(d$rhs)) {
      piecewise <- union(piecewise, v)
      next
    }
    lhs <- d$lhs
    rhs_exp <- ir_expand_determ_ast(d$rhs, templates)
    if (is.name(lhs)) {
      templates[[v]] <- list(arity = 0L, params = character(), body = rhs_exp, decl = k)
    } else if (is.call(lhs) && identical(lhs[[1L]], as.name("["))) {
      idx_args <- as.list(lhs)[-(1:2)]
      ok_params <- all(vapply(idx_args, is.name, logical(1)))
      pnames <- if (ok_params) vapply(idx_args, as.character, character(1)) else character()
      if (!ok_params || anyDuplicated(pnames)) {
        piecewise <- union(piecewise, v)
        next
      }
      templates[[v]] <- list(arity = length(pnames), params = pnames, body = rhs_exp, decl = k)
    } else {
      piecewise <- union(piecewise, v)
    }
  }
  list(templates = templates, piecewise = piecewise)
}

ir_expand_determ_ast <- function(e, templates) {
  if (length(templates) == 0L) return(e)
  if (is.name(e)) {
    nm <- as.character(e)
    tp <- templates[[nm]]
    if (!is.null(tp) && tp$arity == 0L) return(call("(", tp$body))
    return(e)
  }
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_expand_determ_ast(e[[i]], templates)
  }
  if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
    nm <- as.character(e[[2L]])
    tp <- templates[[nm]]
    idx_args <- as.list(e)[-(1:2)]
    if (!is.null(tp) && tp$arity == length(idx_args) && !any(vapply(idx_args, \(a) identical(a, quote(expr = )), logical(1)))) {
      sub_map <- stats::setNames(idx_args, tp$params)
      return(call("(", ir_subst_symbols(tp$body, sub_map)))
    }
  }
  e
}

# 將式子中的決定性節點與常數範圍展開為純隨機變數／資料 AST
ir_inline_expr <- function(ir, expr, templates = ir_determ_templates(ir)$templates, expand_ranges = TRUE) {
  out <- ir_expand_determ_ast(expr, templates)
  if (expand_ranges) {
    env <- list2env(ir$inputs %||% list(), parent = baseenv())
    out <- ir_expand_ranges(out, env)
  }
  ir_ast_simplify(out)
}

# ---- 2. 符號表達式特徵（仿射、精確度／變異數尺度、NRM Z0/Z1 依賴、常數先驗、Rasch 斜率 1） ----

# 分析 expr 對變數 var 是否為仿射線性：expr = c0 + Σ_m coef_m * ref_m
# - ok = TRUE 且 length(terms) == 0：完全不依賴 var
# - ok = TRUE 且 length(terms) == 1：單一元素仿射 c0 + c1 * var[idx]
# - ok = TRUE 且 length(terms) > 1：多元素線性組合（例如多維 theta[i, 1], theta[i, 2] 或 theta[p] - theta[q]）
ir_linear_form <- function(expr, var, env = NULL) {
  if (!is.null(env)) expr <- ir_expand_ranges(expr, env)
  fail <- list(ok = FALSE, degree = NA_integer_, single_elem = FALSE, c0 = NULL, c1 = NULL, ref = NULL, terms = list())
  merge_terms <- function(ta, tb, op) {
    out <- ta
    for (k in names(tb)) {
      cb <- if (op == "-") call("-", tb[[k]]$coef) else tb[[k]]$coef
      if (k %in% names(out)) {
        out[[k]]$coef <- ir_ast_simplify(call("+", out[[k]]$coef, cb))
      } else {
        out[[k]] <- list(ref = tb[[k]]$ref, coef = ir_ast_simplify(cb))
      }
    }
    Filter(\(x) !(is.numeric(x$coef) && length(x$coef) == 1L && x$coef == 0), out)
  }
  scale_terms <- function(tm, factor_ast, div = FALSE) {
    if (is.numeric(factor_ast) && length(factor_ast) == 1L && !div && factor_ast == 0) return(list())
    lapply(tm, \(x) list(
      ref = x$ref,
      coef = ir_ast_simplify(if (div) call("/", x$coef, factor_ast) else call("*", factor_ast, x$coef))
    ))
  }
  rec <- function(e) {
    if (!var %in% all.vars(e)) return(list(ok = TRUE, c0 = e, terms = list()))
    if (is.name(e)) {
      return(list(ok = TRUE, c0 = 0, terms = stats::setNames(list(list(ref = e, coef = 1)), as.character(e))))
    }
    if (!is.call(e)) return(fail)
    if (identical(e[[1L]], as.name("["))) {
      base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
      idx_args <- as.list(e)[-(1:2)]
      has_var_in_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (var %in% all.vars(a)), logical(1)))
      if (has_var_in_idx) return(fail)
      if (base_v == var) {
        # 切片如 v[i, 1:K] 一次讀多個元素，不能視為單一純量項
        has_slice <- any(vapply(idx_args, \(a) identical(a, quote(expr = )) || (is.call(a) && identical(a[[1L]], as.name(":"))), logical(1)))
        if (has_slice) return(fail)
        key <- paste(deparse(e, width.cutoff = 500L), collapse = "")
        return(list(ok = TRUE, c0 = 0, terms = stats::setNames(list(list(ref = e, coef = 1)), key)))
      }
      return(fail)
    }
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn == "(" || (fn == "+" && length(e) == 2L)) return(rec(e[[2L]]))
    if (fn == "-" && length(e) == 2L) {
      r <- rec(e[[2L]])
      if (!r$ok) return(fail)
      return(list(ok = TRUE, c0 = ir_ast_simplify(call("-", r$c0)), terms = merge_terms(list(), r$terms, "-")))
    }
    if (fn %in% c("+", "-") && length(e) == 3L) {
      ra <- rec(e[[2L]])
      rb <- rec(e[[3L]])
      if (!ra$ok || !rb$ok) return(fail)
      return(list(ok = TRUE, c0 = ir_ast_simplify(call(fn, ra$c0, rb$c0)), terms = merge_terms(ra$terms, rb$terms, fn)))
    }
    if (fn == "*" && length(e) == 3L) {
      a_free <- !(var %in% all.vars(e[[2L]]))
      b_free <- !(var %in% all.vars(e[[3L]]))
      if (a_free) {
        rb <- rec(e[[3L]])
        if (!rb$ok) return(fail)
        return(list(ok = TRUE, c0 = ir_ast_simplify(call("*", e[[2L]], rb$c0)), terms = scale_terms(rb$terms, e[[2L]])))
      }
      if (b_free) {
        ra <- rec(e[[2L]])
        if (!ra$ok) return(fail)
        return(list(ok = TRUE, c0 = ir_ast_simplify(call("*", ra$c0, e[[3L]])), terms = scale_terms(ra$terms, e[[3L]])))
      }
      return(fail)
    }
    if (fn == "/" && length(e) == 3L) {
      if (var %in% all.vars(e[[3L]])) return(fail)
      ra <- rec(e[[2L]])
      if (!ra$ok) return(fail)
      return(list(ok = TRUE, c0 = ir_ast_simplify(call("/", ra$c0, e[[3L]])), terms = scale_terms(ra$terms, e[[3L]], div = TRUE)))
    }
    if (fn %in% c("^", "pow") && length(e) == 3L) {
      if (is.numeric(e[[3L]]) && length(e[[3L]]) == 1L) {
        if (e[[3L]] == 0) return(list(ok = TRUE, c0 = 1, terms = list()))
        if (e[[3L]] == 1) return(rec(e[[2L]]))
      }
      return(fail)
    }
    if (fn == "ifelse" && length(e) == 4L && !(var %in% all.vars(e[[2L]]))) {
      ra <- rec(e[[3L]])
      rb <- rec(e[[4L]])
      if (!ra$ok || !rb$ok) return(fail)
      keys <- union(names(ra$terms), names(rb$terms))
      tm <- stats::setNames(lapply(keys, \(k) {
        ca <- if (k %in% names(ra$terms)) ra$terms[[k]]$coef else 0
        cb <- if (k %in% names(rb$terms)) rb$terms[[k]]$coef else 0
        rf <- if (k %in% names(ra$terms)) ra$terms[[k]]$ref else rb$terms[[k]]$ref
        list(ref = rf, coef = ir_ast_simplify(call("ifelse", e[[2L]], ca, cb)))
      }), keys)
      return(list(ok = TRUE, c0 = ir_ast_simplify(call("ifelse", e[[2L]], ra$c0, rb$c0)), terms = tm))
    }
    fail
  }
  res <- rec(expr)
  if (!res$ok) return(fail)
  nt <- length(res$terms)
  list(
    ok = TRUE,
    degree = if (nt == 0L) 0L else 1L,
    single_elem = nt <= 1L,
    c0 = ir_ast_simplify(res$c0),
    c1 = if (nt == 0L) 0 else if (nt == 1L) res$terms[[1L]]$coef else NULL,
    ref = if (nt == 1L) res$terms[[1L]]$ref else NULL,
    terms = res$terms
  )
}

# 分析常態標準差式子 scale_expr 對變數 var 的冪次關係：
# - kind = "precision"（sd = c / sqrt(var[idx])，即 sd^-2 = c^-2 * var[idx]，Gamma 共軛）
# - kind = "variance" （sd = c * sqrt(var[idx])，即 sd^2  = c^2  * var[idx]，Inv-Gamma 共軛）
ir_scale_trait <- function(scale_expr, var) {
  fail <- list(ok = FALSE, kind = "nonlinear", sd_power = NA_real_, ref = NULL, coef = NULL)
  rec <- function(e) {
    if (!var %in% all.vars(e)) return(list(ok = TRUE, power = 0, ref = NULL, ref_key = NULL, coef = e))
    if (is.name(e)) {
      return(list(ok = TRUE, power = 1, ref = e, ref_key = as.character(e), coef = 1))
    }
    if (!is.call(e)) return(NULL)
    if (identical(e[[1L]], as.name("["))) {
      base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
      idx_args <- as.list(e)[-(1:2)]
      has_var_in_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (var %in% all.vars(a)), logical(1)))
      has_slice <- any(vapply(idx_args, \(a) identical(a, quote(expr = )) || (is.call(a) && identical(a[[1L]], as.name(":"))), logical(1)))
      if (base_v != var || has_var_in_idx || has_slice) return(NULL)
      return(list(ok = TRUE, power = 1, ref = e, ref_key = paste(deparse(e, width.cutoff = 500L), collapse = ""), coef = 1))
    }
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn == "(" || (fn == "+" && length(e) == 2L)) return(rec(e[[2L]]))
    if (fn == "sqrt" && length(e) == 2L) {
      r <- rec(e[[2L]])
      if (is.null(r)) return(NULL)
      return(list(ok = TRUE, power = r$power / 2, ref = r$ref, ref_key = r$ref_key,
        coef = ir_ast_simplify(if (identical(r$coef, 1)) 1 else call("sqrt", r$coef))))
    }
    if (fn %in% c("*", "/") && length(e) == 3L) {
      ra <- rec(e[[2L]])
      rb <- rec(e[[3L]])
      if (is.null(ra) || is.null(rb)) return(NULL)
      if (!is.null(ra$ref_key) && !is.null(rb$ref_key) && ra$ref_key != rb$ref_key) return(NULL)
      sgn <- if (fn == "*") 1 else -1
      return(list(
        ok = TRUE,
        power = ra$power + sgn * rb$power,
        ref = ra$ref %||% rb$ref,
        ref_key = ra$ref_key %||% rb$ref_key,
        coef = ir_ast_simplify(call(fn, ra$coef, rb$coef))
      ))
    }
    if (fn %in% c("^", "pow") && length(e) == 3L && is.numeric(e[[3L]]) && length(e[[3L]]) == 1L) {
      ra <- rec(e[[2L]])
      if (is.null(ra)) return(NULL)
      p <- as.numeric(e[[3L]])
      return(list(ok = TRUE, power = ra$power * p, ref = if (p == 0) NULL else ra$ref,
        ref_key = if (p == 0) NULL else ra$ref_key, coef = ir_ast_simplify(call("^", ra$coef, p))))
    }
    NULL
  }
  r <- rec(scale_expr)
  if (is.null(r)) return(fail)
  if (abs(r$power - (-0.5)) < 1e-12) {
    return(list(ok = TRUE, kind = "precision", sd_power = -2, ref = r$ref, coef = r$coef))
  }
  if (abs(r$power - 0.5) < 1e-12) {
    return(list(ok = TRUE, kind = "variance", sd_power = 2, ref = r$ref, coef = r$coef))
  }
  if (abs(r$power) < 1e-12) {
    return(list(ok = TRUE, kind = "constant", sd_power = 0, ref = NULL, coef = r$coef))
  }
  list(ok = FALSE, kind = if (abs(r$power - 1) < 1e-12) "sd" else "nonlinear", sd_power = r$power, ref = r$ref, coef = r$coef)
}

# NRM dcatlogit(z = Z0 + Z1 * theta) 的靜態參數依賴拆解（即使斜率初值為 0 也能 100% 認出斜率變數）
ir_cat_deps <- function(ir, k, latent_var, est_vars = ir_unknown_vars(ir), templates = ir_determ_templates(ir)$templates) {
  d <- ir$decls[[k]]
  if (!identical(d$dist, "dcatlogit") || isTRUE(d$truncated)) return(NULL)
  z_raw <- ir_dist_args(d)$z
  z <- ir_inline_expr(ir, z_raw, templates = templates, expand_ranges = FALSE)
  # 把向量式 z = sl[item, 1:K] * theta[person] + ic[item, 1:K] 或 c(...) 對 latent_var 拆成 Z0 與 Z1
  split_vec <- function(e) {
    if (!latent_var %in% all.vars(e)) return(list(ok = TRUE, z0 = list(e), z1 = list(), refs = character()))
    if (is.name(e) && as.character(e) == latent_var) {
      return(list(ok = TRUE, z0 = list(), z1 = list(1), refs = latent_var))
    }
    if (!is.call(e)) return(list(ok = FALSE))
    if (identical(e[[1L]], as.name("["))) {
      base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
      idx_args <- as.list(e)[-(1:2)]
      has_lat_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (latent_var %in% all.vars(a)), logical(1)))
      has_slice <- any(vapply(idx_args, \(a) identical(a, quote(expr = )) || (is.call(a) && identical(a[[1L]], as.name(":"))), logical(1)))
      if (base_v == latent_var && !has_lat_idx && !has_slice) {
        return(list(ok = TRUE, z0 = list(), z1 = list(1), refs = paste(deparse(e, width.cutoff = 500L), collapse = "")))
      }
      return(list(ok = FALSE))
    }
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (fn == "(" || (fn == "+" && length(e) == 2L)) return(split_vec(e[[2L]]))
    if (fn == "-" && length(e) == 2L) {
      r <- split_vec(e[[2L]])
      if (!r$ok) return(r)
      return(list(ok = TRUE, z0 = lapply(r$z0, \(x) call("-", x)), z1 = lapply(r$z1, \(x) call("-", x)), refs = r$refs))
    }
    if (fn %in% c("+", "-", "c") && (fn == "c" || length(e) == 3L)) {
      parts <- lapply(as.list(e)[-1L], split_vec)
      if (!all(vapply(parts, `[[`, logical(1), "ok"))) return(list(ok = FALSE))
      refs <- unique(unlist(lapply(parts, `[[`, "refs")))
      if (length(refs) > 1L) return(list(ok = FALSE))
      return(list(
        ok = TRUE,
        z0 = unlist(lapply(parts, `[[`, "z0"), recursive = FALSE),
        z1 = unlist(lapply(parts, `[[`, "z1"), recursive = FALSE),
        refs = refs
      ))
    }
    if (fn == "*" && length(e) == 3L) {
      a_free <- !(latent_var %in% all.vars(e[[2L]]))
      b_free <- !(latent_var %in% all.vars(e[[3L]]))
      if (a_free) {
        rb <- split_vec(e[[3L]])
        if (!rb$ok) return(rb)
        return(list(ok = TRUE, z0 = lapply(rb$z0, \(x) call("*", e[[2L]], x)),
          z1 = lapply(rb$z1, \(x) call("*", e[[2L]], x)), refs = rb$refs))
      }
      if (b_free) {
        ra <- split_vec(e[[2L]])
        if (!ra$ok) return(ra)
        return(list(ok = TRUE, z0 = lapply(ra$z0, \(x) call("*", x, e[[3L]])),
          z1 = lapply(ra$z1, \(x) call("*", x, e[[3L]])), refs = ra$refs))
      }
      return(list(ok = FALSE))
    }
    if (fn == "/" && length(e) == 3L && !(latent_var %in% all.vars(e[[3L]]))) {
      ra <- split_vec(e[[2L]])
      if (!ra$ok) return(ra)
      return(list(ok = TRUE, z0 = lapply(ra$z0, \(x) call("/", x, e[[3L]])),
        z1 = lapply(ra$z1, \(x) call("/", x, e[[3L]])), refs = ra$refs))
    }
    list(ok = FALSE)
  }
  sp <- split_vec(z)
  if (!sp$ok) return(NULL)
  vars_z0 <- setdiff(unique(unlist(lapply(sp$z0, all.vars))), c(d$index_names, latent_var))
  vars_z1 <- setdiff(unique(unlist(lapply(sp$z1, all.vars))), c(d$index_names, latent_var))
  all_used <- setdiff(all.vars(z), c(d$index_names, latent_var))
  non_est <- setdiff(all_used, est_vars)
  list(
    affine = TRUE,
    z0 = union(non_est, intersect(vars_z0, est_vars)),
    z1 = union(non_est, intersect(vars_z1, est_vars)),
    est_z0 = intersect(vars_z0, est_vars),
    est_z1 = intersect(vars_z1, est_vars)
  )
}

# 檢查先驗宣告 k（dnorm 或 dmnorm）的參數是否為與估計參數及個體皆無關的常數
ir_prior_constant <- function(ir, k, est_vars = ir_unknown_vars(ir), templates = ir_determ_templates(ir)$templates) {
  d <- ir$decls[[k]]
  if (!identical(d$type, "stoch") || !d$dist %in% c("dnorm", "dmnorm") || isTRUE(d$truncated)) return(FALSE)
  da <- lapply(ir_dist_args(d), \(e) ir_inline_expr(ir, e, templates = templates, expand_ranges = FALSE))
  used_vars <- unique(unlist(lapply(da, all.vars)))
  if (any(used_vars %in% est_vars)) return(FALSE)
  # 若根本沒用到迴圈索引變數，所有列的值必定相同
  if (!any(used_vars %in% d$index_names)) return(TRUE)
  # 若用到迴圈索引（例如常數陣列查找），在 ir$inputs 上實際確認是否所有列相等
  env <- list2env(ir$inputs %||% list(), parent = ir_fun_env())
  g_env <- c(as.list(as.data.frame(d$grid)), list(`[` = ir_elementwise_bracket))
  for (e in da) {
    val <- tryCatch(eval(e, g_env, env), error = function(err) NULL)
    if (is.null(val)) return(FALSE)
    if (is.matrix(val)) {
      if (nrow(unique(val)) > 1L) return(FALSE)
    } else if (length(unique(as.numeric(val))) > 1L) {
      return(FALSE)
    }
  }
  TRUE
}

# Rasch / CML 靜態判定：宣告 k 是否為斜率恆等於 1 的 Rasch 家族（初值 a = 1 的 2PL 在符號層即被擋下）
ir_rasch_trait <- function(ir, k, latent_var, any_slope = FALSE, est_vars = ir_unknown_vars(ir),
                           templates = ir_determ_templates(ir)$templates) {
  d <- ir$decls[[k]]
  if (!identical(d$type, "stoch") || isTRUE(d$truncated)) return(list(ok = FALSE, reason = "not untruncated stochastic"))
  a <- lapply(ir_dist_args(d), \(e) ir_inline_expr(ir, e, templates = templates))
  if (identical(d$dist, "dpcm")) {
    pred <- a$eta
    cut <- a$cut
    if (!any_slope && !is.null(a$disc) && !(is.numeric(a$disc) && all(a$disc == 1))) {
      return(list(ok = FALSE, reason = "non-unit disc"))
    }
    if (!is.null(cut) && (latent_var %in% all.vars(cut))) return(list(ok = FALSE, reason = "cut reads latent"))
    if (!is.null(a$disc) && (latent_var %in% all.vars(a$disc))) return(list(ok = FALSE, reason = "disc reads latent"))
  } else if (identical(d$dist, "dbern") && is.call(a$prob) &&
             is.name(a$prob[[1L]]) && as.character(a$prob[[1L]]) %in% c("ilogit", "inv_logit", "plogis", "expit")) {
    pred <- a$prob[[2L]]
    cut <- NULL
  } else {
    return(list(ok = FALSE, reason = "unsupported distribution"))
  }
  lf <- ir_linear_form(pred, latent_var)
  if (!lf$ok || !lf$single_elem || lf$degree != 1L) return(list(ok = FALSE, reason = "not single-element affine"))
  unit_slope <- is.numeric(lf$c1) && length(lf$c1) == 1L && isTRUE(abs(lf$c1 - 1) < 1e-12)
  if (!any_slope && !unit_slope) return(list(ok = FALSE, reason = "slope is not identically 1"))
  list(ok = TRUE, pred = pred, cut = cut, c0 = lf$c0, c1 = lf$c1, ref = lf$ref)
}

# ---- 3. Bifactor 與巢套消去樹靜態識別 ----

ir_detect_bifactor <- function(ir, latent_pair, est_vars = ir_unknown_vars(ir),
                               templates = ir_determ_templates(ir)$templates) {
  if (length(latent_pair) != 2L) return(NULL)
  n_el <- vapply(latent_pair, \(v) prod(ir$vars[[v]]$dims), numeric(1))
  if (n_el[1L] == n_el[2L]) return(NULL)
  gen <- latent_pair[which.min(n_el)]
  spec <- latent_pair[which.max(n_el)]
  # 先驗皆為無截斷常數常態
  for (v in c(gen, spec)) {
    rows_v <- ir_var_rows(ir, v)
    ks_v <- unique(ir$row_decl[rows_v[ir$row_stoch[rows_v]]])
    if (length(ks_v) != 1L || !ir_prior_constant(ir, ks_v, est_vars, templates)) return(NULL)
  }
  # 找出讀到 spec 與 gen 的隨機宣告（透過決定性節點展開後）
  stoch_ks <- which(vapply(ir$decls, \(d) identical(d$type, "stoch") && !d$target %in% c(gen, spec), logical(1)))
  person <- rep(NA_integer_, n_el[which.max(n_el)])
  used_ks <- integer()
  for (k in stoch_ks) {
    d <- ir$decls[[k]]
    da <- lapply(ir_dist_args(d), \(e) ir_inline_expr(ir, e, templates = templates, expand_ranges = FALSE))
    vs <- unique(unlist(lapply(da, all.vars)))
    has_s <- spec %in% vs
    has_g <- gen %in% vs
    if (has_s != has_g) return(NULL)
    if (!has_s) next
    if (d$dist == "dmnorm") return(NULL)
    es <- ir_decl_single_elem_map(ir, k, spec, da)
    eg <- ir_decl_single_elem_map(ir, k, gen, da)
    if (is.null(es) || is.null(eg) || anyNA(es) || anyNA(eg)) return(NULL)
    pairs <- unique(cbind(es, eg))
    if (anyDuplicated(pairs[, 1L])) return(NULL)
    old <- person[pairs[, 1L]]
    if (any(!is.na(old) & old != pairs[, 2L])) return(NULL)
    person[pairs[, 1L]] <- pairs[, 2L]
    used_ks <- c(used_ks, k)
  }
  if (length(used_ks) == 0L || anyNA(person)) return(NULL)
  list(kind = "bifactor", gen = gen, spec = spec, person = as.integer(person),
    n_person = as.integer(min(n_el)), n_units = length(person), decls = used_ks)
}

# 從展開後的引數 AST 求宣告 k 每一列讀到的變數 v 單一元素編號（若動態或多元素則回 NULL）
ir_decl_single_elem_map <- function(ir, k, v, expanded_args = NULL) {
  d <- ir$decls[[k]]
  dims <- ir$vars[[v]]$dims
  # 快路徑：直接在 d$refs[-1] 找且無決定性中介
  direct_refs <- Filter(\(r) identical(r$var, v), d$refs[-1L])
  if (is.null(expanded_args) && length(direct_refs) > 0L) {
    els <- lapply(direct_refs, \(r) ir_ref_elems(r, dims, d$n_rows))
    row_all <- unlist(lapply(els, `[[`, "row"), use.names = FALSE)
    el_all <- unlist(lapply(els, `[[`, "elem"), use.names = FALSE)
    key <- as.numeric(row_all) * (prod(dims) + 1) + el_all
    keep <- !duplicated(key)
    row_u <- row_all[keep]
    el_u <- el_all[keep]
    if (anyDuplicated(row_u)) return(NULL)
    out <- rep(NA_integer_, d$n_rows)
    out[row_u] <- el_u
    return(out)
  }
  args <- expanded_args %||% ir_dist_args(d)
  refs_ast <- Filter(\(r) is.call(r) && identical(r[[1L]], as.name("[")) && is.name(r[[2L]]) && as.character(r[[2L]]) == v,
    unlist(lapply(args, ir_index_refs), recursive = FALSE))
  bare_hit <- v %in% setdiff(ir_bare_names(args), c(d$index_names, if (length(refs_ast) > 0L) v else character()))
  if (bare_hit) {
    if (prod(dims) != 1L) return(NULL)
    return(rep(1L, d$n_rows))
  }
  if (length(refs_ast) == 0L) return(NULL)
  defined_targets <- unique(vapply(ir$decls, `[[`, character(1), "target"))
  static_names <- c(d$index_names, setdiff(names(ir$inputs %||% list()), defined_targets))
  env <- list2env(ir$inputs %||% list(), parent = baseenv())
  grid_env <- c(as.list(as.data.frame(d$grid)), list(`[` = ir_elementwise_bracket))
  refs <- lapply(refs_ast, ir_ref, grid_env = grid_env, env = env, static_names = static_names, n_rows = d$n_rows)
  if (any(vapply(refs, \(r) any(vapply(r$axes, is.null, logical(1))), logical(1)))) return(NULL)
  els <- lapply(refs, \(r) ir_ref_elems(r, dims, d$n_rows))
  row_all <- unlist(lapply(els, `[[`, "row"), use.names = FALSE)
  el_all <- unlist(lapply(els, `[[`, "elem"), use.names = FALSE)
  key <- as.numeric(row_all) * (prod(dims) + 1) + el_all
  keep <- !duplicated(key)
  row_u <- row_all[keep]
  el_u <- el_all[keep]
  if (anyDuplicated(row_u)) return(NULL)
  out <- rep(NA_integer_, d$n_rows)
  out[row_u] <- el_u
  out
}

# ---- 4. 靜態稀疏型樣 ir_sparsity_pattern() ----

# 計算變數級別（或區塊／元素級別）靜態共現鄰接矩陣（供 lumos::colour_make 與 jaba::marginal_pattern 共用）
ir_sparsity_pattern <- function(ir, vars = NULL, active_decls = NULL) {
  if (is.null(vars)) vars <- ir_unknown_vars(ir)
  p <- length(vars)
  A <- diag(p) > 0
  dimnames(A) <- list(vars, vars)
  if (p <= 1L) return(A)
  dt <- ir_determ_templates(ir)
  # 每個宣告（展開決定性節點後）讀到與定義的所有變數
  stoch_ks <- which(vapply(ir$decls, \(d) identical(d$type, "stoch"), logical(1)))
  if (!is.null(active_decls)) stoch_ks <- intersect(stoch_ks, active_decls)
  # 對分段決定性節點用宣告級有向邊補齊傳遞閉包
  decl_vars <- vector("list", length(ir$decls))
  def_by_var <- split(seq_along(ir$decls), vapply(ir$decls, `[[`, character(1), "target"))
  for (k in ir$order) {
    d <- ir$decls[[k]]
    rhs_list <- if (identical(d$type, "stoch")) as.list(d$rhs)[-1L] else list(d$rhs)
    exp_list <- lapply(rhs_list, \(e) ir_inline_expr(ir, e, templates = dt$templates, expand_ranges = FALSE))
    vs <- setdiff(unique(c(d$target, unlist(lapply(exp_list, all.vars)))), d$index_names)
    for (pw in intersect(vs, dt$piecewise)) {
      for (kd in def_by_var[[pw]]) vs <- union(vs, decl_vars[[kd]])
    }
    decl_vars[[k]] <- vs
  }
  for (k in stoch_ks) {
    hit <- intersect(decl_vars[[k]], vars)
    if (length(hit) >= 2L) A[hit, hit] <- TRUE
  }
  A
}

# 找出在運算式中真正當數值使用的變數（排除只出現在 [...] 下標位置裡的純索引資料，如 theta[person[i]] 的 person）
ir_value_vars <- function(e, in_sub = FALSE) {
  if (is.list(e)) return(unique(unlist(lapply(e, ir_value_vars, in_sub = in_sub))))
  if (is.name(e)) {
    nm <- as.character(e)
    return(if (!in_sub && nzchar(nm)) nm else character())
  }
  if (!is.call(e)) return(character())
  if (identical(e[[1L]], as.name("["))) {
    return(unique(c(
      ir_value_vars(e[[2L]], in_sub = in_sub),
      unlist(lapply(as.list(e)[-(1:2)], ir_value_vars, in_sub = TRUE))
    )))
  }
  unique(unlist(lapply(as.list(e)[-1L], ir_value_vars, in_sub = in_sub)))
}

# ---- 5. 統一計算圖計畫入口 ir_graph_plan() ----

ir_graph_plan <- function(ir, rules = list(), fix = list(), ordered = list(), prior = c("map", "ml")) {
  prior <- match.arg(prior)
  est_vars <- ir_unknown_vars(ir)
  data_vars <- names(ir$vars)[vapply(ir$vars, `[[`, logical(1), "data")]
  dt <- ir_determ_templates(ir)
  def_by_var <- split(seq_along(ir$decls), vapply(ir$decls, `[[`, character(1), "target"))

  # 1. 宣告級傳遞閉包（O(#decls)，同時追蹤純資料共變數，不呼叫百萬列 ir_adjacency）
  n_decl <- length(ir$decls)
  decl_info <- vector("list", n_decl)
  for (k in ir$order) {
    d <- ir$decls[[k]]
    rhs_list <- if (identical(d$type, "stoch")) {
      a <- as.list(d$rhs)[-1L]
      a[!startsWith(names(a) %||% character(), ".")]
    } else {
      list(value = d$rhs)
    }
    exp_args <- lapply(rhs_list, \(e) ir_inline_expr(ir, e, templates = dt$templates, expand_ranges = FALSE))
    raw_vars <- setdiff(unique(unlist(lapply(rhs_list, all.vars))), d$index_names)
    trans_vars <- setdiff(unique(unlist(lapply(exp_args, all.vars))), d$index_names)
    val_vars <- setdiff(ir_value_vars(exp_args), d$index_names)
    for (pw in intersect(trans_vars, dt$piecewise)) {
      for (kd in def_by_var[[pw]]) {
        trans_vars <- union(trans_vars, decl_info[[kd]]$trans_vars)
        if (pw %in% val_vars) val_vars <- union(val_vars, decl_info[[kd]]$data_covariates)
      }
    }
    # 區分「當陣列下標用的索引資料（如 person[i]、item[i]）」與「進入運算式的數值共變數資料（如 X[i]、time[i]）」
    top_data <- intersect(trans_vars, setdiff(data_vars, d$target))
    data_covariates <- intersect(top_data, val_vars)
    decl_info[[k]] <- list(
      id = k,
      type = d$type,
      kind = d$kind,
      target = d$target,
      dist = d$dist,
      truncated = isTRUE(d$truncated),
      n_rows = d$n_rows,
      direct_vars = raw_vars,
      trans_vars = trans_vars,
      est_reads = intersect(trans_vars, est_vars),
      data_reads = top_data,
      data_covariates = data_covariates,
      has_dynamic_index = any(vapply(d$refs[-1L], \(r) any(vapply(r$axes, is.null, logical(1))), logical(1)))
    )
  }

  # 2. 逐變數規則表與潛在分桶
  norm_rules <- stats::setNames(vector("list", length(est_vars)), est_vars)
  for (v in est_vars) {
    r <- rules[[v]]
    norm_rules[[v]] <- if (is.null(r)) {
      list(rule = "default")
    } else if (is.character(r)) {
      list(rule = r[1L])
    } else {
      r
    }
  }
  rule_of <- vapply(norm_rules, `[[`, character(1), "rule")
  quad_vars <- est_vars[rule_of %in% c("quadrature", "grid", "sr")]
  enum_vars <- est_vars[rule_of %in% c("enumerate", "sum", "marginalize")]
  lap_vars <- est_vars[rule_of %in% c("laplace", "random")]
  vi_vars <- est_vars[rule_of == "vi"]
  psi_vi_vars <- if (!is.null(ir$layer$vars$random)) intersect(vi_vars, ir$layer$vars$random) else character()
  unit_vi_vars <- setdiff(vi_vars, psi_vi_vars)
  psi_vars <- unique(c(lap_vars, psi_vi_vars))
  unit_latents <- unique(c(quad_vars, enum_vars, unit_vi_vars))
  outer_params <- setdiff(est_vars, c(unit_latents, psi_vars))

  # 3. 每個宣告的作用域（outer / psi / unit）與在 prior = "map" / "ml" 下的啟用集合
  stoch_ks <- which(vapply(ir$decls, \(d) identical(d$type, "stoch"), logical(1)))
  decl_scope <- rep("determ", n_decl)
  for (k in stoch_ks) {
    involved <- union(intersect(ir$decls[[k]]$target, est_vars), decl_info[[k]]$est_reads)
    decl_scope[k] <- if (any(involved %in% unit_latents)) {
      "unit"
    } else if (any(involved %in% psi_vars)) {
      "psi"
    } else {
      "outer"
    }
  }
  unit_decls <- stoch_ks[decl_scope[stoch_ks] == "unit"]
  other_stoch <- setdiff(stoch_ks, unit_decls)
  active_map <- stoch_ks
  active_ml <- union(
    unit_decls,
    other_stoch[!vapply(ir$decls[other_stoch], \(d) d$target %in% outer_params, logical(1))]
  )
  active_decls <- if (prior == "map") sort(active_map) else sort(active_ml)

  # 4. 逐變數約束雙射與讀者清單
  ord_list <- if (is.character(ordered)) stats::setNames(lapply(ordered, \(x) list(axis = NULL)), ordered) else ordered
  transforms <- stats::setNames(lapply(est_vars, \(v) {
    ir_var_transform(ir, v, fix = fix[[v]], ordered = ord_list[[v]], est_vars = est_vars)
  }), est_vars)
  var_readers <- stats::setNames(lapply(est_vars, \(v) {
    which(vapply(stoch_ks, \(k) v %in% decl_info[[k]]$est_reads && ir$decls[[k]]$target != v, logical(1)))
  }), est_vars)
  for (v in est_vars) var_readers[[v]] <- stoch_ks[var_readers[[v]]]

  # 5. 單位潛在變數消去樹（none / independent_1d / mvnormal / discrete_1d / discrete_joint / markov / bifactor / bifactor_multi / nested_tree / product / connected）
  elim_tree <- ir_build_elim_tree(ir, quad_vars, enum_vars, unit_vi_vars, est_vars, dt$templates, psi_vars = psi_vars)

  # 引擎照著計算的只有這幾種；其餘（nested_tree 等）只是描述
  elim_tree$used <- elim_tree$kind %in% c("bifactor", "bifactor_multi")

  # 6. 外層參數的靜態變數級稀疏型樣
  nz_pattern <- ir_sparsity_pattern(ir, vars = outer_params, active_decls = active_decls)

  # 7. 共用子表達式（CSE）靜態偵測表
  # 只是偵測，沒有引擎照它計算：分析失敗不能擋住擬合
  cse <- tryCatch(ir_cse(ir, templates = dt$templates, decl_scope = decl_scope), error = \(e) list())

  structure(list(
    # 畫圖用的小表（宣告順序、每個變數的維度）。不夾帶整份 IR：jaba 會把 IR 瘦身，夾帶會讓瘦身失效
    decl_order = ir$order,
    var_dims = lapply(ir$vars, `[[`, "dims"),
    n_held = lengths(ir$held),
    est_vars = est_vars,
    data_vars = data_vars,
    rules = norm_rules,
    buckets = list(
      outer = outer_params,
      laplace = lap_vars,
      quadrature = quad_vars,
      enumerate = enum_vars,
      vi = vi_vars,
      psi = psi_vars,
      unit_latents = unit_latents
    ),
    decls = decl_info,
    decl_scope = decl_scope,
    active_decls = active_decls,
    active_decls_map = sort(active_map),
    active_decls_ml = sort(active_ml),
    var_readers = var_readers,
    transforms = transforms,
    determ = dt,
    elim_tree = elim_tree,
    nz_pattern = nz_pattern,
    cse = cse
  ), class = "jaba_ir_graph_plan")
}

# ---- 6. 靜態共用子表達式消除（CSE）偵測 ir_cse() ----

# 每個子式一個整數編號（由下往上，相同的式子同一個編號），不拿整段文字當鍵：長式子的文字可以超過 R 的名稱長度上限。
# 同樣的文字在不同的格點上是不同的量（exp(a[p[i]]) 的 i 走 1:3 或 1:5），所以命中還要格點相同
ir_cse <- function(ir, templates = ir_determ_templates(ir)$templates, decl_scope = NULL, min_size = 3L, min_count = 2L,
                   max_nodes = 5000L) {
  ids <- new.env(parent = emptyenv())
  n_id <- 0L
  id_of <- function(parts) {
    key <- paste(parts, collapse = " ")
    if (nchar(key) > 1000L) {
      # 引數很多的呼叫：兩兩合併成短的鍵
      half <- length(parts) %/% 2L
      if (half >= 1L) return(id_of(c("+cat", id_of(parts[seq_len(half)]), id_of(parts[-seq_len(half)]))))
    }
    old <- ids[[key]]
    if (!is.null(old)) return(old)
    n_id <<- n_id + 1L
    ids[[key]] <- n_id
    n_id
  }
  grids <- list()
  grid_id <- function(d, e) {
    used <- intersect(d$index_names, all.vars(e))
    if (length(used) == 0L) return(0L)
    g <- unname(d$grid[, used, drop = FALSE])
    for (j in seq_along(grids)) if (identical(grids[[j]]$names, used) && identical(grids[[j]]$grid, g)) return(j)
    grids[[length(grids) + 1L]] <<- list(names = used, grid = g)
    length(grids)
  }
  hits <- list()
  visit <- function(e, k, record = TRUE) {
    if (is.name(e)) return(list(id = id_of(c("v", as.character(e))), size = 1L))
    if (!is.call(e)) return(list(id = id_of(c("c", substr(paste(deparse(e), collapse = ""), 1L, 900L))), size = 1L))
    fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else paste(deparse(e[[1L]]), collapse = "")
    if (fn == "(") return(visit(e[[2L]], k, record))
    inner <- record && !fn %in% c("[", "c", ":")
    kids <- lapply(as.list(e)[-1L], \(a) if (identical(a, quote(expr = ))) list(id = 0L, size = 0L) else visit(a, k, inner))
    kid_id <- vapply(kids, `[[`, integer(1), "id")
    # 交換律：a + b 與 b + a 同一個編號
    if (fn %in% c("+", "*") && length(kid_id) == 2L) kid_id <- sort(kid_id)
    id <- id_of(c("f", fn, names(e), kid_id))
    size <- if (fn == "[") 1L else 1L + sum(vapply(kids, `[[`, integer(1), "size"))
    if (inner && size >= min_size && length(all.vars(e)) > 0L) {
      key <- paste(id, grid_id(ir$decls[[k]], e))
      rec <- hits[[key]]
      hits[[key]] <<- if (is.null(rec)) {
        list(key = key, expr = e, size = size, count = 1L, decls = k, vars = all.vars(e))
      } else {
        rec$count <- rec$count + 1L
        rec$decls <- unique(c(rec$decls, k))
        rec
      }
    }
    list(id = id, size = size)
  }
  for (k in ir$order) {
    d <- ir$decls[[k]]
    rhs_list <- if (identical(d$type, "stoch")) {
      a <- as.list(d$rhs)[-1L]
      a[!startsWith(names(a) %||% character(), ".")]
    } else {
      list(d$rhs)
    }
    for (e in rhs_list) {
      full <- ir_expand_determ_ast(e, templates)
      # 展開後太長的式子不找（一層層代入時長度可以倍增）
      if (length(all.names(full)) > max_nodes) next
      visit(ir_ast_simplify(full), k)
    }
  }
  out <- lapply(unname(Filter(\(rec) rec$count >= min_count, hits)), \(rec) {
    rec$scope <- if (!is.null(decl_scope)) unique(decl_scope[rec$decls]) else character()
    rec$text <- paste(deparse(rec$expr, width.cutoff = 500L), collapse = "")
    rec
  })
  if (length(out) > 1L) {
    ord <- order(-vapply(out, `[[`, integer(1), "count"), -vapply(out, `[[`, integer(1), "size"))
    out <- out[ord]
  }
  out
}

# ---- 7. 多層巢狀樹與多特定因素雙因子消去樹偵測 ----

ir_detect_bifactor_multi <- function(ir, cont_lat, est_vars, templates) {
  if (length(cont_lat) < 3L) return(NULL)
  n_el <- vapply(cont_lat, \(v) prod(ir$vars[[v]]$dims), numeric(1))
  # 尋找唯一最小（一般因素 g）與多個較大或同大特定因素 s_1, ..., s_M
  g_idx <- which.min(n_el)
  gen <- cont_lat[g_idx]
  specs <- setdiff(cont_lat, gen)
  # 先驗皆為常數常態
  for (v in cont_lat) {
    rows_v <- ir_var_rows(ir, v)
    ks_v <- unique(ir$row_decl[rows_v[ir$row_stoch[rows_v]]])
    if (length(ks_v) != 1L || !ir_prior_constant(ir, ks_v, est_vars, templates)) return(NULL)
  }
  stoch_ks <- which(vapply(ir$decls, \(d) identical(d$type, "stoch") && !d$target %in% cont_lat, logical(1)))
  leaves <- list()
  for (sp in specs) {
    n_sp <- prod(ir$vars[[sp]]$dims)
    person <- rep(NA_integer_, n_sp)
    used_ks <- integer()
    for (k in stoch_ks) {
      d <- ir$decls[[k]]
      da <- lapply(ir_dist_args(d), \(e) ir_inline_expr(ir, e, templates = templates, expand_ranges = FALSE))
      vs <- unique(unlist(lapply(da, all.vars)))
      if (!(sp %in% vs)) next
      # 不得與其他特定因素在同一宣告耦合
      if (any(setdiff(specs, sp) %in% vs) || !(gen %in% vs) || identical(d$dist, "dmnorm")) return(NULL)
      es <- ir_decl_single_elem_map(ir, k, sp, da)
      eg <- ir_decl_single_elem_map(ir, k, gen, da)
      if (is.null(es) || is.null(eg) || anyNA(es) || anyNA(eg)) return(NULL)
      pairs <- unique(cbind(es, eg))
      if (anyDuplicated(pairs[, 1L])) return(NULL)
      old <- person[pairs[, 1L]]
      if (any(!is.na(old) & old != pairs[, 2L])) return(NULL)
      person[pairs[, 1L]] <- pairs[, 2L]
      used_ks <- c(used_ks, k)
    }
    if (length(used_ks) == 0L || anyNA(person)) return(NULL)
    leaves[[sp]] <- list(spec = sp, person = as.integer(person), n_units = as.integer(n_sp), decls = used_ks)
  }
  list(kind = "bifactor_multi", gen = gen, specs = specs, n_person = as.integer(n_el[g_idx]),
    leaves = leaves, vars = c(gen, specs), has_discrete = FALSE, cont_vars = c(gen, specs), disc_vars = character())
}

# 隨機宣告的引數（含截斷界），決定性節點代入後
ir_inlined_args <- function(ir, k, templates) {
  a <- as.list(ir$decls[[k]]$rhs)[-1L]
  lapply(a[!startsWith(names(a) %||% character(), ".")], \(e) ir_inline_expr(ir, e, templates = templates, expand_ranges = FALSE))
}

# 宣告 k 每一列讀到變數 v 的哪個元素："none" 沒讀、"single" 每列最多一個（map）、"multi" 有的列讀好幾個或不能事先知道、
# "hidden" 經過沒代入的決定性節點（分段定義的）讀到
ir_scope_of <- function(ir, k, v, templates, args = ir_inlined_args(ir, k, templates)) {
  vars <- unique(unlist(lapply(args, all.vars)))
  left <- setdiff(vars, ir$decls[[k]]$index_names)
  seen <- character()
  targets <- vapply(ir$decls, `[[`, character(1), "target")
  while (length(left) > 0L) {
    seen <- c(seen, left)
    ks <- which(targets %in% left & vapply(ir$decls, \(d) d$type == "determ", logical(1)))
    left <- setdiff(unique(unlist(lapply(ks, \(j) all.vars(ir$decls[[j]]$rhs)))), seen)
    if (v %in% left) return(list(how = "hidden"))
  }
  if (!v %in% vars) return(list(how = "none"))
  map <- ir_decl_single_elem_map(ir, k, v, args)
  if (is.null(map)) list(how = "multi") else list(how = "single", map = map)
}

# 潛在變數的連通塊（和 ir_unit_labels() 相同），向量化：回傳每個元素的塊編號
ir_latent_blocks <- function(ir, vars) {
  n <- ir_n_rows(ir)
  seed <- logical(n)
  seed[ir_latent_rows(ir, vars[1L])] <- TRUE
  for (v in vars[-1L]) seed[ir_latent_rows(ir, v)] <- TRUE
  f <- ir$edges$from
  t <- ir$edges$to
  pass <- seed
  repeat {
    new <- t[pass[f]]
    new <- new[!ir$row_stoch[new] & !pass[new]]
    if (length(new) == 0L) break
    pass[new] <- TRUE
  }
  keep <- pass[f]
  f <- f[keep]
  t <- t[keep]
  p <- seq_len(n)
  repeat {
    rf <- p[f]
    rt <- p[t]
    open <- rf != rt
    if (!any(open)) break
    p[pmax(rf, rt)[open]] <- pmin(rf, rt)[open]
    while (any(p[p] != p)) p <- p[p]
  }
  p[seed]
}

# 變數 v 的元素兩兩不相連（一個單位一個元素）。先在宣告層看：沒有任何一列讀到兩個不同的元素；看不出來時才算連通塊
ir_is_separate <- function(ir, v, templates) {
  if (prod(ir$vars[[v]]$dims) == 1) return(TRUE)
  targets <- vapply(ir$decls, `[[`, character(1), "target")
  how <- vapply(which(vapply(ir$decls, \(d) d$type == "stoch", logical(1))), \(k) {
    h <- ir_scope_of(ir, k, v, templates)$how
    # v 自己的先驗讀到 v：相鄰的元素相連
    if (targets[k] == v && h == "single") "multi" else h
  }, character(1))
  if (any(how == "multi")) return(FALSE)
  if (!any(how == "hidden")) return(TRUE)
  !anyDuplicated(ir_latent_blocks(ir, v))
}

# 每一列讀到的潛在元素都在同一條由根到葉的路上（巢狀樹的條件；只看先驗不夠，交叉的兩個分支會被概似接起來）
ir_rows_on_path <- function(ir, ks, lat, templates, parent_of, parent_map, depth) {
  for (k in ks) {
    args <- ir_inlined_args(ir, k, templates)
    sc <- lapply(stats::setNames(lat, lat), \(v) ir_scope_of(ir, k, v, templates, args))
    how <- vapply(sc, `[[`, character(1), "how")
    if (any(how %in% c("multi", "hidden"))) return(FALSE)
    on <- names(how)[how == "single"]
    if (length(on) < 2L) next
    on <- on[order(depth[on], decreasing = TRUE)]
    cur <- on[1L]
    el <- sc[[cur]]$map
    for (a in on[-1L]) {
      while (cur != a) {
        if (is.na(parent_of[[cur]])) return(FALSE)
        el <- parent_map[[cur]][el]
        cur <- parent_of[[cur]]
      }
      if (any(el != sc[[a]]$map, na.rm = TRUE)) return(FALSE)
      el <- ifelse(is.na(el), sc[[a]]$map, el)
    }
  }
  TRUE
}

# 幾個潛在變數在同一個單位裡一起積分（product）：連通塊至少和元素最少的那個變數一樣多。
# 比它少表示單位之間接起來了（交叉的隨機效果）
ir_same_units <- function(ir, lat) {
  n_el <- min(vapply(lat, \(v) prod(ir$vars[[v]]$dims), numeric(1)))
  n_el == 1 || length(unique(ir_latent_blocks(ir, lat))) >= n_el
}

ir_detect_nested_tree <- function(ir, all_lat, templates) {
  if (length(all_lat) < 2L) return(NULL)
  # 檢查每個潛在變數的先驗是否直接讀到單一上層潛在變數（構成樹狀階層 school -> class -> student）
  parent_of <- stats::setNames(rep(NA_character_, length(all_lat)), all_lat)
  parent_map <- list()
  prior_ks <- integer()
  for (v in all_lat) {
    rows_v <- ir_var_rows(ir, v)
    ks_v <- unique(ir$row_decl[rows_v[ir$row_stoch[rows_v]]])
    if (length(ks_v) != 1L) return(NULL)
    prior_ks <- c(prior_ks, ks_v)
    d <- ir$decls[[ks_v]]
    da <- ir_inlined_args(ir, ks_v, templates)
    ps <- intersect(unique(unlist(lapply(da, all.vars))), all_lat)
    if (length(ps) > 1L || v %in% ps) return(NULL)
    if (length(ps) == 1L) {
      p <- ps[1L]
      ev <- ir_decl_single_elem_map(ir, ks_v, p, da)
      if (is.null(ev) || anyNA(ev)) return(NULL)
      parent_of[[v]] <- p
      # 依元素排：v 的第 e 個元素的上層元素
      at <- ir_ref_elems(d$refs[[1L]], ir$vars[[v]]$dims, d$n_rows)
      pm <- rep(NA_integer_, prod(ir$vars[[v]]$dims))
      pm[at$elem] <- as.integer(ev)[at$row]
      parent_map[[v]] <- pm
    }
  }
  roots <- names(parent_of)[is.na(parent_of)]
  if (length(roots) != 1L || all(is.na(parent_of))) return(NULL)
  # 算每個節點深度（root = 1, child = 2, ...），同時擋環
  depth <- stats::setNames(rep(NA_integer_, length(all_lat)), all_lat)
  depth[[roots[1L]]] <- 1L
  for (step in seq_along(all_lat)) {
    changed <- FALSE
    for (v in all_lat) {
      if (is.na(depth[[v]]) && !is.na(parent_of[[v]]) && !is.na(depth[[parent_of[[v]]]])) {
        depth[[v]] <- depth[[parent_of[[v]]]] + 1L
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  if (anyNA(depth)) return(NULL)
  if (!ir_rows_on_path(ir, setdiff(which(vapply(ir$decls, \(d) d$type == "stoch", logical(1))), prior_ks), all_lat, templates,
    parent_of, parent_map, depth)) return(NULL)
  n_levels <- max(depth)
  # 由下而上消去順序（葉節點優先，最後消去根節點）
  ord <- names(sort(depth, decreasing = TRUE))
  edges <- data.frame(
    child = names(parent_of)[!is.na(parent_of)],
    parent = unname(parent_of[!is.na(parent_of)]),
    stringsAsFactors = FALSE
  )
  list(
    kind = "nested_tree",
    root = roots[1L],
    n_levels = as.integer(n_levels),
    n_units = as.integer(prod(ir$vars[[roots[1L]]]$dims)),
    depth = depth,
    order = ord,
    edges = edges,
    parent_map = parent_map,
    vars = ord
  )
}

ir_build_elim_tree <- function(ir, quad_vars, enum_vars, vi_vars, est_vars, templates, psi_vars = character()) {
  cont_lat <- unique(c(quad_vars, vi_vars))
  all_lat <- unique(c(cont_lat, enum_vars))
  all_hier <- unique(c(all_lat, psi_vars))
  if (length(all_lat) == 0L && length(psi_vars) < 2L) {
    return(list(kind = "none", vars = character(), has_discrete = FALSE, cont_vars = character(), disc_vars = character()))
  }
  # 多層巢狀連續潛在階層（含 2 層與 3+ 層，例如 school -> class -> student；排除混合離散 enumerate 以免覆蓋 HO-DINA product）
  if (length(all_hier) >= 2L && length(enum_vars) == 0L) {
    nt <- ir_detect_nested_tree(ir, all_hier, templates)
    if (!is.null(nt)) {
      nt$has_discrete <- FALSE
      nt$cont_vars <- nt$vars
      nt$disc_vars <- character()
      return(nt)
    }
  }
  if (length(all_lat) == 0L) {
    return(list(kind = "none", vars = character(), has_discrete = FALSE, cont_vars = character(), disc_vars = character()))
  }
  def_ks <- lapply(stats::setNames(all_lat, all_lat), \(v) {
    rows <- ir_var_rows(ir, v)
    unique(ir$row_decl[rows[ir$row_stoch[rows]]])
  })
  if (length(cont_lat) == 2L && length(enum_vars) == 0L) {
    bf <- ir_detect_bifactor(ir, cont_lat, est_vars, templates)
    if (!is.null(bf)) {
      bf$vars <- c(bf$gen, bf$spec)
      bf$has_discrete <- FALSE
      bf$cont_vars <- bf$vars
      bf$disc_vars <- character()
      return(bf)
    }
  }
  if (length(cont_lat) >= 3L && length(enum_vars) == 0L) {
    bfm <- ir_detect_bifactor_multi(ir, cont_lat, est_vars, templates)
    if (!is.null(bfm)) return(bfm)
  }
  if (length(all_lat) == 1L && length(enum_vars) == 1L) {
    v <- enum_vars[1L]
    ks <- def_ks[[v]]
    if (length(ks) > 1L || (length(ks) == 1L && v %in% all.vars(ir$decls[[ks]]$rhs))) {
      return(list(kind = "markov", vars = v, has_discrete = TRUE, cont_vars = character(), disc_vars = v))
    }
    dims_v <- ir$vars[[v]]$dims
    if (length(dims_v) >= 2L && identical(ir$decls[[ks]]$dist, "dbern")) {
      return(list(kind = "discrete_joint", vars = v, n_units = dims_v[1L], n_attr = dims_v[2L],
        has_discrete = TRUE, cont_vars = character(), disc_vars = v))
    }
    return(list(kind = if (ir_is_separate(ir, v, templates)) "discrete_1d" else "connected", vars = v, n_units = prod(dims_v),
      has_discrete = TRUE, cont_vars = character(), disc_vars = v))
  }
  if (length(all_lat) == 1L && length(cont_lat) == 1L) {
    v <- cont_lat[1L]
    ks <- def_ks[[v]]
    d <- ir$decls[[ks[1L]]]
    const_pr <- length(ks) == 1L && ir_prior_constant(ir, ks[1L], est_vars, templates)
    if (identical(d$dist, "dmnorm")) {
      dims_v <- ir$vars[[v]]$dims
      return(list(kind = "mvnormal", vars = v, n_units = d$n_rows, dim = if (length(dims_v) >= 2L) dims_v[2L] else length(ir$values[[v]]) / d$n_rows,
        prior_constant = const_pr, has_discrete = FALSE, cont_vars = v, disc_vars = character()))
    }
    # 單位由連通塊決定：有一列讀到兩個元素（成對比較、時間序列）時不是一個元素一個單位
    return(list(kind = if (ir_is_separate(ir, v, templates)) "independent_1d" else "connected", vars = v, n_units = prod(ir$vars[[v]]$dims), dim = 1L,
      prior_constant = const_pr, has_discrete = FALSE, cont_vars = v, disc_vars = character()))
  }
  list(
    kind = if (length(enum_vars) == 0L && !ir_same_units(ir, all_lat)) "connected" else "product",
    vars = all_lat,
    has_discrete = length(enum_vars) > 0L,
    cont_vars = cont_lat,
    disc_vars = enum_vars
  )
}

# 印出計畫：引擎會用的和只是偵測到的分開寫
#' @export
print.jaba_ir_graph_plan <- function(x, ...) {
  names_of <- function(v) if (length(v) > 0L) paste(v, collapse = ", ") else "none"
  tree <- x$elim_tree
  cat(sprintf("jaba graph plan: %d statements, %d unknown variables\n", length(x$decls), length(x$est_vars)))
  cat("Engines use:\n")
  cat("  outer parameters: ", names_of(x$buckets$outer), "\n", sep = "")
  for (b in c("laplace", "quadrature", "enumerate", "vi")) {
    if (length(x$buckets[[b]]) > 0L) cat("  ", b, ": ", names_of(x$buckets[[b]]), "\n", sep = "")
  }
  kinds <- vapply(x$transforms, \(tr) tr$kind %||% "identity", character(1))
  if (any(kinds != "identity")) {
    cat("  transforms: ", paste(sprintf("%s (%s)", names(kinds), kinds)[kinds != "identity"], collapse = ", "), "\n", sep = "")
  }
  if (isTRUE(tree$used)) cat("  elimination: ", tree$kind, " (", names_of(tree$vars), ")\n", sep = "")
  cat("Detected, not used in the computation:\n")
  if (!isTRUE(tree$used)) cat("  structure of the latent variables: ", tree$kind, "\n", sep = "")
  cat("  repeated subexpressions: ", length(x$cse), "\n", sep = "")
  p <- length(x$buckets$outer)
  if (p > 1L) {
    cat("  pairs of outer parameters without a common statement: ", (length(x$nz_pattern) - sum(x$nz_pattern)) / 2, " of ",
      p * (p - 1) / 2, "\n", sep = "")
  }
  invisible(x)
}
