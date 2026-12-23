# 每個 fixed 變數的值空間變換：自由參數 θ（無限制尺度，obj$par 裡的值）↔ 模式裡的值。
# 每種變換一組函數，產生的目標函數、逐列對照（oracle）與 jaba_values() 都呼叫同一組，
# 不再各寫一份（之前 codegen 的字串、oracle_values()、fit_values() 三份要一起改）。
#   backward(th, x, info)：把 θ 換成值寫進 x 的位置，回傳 list(x, jac)，jac 是 log|dx/dθ|
#   forward(x, info, v)：x 的值 → θ（起始值用）
# backward 要能吃 AD 值也能吃一般數值：jaba_build() 把它們的環境換成 cenv（有 AD 版的 [<-）
# 分配的本質支撐域（未截斷前）
ir_dist_support <- function(dist) {
  if (is.na(dist) || !nzchar(dist)) return(c(-Inf, Inf))
  pos_open <- c("dgamma", "dexp", "dlnorm", "dinvgamma", "dweib", "dchisq", "dpar", "dhalfflat", "dpc_sd", "dpc_prec")
  if (dist %in% pos_open) return(c(0, Inf))
  if (dist %in% c("dbeta", "dbern", "ddirch")) return(c(0, 1))
  if (dist %in% c("dpois", "dzipois", "dbin", "dnegbin")) return(c(0, Inf))
  if (dist %in% c("dcat", "dcatlogit")) return(c(1, Inf))
  if (startsWith(dist, "d_")) {
    sup <- getOption("jaba.ir.custom_dists_support", list())[[substring(dist, 3)]]
    if (is.numeric(sup) && length(sup) == 2L) return(as.numeric(sup))
  }
  c(-Inf, Inf)
}

# 純量／向量的邊界雙射原語（供 jaba.ir、jaba.cond、jaba.torch 共用）
ir_to_free <- function(x, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) return(stats::qlogis((x - lo) / (hi - lo)))
  if (is.finite(lo)) return(log(x - lo))
  if (is.finite(hi)) return(log(hi - x))
  x
}

ir_from_free <- function(u, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) return(lo + (hi - lo) * stats::plogis(u))
  if (is.finite(lo)) return(lo + exp(u))
  if (is.finite(hi)) return(hi - exp(u))
  u
}

ir_log_jacobian <- function(u, support) {
  lo <- support[1L]
  hi <- support[2L]
  if (is.finite(lo) && is.finite(hi)) {
    return(log(hi - lo) + stats::plogis(u, log.p = TRUE) + stats::plogis(-u, log.p = TRUE))
  }
  if (is.finite(lo) || is.finite(hi)) return(u)
  rep(0, length(u))
}

# 檢查數值在 IEEE-754 雙精度下是否嚴格落在開支撐域內（未因浮點捨入塌縮到邊界）
ir_in_open_support <- function(x, support) {
  is.finite(x) & is.finite(ir_to_free(x, support))
}

# 在常數環境（ir$inputs + ir_fun_env()）下求值靜態邊界式子；若讀到估計變數或迴圈外未知量回傳 NULL
ir_eval_static_bound <- function(ir, decl, expr, est_vars = character()) {
  if (is.null(expr) || (is.symbol(expr) && !nzchar(as.character(expr)))) return(NULL)
  vars <- all.vars(expr)
  if (any(vars %in% est_vars)) return(list(dynamic = TRUE, values = NULL))
  defined_targets <- unique(vapply(ir$decls, `[[`, character(1), "target"))
  unavail <- setdiff(intersect(vars, defined_targets), names(ir$inputs))
  if (length(unavail) > 0L) return(list(dynamic = TRUE, values = NULL))
  env <- list2env(ir$inputs %||% list(), parent = ir_fun_env())
  idx_used <- intersect(vars, decl$index_names)
  val <- tryCatch({
    if (length(idx_used) == 0L) {
      as.numeric(eval(expr, env))
    } else {
      g_env <- c(as.list(as.data.frame(decl$grid)), list(`[` = ir_elementwise_bracket))
      as.numeric(eval(expr, g_env, env))
    }
  }, error = function(e) NULL)
  if (is.null(val) || length(val) == 0L || anyNA(val)) return(list(dynamic = FALSE, values = NULL))
  list(dynamic = FALSE, values = val)
}

# 變數 v 的靜態支撐域（本質支撐 ∩ 常數截斷界／均勻界）與是否有參數相依的動態邊界
ir_var_support <- function(ir, v, est_vars = NULL) {
  if (is.null(est_vars)) {
    stoch_decls <- Filter(\(d) identical(d$type, "stoch"), ir$decls)
    tgs <- unique(vapply(stoch_decls, `[[`, character(1), "target"))
    obs <- vapply(tgs, \(nm) any(ir$observed[[nm]]), logical(1))
    est_vars <- tgs[!obs]
  }
  rows <- ir_var_rows(ir, v)
  stoch_rows <- rows[ir$row_stoch[rows]]
  ks <- unique(ir$row_decl[stoch_rows])
  if (length(ks) == 0L) {
    return(list(support = c(-Inf, Inf), dynamic_bounds = FALSE, dists = character()))
  }
  dists <- unique(vapply(ks, \(k) ir$decls[[k]]$dist, character(1)))
  sup_mat <- vapply(dists, ir_dist_support, numeric(2))
  lo <- max(sup_mat[1L, ])
  hi <- min(sup_mat[2L, ])
  dyn <- FALSE
  for (k in ks) {
    d <- ir$decls[[k]]
    if (identical(d$dist, "dunif")) {
      da <- ir_dist_args(d)
      b_lo <- ir_eval_static_bound(ir, d, da$min, est_vars)
      b_hi <- ir_eval_static_bound(ir, d, da$max, est_vars)
      if (isTRUE(b_lo$dynamic)) dyn <- TRUE else if (!is.null(b_lo$values)) lo <- max(lo, min(b_lo$values))
      if (isTRUE(b_hi$dynamic)) dyn <- TRUE else if (!is.null(b_hi$values)) hi <- min(hi, max(b_hi$values))
    }
    if (isTRUE(d$truncated)) {
      rl <- as.list(d$rhs)
      b_lo <- ir_eval_static_bound(ir, d, rl[["lower_"]], est_vars)
      b_hi <- ir_eval_static_bound(ir, d, rl[["upper_"]], est_vars)
      if (isTRUE(b_lo$dynamic)) dyn <- TRUE else if (!is.null(b_lo$values)) lo <- max(lo, min(b_lo$values))
      if (isTRUE(b_hi$dynamic)) dyn <- TRUE else if (!is.null(b_hi$values)) hi <- min(hi, max(b_hi$values))
    }
  }
  list(support = c(lo, hi), dynamic_bounds = dyn, dists = dists)
}

value_tr <- list(
  identity = list(
    backward = function(th, x, info) {
      x[info$idx] <- th
      list(x = x, jac = 0)
    },
    forward = function(x, info, v) as.numeric(x)[info$idx]
  ),
  log = list(
    backward = function(th, x, info) {
      x[info$idx] <- exp(th)
      list(x = x, jac = sum(th))
    },
    forward = function(x, info, v) log(as.numeric(x)[info$idx])
  ),
  logit = list(
    backward = function(th, x, info) {
      x[info$idx] <- plogis(th)
      list(x = x, jac = sum(log(plogis(th)) + log(plogis(-th))))
    },
    forward = function(x, info, v) {
      p <- as.numeric(x)[info$idx]
      if (anyNA(p) || any(p <= 0) || any(p >= 1)) {
        stop("jaba: `", v, "` (dbeta) needs starting values strictly in (0, 1) in `inits`", call. = FALSE)
      }
      stats::qlogis(p)
    }
  ),
  # 一般常數區間 (lower, upper) 雙射（支援單側 (lower, Inf)、(-Inf, upper)、雙側 (lower, upper) 與無界）
  bounds = list(
    backward = function(th, x, info) {
      sup <- info$support %||% c(-Inf, Inf)
      x[info$idx] <- ir_from_free(th, sup)
      list(x = x, jac = sum(ir_log_jacobian(th, sup)))
    },
    forward = function(x, info, v) {
      sup <- info$support %||% c(-Inf, Inf)
      vals <- as.numeric(x)[info$idx]
      if (anyNA(vals) || any(vals <= sup[1L]) || any(vals >= sup[2L])) {
        stop(sprintf("jaba: `%s` needs starting values strictly inside (%s, %s)", v, sup[1L], sup[2L]), call. = FALSE)
      }
      ir_to_free(vals, sup)
    }
  ),
  # ddirch 的參數（fixed 裡的機率向量）：每個節點 K 個元素只有 K - 1 個自由度。
  # 逐元素估計時總和不受限制，dcat 又會自己正規化，估計值因此不在單純形上（實測總和 0.84）。
  # 改用加法對數比 p = (exp(th), 1) / sum：K - 1 個參數，Jacobian 是 sum(log p)
  simplex = list(
    backward = function(th, x, info) {
      off <- 0
      jac <- 0
      for (pos in info$blocks) {
        n_th <- length(pos) - 1
        e <- c(exp(th[off + seq_len(n_th)]), 1)
        s <- e / sum(e)
        jac <- jac + sum(log(s))
        x[pos] <- s
        off <- off + n_th
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      unlist(lapply(info$blocks, \(pos) {
        p <- as.numeric(x)[pos]
        if (anyNA(p) || any(p <= 0)) {
          stop("jaba: `", v, "` (ddirch) needs positive starting values in `inits`", call. = FALSE)
        }
        log(p[-length(p)] / p[length(p)])
      }))
    }
  ),
  # 嚴格遞增有序向量（GRM / 有序 SEM 切點，或 positive = TRUE 時嚴格正且遞增 0 < x_1 < ... < x_m）：
  # 一般 ordered：x_1 = th_1, x_k = x_{k-1} + exp(th_k) (k = 2..m)，Jacobian = sum_{k=2}^m th_k
  # 正值 ordered（positive = TRUE）：x_1 = exp(th_1), x_k = x_{k-1} + exp(th_k)，Jacobian = sum_{k=1}^m th_k
  ordered = list(
    backward = function(th, x, info) {
      off <- 0L
      jac <- 0
      is_pos <- isTRUE(info$positive)
      lo <- if (!is.null(info$lower) && is.finite(info$lower)) info$lower else if (is_pos) 0 else -Inf
      for (pos in info$blocks) {
        m <- length(pos)
        th_b <- th[off + seq_len(m)]
        if (is.finite(lo)) {
          cur <- lo + exp(th_b[1L])
          jac <- jac + th_b[1L]
        } else {
          cur <- th_b[1L]
        }
        x[pos[1L]] <- cur
        if (m > 1L) {
          for (k in 2L:m) {
            tk <- th_b[k]
            cur <- cur + exp(tk)
            x[pos[k]] <- cur
            jac <- jac + tk
          }
        }
        off <- off + m
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      is_pos <- isTRUE(info$positive)
      lo <- if (!is.null(info$lower) && is.finite(info$lower)) info$lower else if (is_pos) 0 else -Inf
      unlist(lapply(info$blocks, \(pos) {
        vals <- as.numeric(x)[pos]
        if (anyNA(vals) || (length(vals) > 1L && any(diff(vals) <= 0))) {
          stop("jaba: `", v, "` (ordered) needs strictly ascending starting values in `inits`", call. = FALSE)
        }
        if (is.finite(lo) && any(vals <= lo)) {
          stop("jaba: `", v, "` (bounded ordered) needs starting values strictly above ", lo, " in `inits`", call. = FALSE)
        }
        first_v <- if (is.finite(lo)) log(vals[1L] - lo) else vals[1L]
        if (length(vals) == 1L) first_v else c(first_v, log(diff(vals)))
      }))
    }
  ),
  # 正定矩陣（dwish、dinvwish）：log-Cholesky。每個 p × p 節點 p(p + 1)/2 個參數，M = L Lᵀ，
  # L 下三角、對角在 log 尺度。Jacobian：p log 2 + Σ_i (p − i + 2) log L_ii，和 Stan 的共變異矩陣轉換相同
  pd = list(
    backward = function(th, x, info) {
      off <- 0
      jac <- 0
      for (bi in info$blocks) {
        n_th <- length(bi$lt)
        lt <- th[off + seq_len(n_th)]
        log_diag <- lt[bi$dg]
        jac <- jac + bi$p * log(2) + sum((bi$p - seq_len(bi$p) + 2) * log_diag)
        lt[bi$dg] <- exp(log_diag)
        low <- matrix(0, bi$p, bi$p)
        if (inherits(lt, "advector")) low <- RTMB::AD(low)
        low[bi$lt] <- lt
        x[bi$pos] <- as.vector(low %*% t(low))
        off <- off + n_th
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      unlist(lapply(info$blocks, \(bi) {
        mat <- matrix(as.numeric(x)[bi$pos], bi$p, bi$p)
        low <- t(chol(mat))
        out <- low[bi$lt]
        out[bi$dg] <- log(out[bi$dg])
        out
      }))
    }
  )
)

# 計算有序變數沿指定軸的線性索引區塊清單（每個區塊為一條嚴格遞增序列）
ordered_blocks <- function(dims, axis = NULL) {
  nd <- length(dims)
  ax <- if (is.null(axis)) {
    if (nd == 1L) 1L else 2L
  } else {
    as.integer(axis)
  }
  if (is.na(ax) || ax < 1L || ax > nd) {
    stop(sprintf("jaba: ordered() axis %s is out of range for %dD variable", as.character(ax), nd), call. = FALSE)
  }
  if (dims[ax] < 2L) {
    stop(sprintf("jaba: ordered() needs length >= 2 along axis %d (got %d)", ax, dims[ax]), call. = FALSE)
  }
  if (nd == 1L) return(list(seq_len(dims[1L])))
  other_axes <- setdiff(seq_len(nd), ax)
  grid_other <- expand.grid(lapply(dims[other_axes], seq_len), KEEP.OUT.ATTRS = FALSE)
  strides <- cumprod(c(1L, dims[-nd]))
  k_seq <- seq_len(dims[ax])
  lapply(seq_len(nrow(grid_other)), \(r) {
    base_off <- 1L
    for (ii in seq_along(other_axes)) {
      a_o <- other_axes[ii]
      base_off <- base_off + (grid_other[r, ii] - 1L) * strides[a_o]
    }
    as.integer(base_off + (k_seq - 1L) * strides[ax])
  })
}

# 每個 fixed 變數用哪種變換（kind）與它需要的位置資訊（info）。ir_layer() 呼叫，結果放在 ir$layer$transform
transform_plan <- function(ir, fixed, log_par, pd_par, idx, ordered_par = list()) {
  decls <- ir$decls
  ord_axes <- list()
  if (is.character(ordered_par)) {
    for (v in ordered_par) ord_axes[[v]] <- NULL
    ord_names <- ordered_par
  } else if (is.list(ordered_par)) {
    ord_names <- names(ordered_par) %||% character()
    for (v in ord_names) {
      entry <- ordered_par[[v]]
      ord_axes[[v]] <- if (is.list(entry)) entry$axis else if (is.numeric(entry)) as.integer(entry) else NULL
    }
  } else {
    ord_names <- character()
  }
  is_simplex <- function(v) {
    rows <- ir_var_rows(ir, v)
    rows <- rows[ir$row_stoch[rows]]
    dists <- vapply(unique(ir$row_decl[rows]), \(k) decls[[k]]$dist, character(1))
    length(rows) > 0 && all(dists == "ddirch")
  }
  simplex_par <- Filter(is_simplex, setdiff(fixed, pd_par))
  is_logit <- function(v) {
    rows <- ir_var_rows(ir, v)
    rows <- rows[ir$row_stoch[rows]]
    dists <- vapply(unique(ir$row_decl[rows]), \(k) decls[[k]]$dist, character(1))
    length(rows) > 0 && all(dists == "dbeta")
  }
  logit_par <- Filter(is_logit, setdiff(fixed, c(pd_par, simplex_par)))
  bad_log <- intersect(simplex_par, log_par)
  if (length(bad_log) > 0) {
    stop("jaba: `", bad_log[1], "` has a ddirch() prior and is estimated on the simplex automatically; ",
      "remove it from `log_par`", call. = FALSE)
  }
  bad_logit_log <- intersect(logit_par, log_par)
  if (length(bad_logit_log) > 0) {
    stop("jaba: `", bad_logit_log[1], "` has a dbeta() prior and is estimated on the logit scale automatically; ",
      "remove it from `log_par`", call. = FALSE)
  }
  bad_ord <- intersect(ord_names, c(pd_par, simplex_par, logit_par))
  if (length(bad_ord) > 0) {
    stop("jaba: `", bad_ord[1], "` is marked `ordered` and cannot also be pd/simplex/logit transformed",
      call. = FALSE)
  }
  lapply(setNames(fixed, fixed), \(v) {
    if (v %in% pd_par) {
      blocks <- lapply(ir_node_elems(ir, v), \(pos) {
        p <- round(sqrt(length(pos)))
        lt <- which(lower.tri(diag(p), diag = TRUE))
        list(pos = pos, p = p, lt = lt, dg = which(lt %in% ((seq_len(p) - 1) * (p + 1) + 1)))
      })
      return(list(kind = "pd", info = list(blocks = blocks)))
    }
    if (v %in% simplex_par) return(list(kind = "simplex", info = list(blocks = ir_node_elems(ir, v, stoch_only = TRUE))))
    if (v %in% logit_par) return(list(kind = "logit", info = list(idx = idx[[v]])))
    if (v %in% ord_names) {
      dims <- ir$vars[[v]]$dims
      entry <- if (is.list(ordered_par)) ordered_par[[v]] else NULL
      blks <- if (is.list(entry) && !is.null(entry$blocks)) entry$blocks else ordered_blocks(dims, axis = ord_axes[[v]])
      is_pos_ord <- (v %in% log_par) || (is.list(entry) && isTRUE(entry$positive))
      return(list(kind = "ordered", info = list(blocks = blks, axis = ord_axes[[v]], positive = is_pos_ord)))
    }
    list(kind = if (v %in% log_par) "log" else "identity", info = list(idx = idx[[v]]))
  })
}

# 統一的逐變數變換規格（ir_transform v2）：含支撐域交集、dynamic_bounds、fix() free_mask 與 ordered 區塊
ir_var_transform <- function(ir, v, fix = NULL, ordered = NULL, est_vars = NULL) {
  dims <- ir$vars[[v]]$dims
  n_elem <- prod(dims)
  free_mask <- if (is.null(fix)) rep(TRUE, n_elem) else is.na(as.vector(fix))
  idx <- intersect(ir_est_elems(ir, v), which(free_mask))
  sup_info <- ir_var_support(ir, v, est_vars = est_vars)
  sup <- sup_info$support
  dists <- sup_info$dists
  if (length(dists) > 0L && all(dists %in% c("dwish", "dinvwish"))) {
    blocks <- lapply(ir_node_elems(ir, v), \(pos) {
      p <- round(sqrt(length(pos)))
      lt <- which(lower.tri(diag(p), diag = TRUE))
      list(pos = pos, p = p, lt = lt, dg = which(lt %in% ((seq_len(p) - 1L) * (p + 1L) + 1L)))
    })
    return(list(kind = "pd", support = c(-Inf, Inf), dynamic_bounds = FALSE, free_mask = free_mask,
      info = list(blocks = blocks)))
  }
  if (length(dists) > 0L && all(dists == "ddirch")) {
    return(list(kind = "simplex", support = c(0, 1), dynamic_bounds = FALSE, free_mask = free_mask,
      info = list(blocks = ir_node_elems(ir, v, stoch_only = TRUE))))
  }
  if (!is.null(ordered)) {
    ax <- if (is.list(ordered)) ordered$axis else if (is.numeric(ordered)) as.integer(ordered) else NULL
    blks <- if (is.list(ordered) && !is.null(ordered$blocks)) ordered$blocks else ordered_blocks(dims, axis = ax)
    lo <- if (is.finite(sup[1L])) sup[1L] else -Inf
    return(list(kind = "ordered", support = sup, dynamic_bounds = sup_info$dynamic_bounds, free_mask = free_mask,
      info = list(blocks = blks, axis = ax, positive = isTRUE(lo == 0), lower = lo)))
  }
  kind <- if (identical(sup, c(-Inf, Inf))) {
    "identity"
  } else if (identical(sup, c(0, Inf))) {
    "log"
  } else if (identical(sup, c(0, 1))) {
    "logit"
  } else {
    "bounds"
  }
  list(kind = kind, support = sup, dynamic_bounds = sup_info$dynamic_bounds, free_mask = free_mask,
    info = list(idx = idx, support = sup))
}

# 自由參數向量（obj$par 的順序與名稱）→ fixed 變數在模式裡的值與 log Jacobian 總和（with_jacobian = FALSE 時 jac = 0）
transform_values <- function(ir, p, values = ir$values, with_jacobian = TRUE) {
  jac <- 0
  for (v in names(ir$layer$transform)) {
    tr <- ir$layer$transform[[v]]
    out <- value_tr[[tr$kind]]$backward(unname(p[names(p) == v]), values[[v]], tr$info)
    values[[v]] <- out$x
    if (with_jacobian) jac <- jac + out$jac
  }
  list(values = values, jac = jac)
}
