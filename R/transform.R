# 每個 fixed 變數的值空間變換：自由參數 θ（無限制尺度，obj$par 裡的值）↔ 模式裡的值。
# 每種變換一組函數，產生的目標函數、逐列對照（oracle）與 jaba_values() 都呼叫同一組，
# 不再各寫一份（之前 codegen 的字串、oracle_values()、fit_values() 三份要一起改）。
#   backward(th, x, info)：把 θ 換成值寫進 x 的位置，回傳 list(x, jac)，jac 是 log|dx/dθ|
#   forward(x, info, v)：x 的值 → θ（起始值用）
# backward 要能吃 AD 值也能吃一般數值：jaba_build() 把它們的環境換成 cenv（有 AD 版的 [<-）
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

# 每個 fixed 變數用哪種變換（kind）與它需要的位置資訊（info）。ir_layer() 呼叫，結果放在 ir$layer$transform
transform_plan <- function(ir, fixed, log_par, pd_par, idx) {
  decls <- ir$decls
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
    list(kind = if (v %in% log_par) "log" else "identity", info = list(idx = idx[[v]]))
  })
}

# 自由參數向量（obj$par 的順序與名稱）→ fixed 變數在模式裡的值與 log Jacobian 總和（數值，不錄帶）
transform_values <- function(ir, p, values = ir$values) {
  jac <- 0
  for (v in names(ir$layer$transform)) {
    tr <- ir$layer$transform[[v]]
    out <- value_tr[[tr$kind]]$backward(unname(p[names(p) == v]), values[[v]], tr$info)
    values[[v]] <- out$x
    jac <- jac + out$jac
  }
  list(values = values, jac = jac)
}
