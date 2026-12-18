# Layer 1 IR 第二期：純 R 靜態稀疏 AST 降階（不建立 libtorch 張量與探測計算圖）
# 供 torch_elgm_build() 直接從 l$dens AST 產出稀疏線性係數、scale/cuts 與觀測向量；
# 遇到不支援語法（如 det_deps 或非線性函數）回傳 NULL，無縫退回既有的探測路徑。

ir_row_env <- function(prep, q, rows) {
  row_env <- new.env(parent = prep$ue)
  for (s in prep$lines[[q]]$idx_syms) {
    assign(s, get(s, envir = prep$ue)[rows], envir = row_env)
  }
  row_env
}

ir_const <- function(val) list(kind = "const", val = as.numeric(val))

ir_as_affine <- function(node, d) {
  if (is.null(node)) return(NULL)
  if (identical(node$kind, "affine")) return(node)
  list(kind = "affine", offset = node$val, phi = list(), psi = vector("list", d))
}

ir_scale_vec <- function(v, s) {
  if (length(v) == 1L && v == 0) return(0)
  v * s
}

ir_scale_node <- function(node, s, d) {
  if (is.null(node)) return(NULL)
  if (identical(node$kind, "const")) return(ir_const(node$val * s))
  node$offset <- ir_scale_vec(node$offset, s)
  for (i in seq_along(node$phi)) {
    node$phi[[i]]$val <- ir_scale_vec(node$phi[[i]]$val, s)
  }
  for (kk in seq_len(d)) {
    pk <- node$psi[[kk]]
    if (!is.null(pk)) {
      pk$g0 <- ir_scale_vec(pk$g0, s)
      pk$a <- ir_scale_vec(pk$a, s)
      node$psi[[kk]] <- pk
    }
  }
  node
}

ir_add_vec <- function(a, b) {
  if (length(a) == 1L && a == 0) return(b)
  if (length(b) == 1L && b == 0) return(a)
  a + b
}

ir_add_nodes <- function(a, b, sign_b = 1, d) {
  if (is.null(a) || is.null(b)) return(NULL)
  if (sign_b < 0) b <- ir_scale_node(b, -1, d)
  if (identical(a$kind, "const") && identical(b$kind, "const")) {
    return(ir_const(a$val + b$val))
  }
  a <- ir_as_affine(a, d)
  b <- ir_as_affine(b, d)
  a$offset <- ir_add_vec(a$offset, b$offset)
  if (length(b$phi) > 0L) a$phi <- c(a$phi, b$phi)
  for (kk in seq_len(d)) {
    pa <- a$psi[[kk]]
    pb <- b$psi[[kk]]
    if (is.null(pb)) next
    if (is.null(pa)) {
      a$psi[[kk]] <- pb
    } else {
      has_ga <- any(pa$gidx > 0L)
      has_gb <- any(pb$gidx > 0L)
      if (has_ga && has_gb) {
        # 同列不能依賴兩個不同 φ
        n_a <- length(pa$gidx)
        n_b <- length(pb$gidx)
        ga <- if (n_a == 1L && n_b > 1L) rep(pa$gidx, n_b) else pa$gidx
        gb <- if (n_b == 1L && n_a > 1L) rep(pb$gidx, n_a) else pb$gidx
        if (any(ga > 0L & gb > 0L & ga != gb)) return(NULL)
        gidx <- ifelse(ga > 0L, ga, gb)
        aa <- if (length(pa$a) == 1L && length(gidx) > 1L) rep(pa$a, length(gidx)) else pa$a
        ab <- if (length(pb$a) == 1L && length(gidx) > 1L) rep(pb$a, length(gidx)) else pb$a
        pa$gidx <- gidx
        pa$a <- ifelse(ga > 0L, aa, 0) + ifelse(gb > 0L, ab, 0)
      } else if (has_gb) {
        pa$gidx <- pb$gidx
        pa$a <- pb$a
      }
      pa$g0 <- ir_add_vec(pa$g0, pb$g0)
      a$psi[[kk]] <- pa
    }
  }
  a
}

ir_walk_affine <- function(expr, row_env, prep, lay, phi_pos, dim_of_elem, d, n_r) {
  det_names <- names(prep$det_deps)
  walk <- function(e) {
    if (is.numeric(e)) return(ir_const(e))
    if (is.name(e)) {
      nm <- as.character(e)
      if (nm %in% det_names) return(NULL)
      if (nm %in% lay$rnd) {
        pos <- lay$info[[nm]]$pos
        if (length(pos) != 1L || is.na(pos)) return(NULL)
        kk <- dim_of_elem[pos]
        out <- list(kind = "affine", offset = 0, phi = list(), psi = vector("list", d))
        out$psi[[kk]] <- list(g0 = 1, gidx = 0L, a = 0)
        return(out)
      }
      if (nm %in% names(phi_pos)) {
        px <- phi_pos[[nm]]
        if (length(px) != 1L) return(NULL)
        return(list(kind = "affine", offset = 0,
          phi = list(list(idx = px, val = 1)), psi = vector("list", d)))
      }
      val <- get(nm, envir = row_env)
      if (!is.numeric(val)) return(NULL)
      return(ir_const(val))
    }
    if (!is.call(e)) return(NULL)
    op <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
    if (op == "(") return(walk(e[[2L]]))
    if (op == "+" && length(e) == 2L) return(walk(e[[2L]]))
    if (op == "-" && length(e) == 2L) return(ir_scale_node(walk(e[[2L]]), -1, d))
    if (op == "+" && length(e) == 3L) return(ir_add_nodes(walk(e[[2L]]), walk(e[[3L]]), 1, d))
    if (op == "-" && length(e) == 3L) return(ir_add_nodes(walk(e[[2L]]), walk(e[[3L]]), -1, d))
    if (op == "/" && length(e) == 3L) {
      b <- walk(e[[3L]])
      if (is.null(b) || !identical(b$kind, "const") || any(b$val == 0)) return(NULL)
      return(ir_scale_node(walk(e[[2L]]), 1 / b$val, d))
    }
    if (op == "*" && length(e) == 3L) {
      a <- walk(e[[2L]])
      b <- walk(e[[3L]])
      if (is.null(a) || is.null(b)) return(NULL)
      if (identical(a$kind, "const")) return(ir_scale_node(b, a$val, d))
      if (identical(b$kind, "const")) return(ir_scale_node(a, b$val, d))
      # 雙線性：phi_only * psi_only（或反過來）
      a_has_psi <- any(!vapply(a$psi, is.null, logical(1)))
      b_has_psi <- any(!vapply(b$psi, is.null, logical(1)))
      if (a_has_psi && b_has_psi) return(NULL)
      phi_side <- if (a_has_psi) b else a
      psi_side <- if (a_has_psi) a else b
      if (length(phi_side$phi) != 1L) return(NULL)
      if (length(psi_side$phi) > 0L) return(NULL)
      pt <- phi_side$phi[[1L]]
      p_off <- phi_side$offset
      out <- list(kind = "affine", offset = 0, phi = list(), psi = vector("list", d))
      if (!(length(psi_side$offset) == 1L && psi_side$offset == 0)) {
        out$offset <- ir_scale_vec(p_off, psi_side$offset)
        out$phi <- list(list(idx = pt$idx, val = ir_scale_vec(pt$val, psi_side$offset)))
      }
      for (kk in seq_len(d)) {
        pk <- psi_side$psi[[kk]]
        if (is.null(pk)) next
        if (any(pk$gidx > 0L)) return(NULL)
        out$psi[[kk]] <- list(
          g0 = ir_scale_vec(p_off, pk$g0),
          gidx = pt$idx,
          a = ir_scale_vec(pt$val, pk$g0)
        )
      }
      return(out)
    }
    if (op == "[" && is.name(e[[2L]])) {
      nm <- as.character(e[[2L]])
      if (nm %in% det_names) return(NULL)
      ix <- NULL
      if (length(e) == 3L) {
        raw_ix <- tryCatch(eval(e[[3L]], envir = row_env), error = function(e2) NULL)
        if (is.null(raw_ix)) return(NULL)
        if (is.matrix(raw_ix) && ncol(raw_ix) == 2L) {
          dm <- dim(prep$model$ir$values[[nm]] %||% get(nm, envir = row_env))
          if (length(dm) != 2L) return(NULL)
          ix <- (as.integer(raw_ix[, 2L]) - 1L) * dm[1L] + as.integer(raw_ix[, 1L])
        } else {
          ix <- as.integer(raw_ix)
        }
      } else if (length(e) >= 4L) {
        nd <- length(e) - 2L
        dm <- dim(prep$model$ir$values[[nm]] %||% get(nm, envir = row_env))
        if (length(dm) != nd) return(NULL)
        subs <- lapply(seq_len(nd), \(a) tryCatch(as.integer(eval(e[[a + 2L]], envir = row_env)), error = function(e2) NULL))
        if (any(vapply(subs, is.null, logical(1)))) return(NULL)
        n_s <- max(lengths(subs))
        subs <- lapply(subs, rep_len, n_s)
        ix <- ir_linear_index(subs, dm)
      } else {
        return(NULL)
      }
      if (nm %in% lay$rnd) {
        elem <- lay$info[[nm]]$pos[ix]
        if (anyNA(elem)) return(NULL)
        dk <- dim_of_elem[elem]
        out <- list(kind = "affine", offset = 0, phi = list(), psi = vector("list", d))
        for (kk in unique(dk)) {
          g0_k <- if (length(unique(dk)) == 1L) 1 else ifelse(dk == kk, 1, 0)
          out$psi[[kk]] <- list(g0 = g0_k, gidx = 0L, a = 0)
        }
        return(out)
      }
      if (nm %in% names(phi_pos)) {
        pidx <- phi_pos[[nm]][ix]
        if (anyNA(pidx)) return(NULL)
        return(list(kind = "affine", offset = 0,
          phi = list(list(idx = pidx, val = 1)), psi = vector("list", d)))
      }
      arr <- get(nm, envir = row_env)
      return(ir_const(arr[ix]))
    }
    NULL
  }
  walk(expr)
}

ir_lower_linear <- function(expr, q, rows, prep, lay, phi_pos, dim_of_elem, d) {
  n_r <- length(rows)
  row_env <- ir_row_env(prep, q, rows)
  af <- ir_as_affine(ir_walk_affine(expr, row_env, prep, lay, phi_pos, dim_of_elem, d, n_r), d)
  if (is.null(af)) return(NULL)

  offset <- rep_len(as.numeric(af$offset), n_r)

  # 組合 phi（盡量直接保持稀疏 1D，避免建立 [n_r, n_x] 稠密矩陣）
  x_mat <- matrix(0, n_r, 0)
  xidx <- integer(0)
  xs_val <- NULL
  xs_idx <- NULL
  if (length(af$phi) == 1L) {
    pt <- af$phi[[1L]]
    idx_v <- rep_len(as.integer(pt$idx), n_r)
    val_v <- rep_len(as.numeric(pt$val), n_r)
    nz <- val_v != 0 & idx_v > 0L
    xs_val <- ifelse(nz, val_v, 0)
    xs_idx <- ifelse(nz, idx_v, 0L)
    xidx <- sort(unique(xs_idx[xs_idx > 0L]))
  } else if (length(af$phi) > 1L) {
    all_idx <- sort(unique(unlist(lapply(af$phi, \(p) p$idx), use.names = FALSE)))
    all_idx <- all_idx[all_idx > 0L]
    if (length(all_idx) > 0L) {
      x_mat <- matrix(0, n_r, length(all_idx))
      for (pt in af$phi) {
        idx_v <- rep_len(as.integer(pt$idx), n_r)
        val_v <- rep_len(as.numeric(pt$val), n_r)
        col_j <- match(idx_v, all_idx)
        ok <- !is.na(col_j) & val_v != 0
        if (any(ok)) {
          rc <- cbind(which(ok), col_j[ok])
          x_mat[rc] <- x_mat[rc] + val_v[ok]
        }
      }
      keep_c <- colSums(x_mat != 0) > 0
      xidx <- all_idx[keep_c]
      x_mat <- x_mat[, keep_c, drop = FALSE]
    }
  }

  g0 <- matrix(0, n_r, d)
  a_m <- matrix(0, n_r, d)
  gidx <- matrix(0L, n_r, d)
  for (kk in seq_len(d)) {
    pk <- af$psi[[kk]]
    if (is.null(pk)) next
    g0[, kk] <- rep_len(as.numeric(pk$g0), n_r)
    a_v <- rep_len(as.numeric(pk$a), n_r)
    gi_v <- rep_len(as.integer(pk$gidx), n_r)
    nz <- a_v != 0 & gi_v > 0L
    a_m[, kk] <- ifelse(nz, a_v, 0)
    gidx[, kk] <- ifelse(nz, gi_v, 0L)
  }

  list(offset = offset, x = x_mat, xidx = xidx, xs_val = xs_val, xs_idx = xs_idx,
    g0 = g0, a = a_m, gidx = gidx)
}

ir_lower_scale <- function(expr, q, rows, prep, lay, phi_pos, dim_of_elem, d) {
  n_r <- length(rows)
  row_env <- ir_row_env(prep, q, rows)
  af <- ir_as_affine(ir_walk_affine(expr, row_env, prep, lay, phi_pos, dim_of_elem, d, n_r), d)
  if (is.null(af) || any(!vapply(af$psi, is.null, logical(1)))) return(NULL)
  v0 <- rep_len(as.numeric(af$offset), n_r)
  vs <- numeric(n_r)
  vidx <- integer(n_r)
  for (pt in af$phi) {
    idx_v <- rep_len(as.integer(pt$idx), n_r)
    val_v <- rep_len(as.numeric(pt$val), n_r)
    nz <- val_v != 0 & idx_v > 0L
    if (!any(nz)) next
    if (any(vidx[nz] > 0L & vidx[nz] != idx_v[nz])) return(NULL)
    vs[nz] <- vs[nz] + val_v[nz]
    vidx[nz] <- idx_v[nz]
  }
  list(v0 = v0, vs = vs, vidx = vidx)
}

ir_lower_x <- function(expr, q, rows, prep, lay, is_prior, unit_r, eu, dim_of_elem) {
  row_env <- ir_row_env(prep, q, rows)
  if (is_prior) {
    if (!is.call(expr) || !identical(expr[[1L]], as.name("[")) || length(expr) != 3L || !is.name(expr[[2L]])) {
      return(NULL)
    }
    nm <- as.character(expr[[2L]])
    if (!nm %in% lay$rnd) return(NULL)
    ix <- tryCatch(as.integer(eval(expr[[3L]], envir = row_env)), error = function(e2) NULL)
    if (is.null(ix)) return(NULL)
    own <- lay$info[[nm]]$pos[ix]
    if (anyNA(own) || any(eu[own] != unit_r)) return(NULL)
    return(list(own_dim = dim_of_elem[own], y = numeric(length(rows))))
  }
  if (length(intersect(all.vars(expr), c(lay$rnd, names(prep$phi_pos %||% list()), names(prep$det_deps)))) > 0L) {
    return(NULL)
  }
  val <- tryCatch(eval(expr, envir = row_env), error = function(e2) NULL)
  if (is.null(val) || !is.numeric(val)) return(NULL)
  list(y = rep_len(as.numeric(val), length(rows)))
}
