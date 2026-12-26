# 上收自 jaba.torch 0.8.0/R/ir_plan.R 的純 IR 規劃與初始化工具（零 RTMB / torch / C++ 相依）

ir_discrete_dists <- c("dcat", "dcatlogit", "dbern")
ir_positive_dists <- c("dgamma", "dexp", "dlnorm", "dinvgamma", "dweib", "dchisq", "dpar", "dhalfflat", "dpc_sd", "dpc_prec")

# 呼叫的非空引數（例如 T(dnorm(0, 1), 0, ) 留空的上界）
ir_call_args <- function(e) {
  args <- as.list(e)[-1L]
  if (length(args) == 0L) return(args)
  args[as.character(args) != ""]
}

# 有先驗、影響資料、但不是（全部）觀測到的未知變數（照宣告出現順序）
ir_unknown_vars <- function(ir, data_names = names(ir$inputs)) {
  rows <- which(ir$row_stoch & !ir$row_obs)
  rows <- rows[order(ir$row_decl[rows], rows)]
  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  vars <- unique(target_of[ir$row_decl[rows]])
  affects <- vapply(vars, \(v) length(ir_data_dependents(ir, v)) > 0L, logical(1))
  vars <- vars[affects]
  partly <- intersect(vars, data_names)
  leaf_only <- vapply(partly, \(v) {
    miss <- ir_latent_rows(ir, v)
    if (length(miss) == 0L) return(FALSE)
    below <- ir_dependents(ir, miss, through_stoch = TRUE, self = FALSE)
    if (length(below) > 0L) below <- below[!ir$row_stoch[below] | ir_row_dist(ir, below) != "dinterval"]
    !any(ir$row_obs[below])
  }, logical(1))
  setdiff(vars, partly[leaf_only])
}

# 單位標記：潛在節點經由決定性節點與資料連起來的連通分量（union-find）
ir_unit_labels <- function(ir, latent, marginalize = character(), idx = NULL) {
  if (is.null(idx)) idx <- lapply(stats::setNames(latent, latent), \(v) ir_est_elems(ir, v))
  n_g <- ir_n_rows(ir)
  elem_gid <- integer(0)
  elem_name <- character(0)
  for (v in latent) {
    el <- idx[[v]]
    g <- ir$def[[v]][el] %||% rep(NA_integer_, length(el))
    g[!is.na(g) & !ir$row_stoch[g]] <- NA_integer_
    elem_gid <- c(elem_gid, g)
    elem_name <- c(elem_name, ir_elem_names(ir, v, el))
  }
  z_gid <- if (length(marginalize) > 0L) ir_var_rows(ir, marginalize) else integer(0)
  seeds <- unique(c(elem_gid[!is.na(elem_gid)], z_gid))
  if (length(seeds) == 0L) {
    return(list(unit_gid = rep(NA_integer_, n_g), n_unit = 0L, elem_unit = integer(0),
      elem_name = character(0), elem_gid = integer(0), unit_nodes = character(0),
      unit_of_node = integer(0), node_gid = integer(0)))
  }
  labeled <- logical(n_g)
  labeled[ir_dependents(ir, seeds)] <- TRUE
  passes <- labeled & (!ir$row_stoch | seq_len(n_g) %in% seeds)
  e <- ir$edges[passes[ir$edges$from], , drop = FALSE]
  parent <- seq_len(n_g)
  find <- function(x) {
    while (parent[x] != x) x <- parent[x]
    x
  }
  for (j in seq_len(nrow(e))) {
    ra <- find(e$from[j])
    rb <- find(e$to[j])
    if (ra != rb) parent[rb] <- ra
  }
  root <- rep(NA_real_, n_g)
  lab_rows <- which(labeled)
  root[lab_rows] <- vapply(lab_rows, \(g) as.numeric(find(g)), numeric(1))
  unit_root <- unique(root[c(elem_gid, z_gid)])
  unit_root <- unit_root[!is.na(unit_root)]
  unit_gid <- match(root, unit_root)
  z_names <- if (length(marginalize) > 0L) vapply(z_gid, \(g) ir_row_name(ir, g), character(1)) else character(0)
  seed_name <- c(elem_name, z_names)
  seed_gid <- c(elem_gid, z_gid)
  list(unit_gid = unit_gid, n_unit = length(unit_root), elem_unit = unit_gid[elem_gid], elem_name = elem_name,
    elem_gid = elem_gid, unit_nodes = seed_name, unit_of_node = unit_gid[seed_gid], node_gid = seed_gid)
}

# 敘述是否為單邊截斷在 [0, Inf) 的分配（支援 ir$inputs 常數與呼叫式如 quote(Inf)）
ir_trunc_zero_inf <- function(ir, d, est_vars = character()) {
  if (!isTRUE(d$truncated)) return(FALSE)
  rl <- as.list(d$rhs)
  b_lo <- ir_eval_static_bound(ir, d, rl[["lower_"]], est_vars)
  b_hi <- ir_eval_static_bound(ir, d, rl[["upper_"]], est_vars)
  if (isTRUE(b_lo$dynamic) || isTRUE(b_hi$dynamic)) return(FALSE)
  lo_ok <- !is.null(b_lo$values) && all(b_lo$values == 0)
  hi_ok <- is.null(rl[["upper_"]]) || (!is.null(b_hi$values) && all(is.infinite(b_hi$values) & b_hi$values > 0))
  lo_ok && hi_ok
}

# 列 rows 的分配（經過決定性的列）讀到哪些 fix() 固定的變數
ir_held_parents <- function(ir, rows) {
  if (length(ir$held) == 0L) return(character())
  parent <- ir_adjacency(ir, "up")
  held_rows <- lapply(names(ir$held), \(v) unique(ir$def[[v]][ir$held[[v]]]))
  seen <- logical(ir_n_rows(ir))
  frontier <- unique(rows)
  while (length(frontier) > 0L) {
    ups <- unique(unlist(parent[frontier], use.names = FALSE))
    ups <- ups[!seen[ups]]
    seen[ups] <- TRUE
    frontier <- ups[!ir$row_stoch[ups]]
  }
  names(ir$held)[vapply(held_rows, \(r) any(seen[r]), logical(1))]
}

# 自動分層（修正 dcatlogit 離散識別、常數截斷界求值、以及 bifactor 星狀樹先於 unit_dim <= 2 判定）
ir_auto_layers <- function(ir, data_names = names(ir$inputs), latent = character(), bayes = FALSE,
                           sr_points = 10, assigned = character()) {
  unknown <- ir_unknown_vars(ir, data_names)
  bad <- setdiff(latent, names(ir$vars))
  if (length(bad) > 0L) {
    stop(sprintf("jaba.ir: `latent` names %s, which is not a variable of the model", paste(bad, collapse = ", ")),
      call. = FALSE)
  }
  why <- stats::setNames(rep("you named it in `latent`", length(latent)), latent)
  for (v in setdiff(unknown, latent)) {
    rows <- ir_latent_rows(ir, v)
    dists <- unique(ir_row_dist(ir, rows))
    par_rows <- ir_stoch_parents(ir, rows)
    par_rows <- par_rows[!ir$row_obs[par_rows]]
    par_vars <- unique(vapply(ir$decls[ir$row_decl[par_rows]], `[[`, character(1), "target"))
    other_vars <- setdiff(par_vars, v)
    miss_kids <- if (v %in% data_names) ir_dependents(ir, rows, self = FALSE, stoch_only = TRUE) else integer()
    if (length(miss_kids) > 0L && all(ir$row_obs[miss_kids])) {
      why[[v]] <- "its missing values are integrated out"
    } else if (length(other_vars) > 0L) {
      why[[v]] <- sprintf("its distribution depends on unknown %s", paste(other_vars, collapse = ", "))
    } else if (length(held_vars <- ir_held_parents(ir, rows)) > 0L) {
      # 固定住一個未知數不換掉估計法：normal(0, tau) 的 tau 由 fix() 給值時，和估計 tau 時一樣積分掉
      why[[v]] <- sprintf("its distribution depends on %s, which fix() holds", paste(held_vars, collapse = ", "))
    } else if (length(par_vars) > 0L) {
      why[[v]] <- "each element depends on another element of it (a chain)"
    } else if (length(dists) > 0L && all(dists %in% ir_discrete_dists)) {
      why[[v]] <- "it is discrete"
    }
  }
  latent <- names(why)
  fixed <- setdiff(unknown, latent)
  dist_of <- \(v) unique(ir_row_dist(ir, ir_latent_rows(ir, v)))
  marginalize <- latent[vapply(latent, \(v) length(dist_of(v)) > 0L && all(dist_of(v) %in% ir_discrete_dists), logical(1))]
  cont <- setdiff(latent, marginalize)
  random <- character()
  sr <- character()
  sr_adaptive <- NULL
  if (length(cont) > 0L) {
    idx <- lapply(stats::setNames(cont, cont), \(v) ir_est_elems(ir, v))
    ul_memo <- new.env(parent = emptyenv())
    ul_of <- function(vars) {
      key <- paste(vars, collapse = "\r")
      if (is.null(ul_memo[[key]])) ul_memo[[key]] <- ir_unit_labels(ir, vars, marginalize, idx[vars])
      ul_memo[[key]]
    }
    unit_dim <- function(vars) {
      ul <- ul_of(vars)
      if (length(ul$elem_unit) == 0L) 0L else max(tabulate(ul$elem_unit))
    }
    # 先檢查是否為 2 變數 bifactor 星狀樹（每人 1 個一般因素 + S 個特定因素，樹寬為 2，可一維折疊求積）
    bf_tree <- if (length(cont) == 2L && length(marginalize) == 0L) ir_detect_bifactor(ir, cont, unknown) else NULL
    if (!is.null(bf_tree)) {
      sr <- cont
    } else {
      info <- vapply(cont, \(v) {
        n_el <- length(idx[[v]])
        n_dat <- length(ir_data_dependents(ir, v))
        n_dat / max(n_el, 1L)
      }, numeric(1))
      # 對稱交叉平手決勝（cvi_onepage 第 4.5 節）：當多個候選變數的每元素觀測數 info 相同時，
      # 比較消去哪一側後剩餘潛在變數道德圖的符號 Cholesky 非零數與邊數較少。
      info_key <- round(info, 9)
      tie_chol <- rep(0, length(cont))
      tie_edges <- rep(0, length(cont))
      if (length(cont) >= 2L && any(duplicated(info_key))) {
        dup_keys <- unique(info_key[duplicated(info_key)])
        child_down <- NULL
        elim_moral_cost <- function(v_elim, v_rest) {
          if (length(v_rest) == 0L || unit_dim(v_elim) > 2L) return(c(Inf, Inf))
          ul <- ul_of(v_elim)
          n_rows <- ir_n_rows(ir)
          row_unit <- rep(NA_integer_, n_rows)
          iv <- as.integer(idx[[v_elim]])
          u_map <- rep(NA_integer_, length(ir$values[[v_elim]]))
          if (length(iv) > 0L) u_map[iv] <- ul$elem_unit[seq_along(iv)]
          lrows <- ir_var_rows(ir, v_elim)
          for (r in lrows) {
            u_r <- unique(stats::na.omit(u_map[ir_row_elems(ir, r)]))
            if (length(u_r) >= 1L) row_unit[r] <- u_r[1L]
          }
          if (is.null(child_down)) child_down <<- ir_adjacency(ir, "down")
          fr <- lrows[!is.na(row_unit[lrows])]
          while (length(fr) > 0L) {
            to <- unlist(child_down[fr], use.names = FALSE)
            from <- rep(fr, lengths(child_down[fr]))
            nw <- is.na(row_unit[to])
            if (any(nw)) {
              row_unit[to[nw]] <- row_unit[from[nw]]
              fr <- unique(to[nw])
            } else {
              fr <- integer(0)
            }
          }
          lens_r <- vapply(v_rest, \(v) length(ir$values[[v]]), integer(1))
          q_rest <- sum(lens_r)
          if (q_rest < 2L) return(c(as.numeric(q_rest), 0))
          off_r <- stats::setNames(c(0L, cumsum(lens_r)[-length(lens_r)]), v_rest)
          sel <- ir$reads$var %in% v_rest
          if (!any(sel)) return(c(as.numeric(q_rest), 0))
          rr <- as.integer(ir$reads$row[sel])
          pp <- as.integer(unname(off_r[ir$reads$var[sel]]) + as.integer(ir$reads$elem[sel]))
          # 經由決定性中介列傳播至隨機觀測列
          if (any(!ir$row_stoch[rr])) {
            seen_k <- (as.numeric(rr) - 1) * q_rest + pp
            di <- which(!ir$row_stoch[rr])
            cr <- rr[di]; cp <- pp[di]
            for (st in seq_len(length(ir$decls) + 5L)) {
              if (length(cr) == 0L) break
              ks <- child_down[cr]; ln <- lengths(ks)
              if (!any(ln > 0L)) break
              nr <- unlist(ks, use.names = FALSE); np <- rep(cp, ln)
              nk <- (as.numeric(nr) - 1) * q_rest + np
              is_nw <- !duplicated(nk) & !(nk %in% seen_k)
              if (!any(is_nw)) break
              nr <- nr[is_nw]; np <- np[is_nw]
              seen_k <- c(seen_k, nk[is_nw])
              rr <- c(rr, nr); pp <- c(pp, np)
              dn <- !ir$row_stoch[nr]
              cr <- nr[dn]; cp <- np[dn]
            }
          }
          ok <- ir$row_stoch[rr] & !is.na(row_unit[rr])
          if (!any(ok)) return(c(as.numeric(q_rest), 0))
          ug <- row_unit[rr[ok]]
          up <- pp[ok]
          ord <- order(ug, up)
          ug <- ug[ord]; up <- up[ord]
          if (length(ug) > 1L) {
            dup <- c(FALSE, (ug[-1L] == ug[-length(ug)]) & (up[-1L] == up[-length(up)]))
            if (any(dup)) { ug <- ug[!dup]; up <- up[!dup] }
          }
          rl <- rle(ug); ln <- rl$lengths
          if (all(ln <= 1L)) return(c(as.numeric(q_rest), 0))
          ends <- cumsum(ln); starts <- ends - ln + 1L
          ii_l <- list(); jj_l <- list()
          is2 <- which(ln == 2L)
          if (length(is2) > 0L) {
            s2 <- starts[is2]; ii_l[[1L]] <- up[s2]; jj_l[[1L]] <- up[s2 + 1L]
          }
          is3 <- which(ln >= 3L)
          if (length(is3) > 0L) {
            seen_s <- new.env(parent = emptyenv())
            n_acc <- if (length(ii_l)) length(ii_l[[1L]]) else 0L
            for (gi in is3) {
              sub_p <- up[starts[gi]:ends[gi]]
              sig <- paste(sub_p, collapse = ",")
              if (exists(sig, envir = seen_s, inherits = FALSE)) next
              assign(sig, TRUE, envir = seen_s)
              k <- length(sub_p)
              n_acc <- n_acc + k * (k - 1L) / 2L
              if (n_acc > 200000L) return(c(as.numeric(q_rest) * (q_rest + 1) / 2, as.numeric(q_rest) * (q_rest - 1) / 2))
              ii_l[[length(ii_l) + 1L]] <- rep(sub_p[-k], times = seq.int(k - 1L, 1L, by = -1L))
              jj_l[[length(jj_l) + 1L]] <- unlist(lapply(seq.int(2L, k), \(t) sub_p[t:k]), use.names = FALSE)
            }
          }
          ii <- unlist(ii_l, use.names = FALSE); jj <- unlist(jj_l, use.names = FALSE)
          if (length(ii) > 1L) {
            pk <- (as.numeric(ii) - 1) * q_rest + jj
            kp <- !duplicated(pk); ii <- ii[kp]; jj <- jj[kp]
          }
          n_edges <- length(ii)
          chol_nnz <- as.numeric(q_rest + n_edges)
          if (n_edges > 0L && q_rest <= 1000L && n_edges <= 50000L && requireNamespace("Matrix", quietly = TRUE)) {
            deg <- tabulate(c(ii, jj), nbins = q_rest)
            A <- Matrix::sparseMatrix(
              i = c(seq_len(q_rest), ii), j = c(seq_len(q_rest), jj),
              x = c(as.numeric(deg) + 2, rep(-1, n_edges)),
              dims = c(q_rest, q_rest), symmetric = TRUE
            )
            ch <- tryCatch(Matrix::Cholesky(A, perm = TRUE, LDL = FALSE), error = \(e) NULL)
            if (!is.null(ch)) chol_nnz <- as.numeric(length(Matrix::expand1(ch, "L")@i))
          }
          c(chol_nnz, as.numeric(n_edges))
        }
        for (dk in dup_keys) {
          c_idx <- which(info_key == dk)
          for (ci in c_idx) {
            cost <- elim_moral_cost(cont[ci], setdiff(cont, cont[ci]))
            tie_chol[ci] <- cost[1L]
            tie_edges[ci] <- cost[2L]
          }
        }
      }
      for (v in cont[order(info_key, tie_chol, tie_edges)]) {
        if (unit_dim(c(sr, v)) <= 2L) sr <- c(sr, v) else random <- c(random, v)
      }
      per_unit <- function(vars, s) {
        ul <- ul_of(vars)
        max(tabulate(ul$elem_unit[seq_along(idx[[s]])]))
      }
      n_unit_of <- function(vars) ul_of(vars)$n_unit
      repeat {
        moved <- character()
        for (v in random) {
          for (s in setdiff(sr, moved)) {
            connected <- n_unit_of(c(s, v)) < n_unit_of(s) + n_unit_of(v)
            if (connected && per_unit(c(s, v), s) <= per_unit(s, s)) moved <- c(moved, s)
          }
        }
        if (length(moved) == 0L) break
        sr <- setdiff(sr, moved)
        random <- c(random, moved)
      }
    }
    if (length(sr) > 0L) sr_adaptive <- sr_points
  }
  fixed_dist <- lapply(stats::setNames(fixed, fixed), \(v) {
    ks <- unique(ir$row_decl[ir_var_rows(ir, v)])
    ks <- ks[vapply(ks, \(k) identical(ir$decls[[k]]$type, "stoch"), logical(1))]
    vapply(ks, \(k) if (ir_trunc_zero_inf(ir, ir$decls[[k]], unknown)) "trunc0" else ir$decls[[k]]$dist, character(1))
  })
  pd_par <- fixed[vapply(fixed_dist, \(d) length(d) > 0L && all(d %in% c("dwish", "dinvwish")), logical(1))]
  log_par <- fixed[vapply(fixed, \(v) {
    d <- fixed_dist[[v]]
    length(d) > 0L && all(d %in% setdiff(ir_positive_dists, "dhalfflat") | d %in% "trunc0")
  }, logical(1))]
  list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par, pd_par = pd_par,
    sr_adaptive = sr_adaptive, why = why)
}

# 在乘積裡和另一個未知量相乘的因子變數
ir_product_factors <- function(code, given = character()) {
  out <- character()
  factor_name <- function(a) {
    if (is.call(a) && identical(a[[1L]], as.name("("))) a <- a[[2L]]
    if (is.name(a)) return(as.character(a))
    if (is.call(a) && identical(a[[1L]], as.name("[")) && is.name(a[[2L]])) return(as.character(a[[2L]]))
    NA_character_
  }
  loop_idx <- character()
  walk_loops <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1L]], as.name("for"))) loop_idx <<- c(loop_idx, as.character(e[[2L]]))
    for (a in ir_call_args(e)) walk_loops(a)
  }
  walk_loops(code)
  loop_idx <- unique(loop_idx)
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1L]], as.name("*")) && length(e) == 3L) {
      unknown_in <- \(x) length(setdiff(all.vars(x), c(given, loop_idx))) > 0L
      if (unknown_in(e[[3L]])) out <<- c(out, factor_name(e[[2L]]))
      if (unknown_in(e[[2L]])) out <<- c(out, factor_name(e[[3L]]))
      out <<- stats::na.omit(out)
    }
    for (a in ir_call_args(e)) walk(a)
  }
  walk(code)
  unique(out)
}

ir_prior_roles <- function(ir, vars) {
  roles <- stats::setNames(rep("coef", length(vars)), vars)
  bare <- function(a) {
    if (is.name(a)) return(as.character(a))
    if (is.call(a) && identical(a[[1L]], as.name("[")) && is.name(a[[2L]])) return(as.character(a[[2L]]))
    if (is.call(a) && identical(a[[1L]], as.name("/"))) return(bare(a[[2L]]))
    NA_character_
  }
  rank <- c(coef = 0, prob = 1, simplex = 1, cut = 1, var = 2, prec = 2, sd = 3)
  set_role <- function(v, r) if (rank[[r]] > rank[[roles[[v]]]]) roles[[v]] <<- r
  arg_role <- function(dist, nm) {
    if (nm %in% c("sd", "sdlog", "sigma", "scale")) return("sd")
    if (dist %in% c("dshash", "dald") && nm == "tau") return("coef")
    if (nm %in% c("tau", "taulog")) return("prec")
    if (nm == "var") return("var")
    if (dist == "dcat" && nm == "prob") return("simplex")
    if (dist %in% c("dordlogit", "dordprobit", "dpcm", "dtppcm") && nm == "cut") return("cut")
    if (nm == "prob") return("prob")
    "coef"
  }
  for (d in ir$decls) {
    if (!identical(d$type, "stoch")) next
    da <- ir_dist_args(d)
    for (nm in names(da)) {
      v <- bare(da[[nm]])
      if (!is.na(v) && v %in% vars) set_role(v, arg_role(d$dist, nm))
    }
  }
  roles
}

ir_prior_scale <- function(ir, v, data = ir$inputs, link = 1) {
  if (is.null(ir$vars[[v]])) return(link)
  deps <- ir_data_dependents(ir, v)
  if (length(deps) == 0L) return(link)
  dists <- unique(ir_row_dist(ir, deps))
  if (!all(dists %in% c("dnorm", "dt"))) return(link)
  dvars <- unique(vapply(ir$decls[unique(ir$row_decl[deps])], `[[`, character(1), "target"))
  vals <- unlist(lapply(data[intersect(dvars, names(data))], as.numeric))
  s <- stats::sd(vals, na.rm = TRUE)
  if (is.finite(s) && s > 0) signif(s, 3) else link
}

# 列 g 可能的值的範圍：support 和這一列自己的 lower、upper 的交集。算不出來或範圍是空的就用 support
ir_row_range <- function(ir, g, support) {
  d <- ir$decls[[ir$row_decl[g]]]
  if (!isTRUE(d$truncated)) return(support)
  rhs <- as.list(d$rhs)
  index <- as.list(as.data.frame(d$grid[g - ir$gid0[ir$row_decl[g]], , drop = FALSE]))
  env <- list2env(c(ir$inputs, ir$values), parent = ir_fun_env())
  bound <- function(e, default) {
    if (is.null(e)) return(default)
    out <- suppressWarnings(tryCatch(as.numeric(eval(e, index, env)), error = function(err) NA_real_))
    if (length(out) == 1L && !is.na(out)) out else default
  }
  out <- c(max(support[1L], bound(rhs$lower_, -Inf)), min(support[2L], bound(rhs$upper_, Inf)))
  if (out[1L] < out[2L]) out else support
}

# 補齊未知變數的預設起始值（支援常數／呼叫式截斷界、1D 與正支撐 ordered_blocks、以及 fix() 錨點）
ir_fill_inits <- function(ir, vars = NULL, mult = character(), roles = NULL, scale = list(),
                          fix = list(), ordered = list(), user_init_vars = character()) {
  est_all <- ir_unknown_vars(ir)
  if (is.null(vars)) vars <- est_all
  if (is.null(roles)) roles <- ir_prior_roles(ir, vars)
  ord_names <- if (is.character(ordered)) ordered else (names(ordered) %||% character())
  for (v in vars) {
    role <- if (v %in% names(roles)) roles[[v]] else "coef"
    u <- if (is.null(scale[[v]])) 1 else scale[[v]]
    was_na <- is.na(ir$values[[v]])
    sup_all <- sup_v <- ir_var_support(ir, v, est_vars = est_all)$support
    for (g in ir_latent_rows(ir, v)) {
      el <- ir_row_elems(ir, g)
      cur <- ir$values[[v]][el]
      if (!anyNA(cur)) next
      dist <- ir_row_dist(ir, g)
      n <- length(cur)
      if (dist %in% c("dwish", "dinvwish")) cur <- matrix(cur, round(sqrt(n)))
      param <- \(name) ir_row_param(ir, g, name)
      lo <- param("min")
      hi <- param("max")
      val <- switch(dist,
        dunif = {
          if (!is.finite(lo) || !is.finite(hi)) 0.5
          else if (lo >= 0 && hi > 10 * u) min(max(u, lo + 0.01 * (hi - lo)), hi)
          else (lo + hi) / 2
        },
        dbeta = 0.5,
        ddirch = rep(1 / n, n),
        dwish = ,
        dinvwish = diag(nrow(as.matrix(cur))),
        dnorm = ,
        dt = ,
        dlogis = {
          mu <- param(if (dist == "dnorm") "mean" else if (dist == "dt") "mu" else "location")
          if (!is.finite(mu)) mu <- 0
          if (mu == 0 && v %in% mult) 1 else mu
        },
        if (dist %in% ir_positive_dists) 1 else 0)
      start_scale <- switch(role, sd = u, prec = 1 / u^2, var = u^2, NA_real_)
      in_support <- is.finite(start_scale) && start_scale > 0 &&
        (dist != "dunif" || (is.finite(lo) && is.finite(hi) && start_scale > lo && start_scale < hi))
      if (in_support && length(val) == 1L && dist %in% c(ir_positive_dists, "dunif", "dt", "dnorm", "dlogis")) {
        val <- start_scale
      }
      # 這一列自己的界（lower、upper 是資料向量時各列不同），和整個變數的範圍取交集
      sup_v <- ir_row_range(ir, g, sup_all)
      if (length(val) == 1L && (val <= sup_v[1L] || val >= sup_v[2L])) {
        step_u <- if (is.finite(u) && u > 0) u else 1
        val <- if (is.finite(sup_v[1L]) && is.finite(sup_v[2L])) {
          0.5 * (sup_v[1L] + sup_v[2L])
        } else if (is.finite(sup_v[1L])) {
          sup_v[1L] + step_u
        } else if (is.finite(sup_v[2L])) {
          sup_v[2L] - step_u
        } else {
          val
        }
      }
      if (is.matrix(cur) && !is.matrix(val)) val <- matrix(val, nrow(cur), ncol(cur))
      if (length(val) == 1L && n > 1L && !is.matrix(cur)) val <- rep(val, n)
      cur[is.na(cur)] <- if (is.matrix(val)) val[is.na(cur)] else rep_len(val, n)[is.na(cur)]
      ir$values[[v]][el] <- as.vector(cur)
    }
    sup_v <- sup_all
    # 切點或 ordered() 變數：按 ordered_blocks 與支撐域（含正支撐、雙側有界與 fix() 錨點）嚴格遞增排開
    is_ord <- v %in% ord_names
    if ((is_ord || role == "cut") && !(v %in% user_init_vars && !any(was_na))) {
      dims_v <- ir$vars[[v]]$dims
      entry <- if (is.list(ordered) && v %in% names(ordered)) ordered[[v]] else NULL
      ax <- if (is.list(entry)) entry$axis else if (is.numeric(entry)) as.integer(entry) else NULL
      can_block <- dims_v[ax %||% if (length(dims_v) == 1L) 1L else 2L] >= 2L
      blks <- if (is.list(entry) && !is.null(entry$blocks)) {
        entry$blocks
      } else if (can_block) {
        ordered_blocks(dims_v, axis = ax)
      } else {
        list()
      }
      x_v <- as.numeric(ir$values[[v]])
      fx_v <- if (!is.null(fix[[v]])) as.numeric(fix[[v]]) else rep(NA_real_, length(x_v))
      changed <- FALSE
      for (blk in blks) {
        sv <- x_v[blk]
        in_sup <- !anyNA(sv) && all(sv > sup_v[1L] & sv < sup_v[2L])
        if (in_sup && (length(sv) <= 1L || all(diff(sv) > 0)) && (!role == "cut" || !any(was_na[blk]) || is_ord)) {
          if (is_ord || all(diff(sv) > 0)) next
        }
        L <- length(blk)
        fslice <- fx_v[blk]
        grid_b <- if (is.finite(sup_v[1L]) && is.finite(sup_v[2L])) {
          sup_v[1L] + (sup_v[2L] - sup_v[1L]) * seq_len(L) / (L + 1L)
        } else if (is.finite(sup_v[1L])) {
          sup_v[1L] + seq(0.5, by = 0.5, length.out = L)
        } else if (is.finite(sup_v[2L])) {
          sup_v[2L] - rev(seq(0.5, by = 0.5, length.out = L))
        } else {
          seq(-1, 1, length.out = L)
        }
        anch <- which(!is.na(fslice))
        if (length(anch) == 1L) {
          cand <- fslice[anch] + (seq_len(L) - anch) * 0.5
          if (all(cand > sup_v[1L] & cand < sup_v[2L])) grid_b <- cand
        } else if (length(anch) > 1L) {
          grid_b[anch] <- fslice[anch]
          if (anch[1L] > 1L) grid_b[seq_len(anch[1L] - 1L)] <- fslice[anch[1L]] - rev(seq_len(anch[1L] - 1L)) * 0.5
          if (anch[length(anch)] < L) {
            tn <- L - anch[length(anch)]
            grid_b[(anch[length(anch)] + 1L):L] <- fslice[anch[length(anch)]] + seq_len(tn) * 0.5
          }
          for (m in seq_len(length(anch) - 1L)) {
            i1 <- anch[m]; i2 <- anch[m + 1L]
            if (i2 > i1 + 1L) grid_b[(i1 + 1L):(i2 - 1L)] <- seq(fslice[i1], fslice[i2], length.out = i2 - i1 + 1L)[-c(1L, i2 - i1 + 1L)]
          }
        }
        x_v[blk] <- grid_b
        changed <- TRUE
      }
      if (changed) ir$values[[v]] <- if (length(dims_v) > 1L) array(x_v, dim = dims_v) else x_v
    }
    if (!is.null(fix[[v]])) {
      fx <- fix[[v]]
      hit <- !is.na(fx)
      ir$values[[v]][hit] <- fx[hit]
    }
  }
  ir
}

# 常數範圍的 sum / prod / inprod / .lse 展開成逐項運算
ir_expand_ranges <- function(e, env = emptyenv()) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1L]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- ir_expand_ranges(e[[i]], env)
  }
  fn <- as.character(e[[1L]])[1L]
  if (fn == "inprod" && length(e) == 3L) {
    e <- call("sum", call("*", e[[2L]], e[[3L]]))
    fn <- "sum"
  }
  if (!fn %in% c("sum", "prod", ".lse") || length(e) != 2L) return(e)
  arg <- e[[2L]]
  ranges <- list()
  multi_range <- FALSE
  is_range <- \(x) is.call(x) && identical(x[[1L]], as.name(":"))
  collect <- function(x) {
    if (!is.call(x)) return(invisible())
    if (is_range(x)) {
      ranges[[length(ranges) + 1L]] <<- x
      return(invisible())
    }
    if (identical(x[[1L]], as.name("[")) && sum(vapply(as.list(x)[-(1:2)], is_range, logical(1))) > 1L) {
      multi_range <<- TRUE
    }
    for (a in ir_call_args(x)) collect(a)
  }
  collect(arg)
  if (length(ranges) == 0L || multi_range) return(e)
  if (length(unique(vapply(ranges, \(r) paste(deparse(r), collapse = ""), character(1)))) > 1L) return(e)
  vals <- lapply(ranges, \(r) tryCatch(eval(r, env), error = function(err) NULL))
  ok <- all(vapply(vals, \(v) is.numeric(v) && length(v) > 0L && length(v) <= 200L, logical(1)))
  if (!ok || !all(vapply(vals, \(v) identical(as.numeric(v), as.numeric(vals[[1L]])), logical(1)))) return(e)
  replace_range <- function(x, v) {
    if (!is.call(x)) return(x)
    if (identical(x[[1L]], as.name(":"))) return(as.integer(v))
    as.call(c(list(x[[1L]]), lapply(as.list(x)[-1L], replace_range, v = v)))
  }
  terms <- lapply(vals[[1L]], \(v) replace_range(arg, v))
  if (fn == ".lse") return(as.call(c(list(as.name(".lse_n")), terms)))
  op <- if (fn == "sum") "+" else "*"
  if (length(terms) == 1L) terms[[1L]] else Reduce(\(acc, t) call(op, acc, t), terms[-1L], terms[[1L]])
}
