# IR 的不變量（ir_compile() 結尾與 ir_validate() 檢查）：
#   元素之間沒有循環；邊等於「定義」接上「讀取」；讀到的元素都存在；每個元素只定義一次；
#   純量的列只收純量的參數
# 全部用向量算，二十萬列約 0.2 秒

# 元素之間的循環。只看可能成環的邊：同一個宣告裡的，或宣告層強連通分量裡的。
# 自己讀自己的長鏈（x[t] 讀 x[t - 1]）不逐層剝：先看沿著某一軸是否單調，單調就沒有環
ir_check_cycles <- function(ir) {
  from <- ir$edges$from
  to <- ir$edges$to
  if (length(from) == 0L) return(invisible(TRUE))
  bad <- which(from == to)
  if (length(bad) > 0L) {
    # 自訂對數概似的列可以讀自己的觀測值
    dist <- vapply(ir$decls, `[[`, character(1), "dist")[ir$row_decl[to[bad]]]
    bad <- bad[!(dist %in% "dloglik" & ir$row_obs[to[bad]])]
    if (length(bad) > 0L) ir_stop_cycle(ir, to[bad[1]])
    keep <- from != to
    from <- from[keep]
    to <- to[keep]
  }
  n_decl <- length(ir$decls)
  inside <- function(f, t) {
    kf <- ir$row_decl[f]
    kt <- ir$row_decl[t]
    u <- !duplicated(kf * (n_decl + 1) + kt) & kf != kt
    comps <- scc_topo(n_decl, kf[u], kt[u])
    id <- rep(seq_along(comps), lengths(comps))[order(unlist(comps))]
    id[kf] == id[kt]
  }
  keep <- inside(from, to)
  if (!any(keep) || all(from[keep] < to[keep]) || all(from[keep] > to[keep])) return(invisible(TRUE))
  from <- from[keep]
  to <- to[keep]
  # 左邊元素在各軸的位置：某一軸單調時，只剩那一軸上相等的邊可能成環
  n_axis <- max(vapply(ir$decls, \(d) length(d$refs[[1]]$axes), integer(1)))
  for (a in rev(seq_len(n_axis))) {
    pos <- unlist(lapply(ir$decls, \(d) {
      ax <- if (length(d$refs[[1]]$axes) >= a) d$refs[[1]]$axes[[a]]
      if (is.null(ax) || is.list(ax)) rep(NA_integer_, d$n_rows) else ax
    }), use.names = FALSE)
    step <- pos[to] - pos[from]
    if (anyNA(step) || !(all(step >= 0L) || all(step <= 0L))) next
    from <- from[step == 0L]
    to <- to[step == 0L]
    if (length(from) == 0L) return(invisible(TRUE))
  }
  keep <- inside(from, to)
  if (!any(keep)) return(invisible(TRUE))
  left <- ir_peel(from[keep], to[keep])
  if (length(left) > 0L) ir_stop_cycle(ir, left[1], from[keep], to[keep], left)
  invisible(TRUE)
}

# 一層一層拿掉沒有父節點的列，回傳拿不掉的（在環上或環的下游）。每一步只碰這一層的孩子
ir_peel <- function(from, to) {
  nodes <- unique(c(from, to))
  f <- match(from, nodes)
  t <- match(to, nodes)
  n <- length(nodes)
  o <- order(f)
  kid <- t[o]
  n_kid <- tabulate(f, n)
  start <- cumsum(c(0L, n_kid))
  indeg <- tabulate(t, n)
  gone <- indeg == 0L
  front <- which(gone)
  while (length(front) > 0L) {
    k <- kid[sequence(n_kid[front], start[front] + 1L)]
    if (length(k) == 0L) break
    u <- unique(k)
    indeg[u] <- indeg[u] - tabulate(match(k, u), length(u))
    front <- u[indeg[u] == 0L]
    gone[front] <- TRUE
  }
  nodes[!gone]
}

# 循環的錯誤訊息：沿著父節點往上走到重複，列出環上的元素
ir_stop_cycle <- function(ir, g, from = g, to = g, left = g) {
  path <- g
  repeat {
    up <- from[to == path[length(path)] & from %in% left]
    if (length(up) == 0L) break
    if (up[1] %in% path) {
      path <- c(path[match(up[1], path):length(path)], up[1])
      break
    }
    path <- c(path, up[1])
  }
  nm <- vapply(if (length(unique(path)) == 1L) path[1] else rev(path), \(r) ir_row_name(ir, r), character(1))
  if (length(nm) > 6L) nm <- c(nm[1:5], "...", nm[length(nm)])
  what <- if (length(nm) == 1L) {
    sprintf("`%s` depends on itself", nm)
  } else {
    sprintf("these elements depend on each other in a cycle: %s", paste(nm, collapse = " -> "))
  }
  dyn <- any(vapply(ir$decls[unique(ir$row_decl[path])], \(d) any(vapply(d$refs[-1], \(r) {
    r$var == d$target && !r$bare && any(vapply(r$axes, is.null, logical(1)))
  }, logical(1))), logical(1)))
  stop(sprintf(paste0("jaba: %s. Such a model has no joint density; let every element depend only on earlier ones ",
    "(for example x[t] on x[t - 1]) or write the joint distribution (multi_normal())%s"), what,
  if (dyn) ". An index that is not known in advance counts as reading the whole axis" else ""), call. = FALSE)
}

# 收向量引數的分配（其餘在 dist_spec 表上的分配，每列的引數都是一個數）
ir_vector_args <- list(dcat = "prob", dcatlogit = "z", dordlogit = "cut", dordprobit = "cut", dpcm = "cut",
  dtppcm = c("cut", "disc"), dinterval = "c", dmnorm = NULL, ddirch = NULL, dwish = NULL, dinvwish = NULL)

# 純量的列不能收向量的參數：dnorm(b * x[1:n], 1) 這種寫法在每一列讀整個向量，引擎會循環或錯位。
# 只往逐元素的函數裡面看；inprod()、sum()、矩陣乘法等收向量，不往裡看
ir_check_scalar_rows <- function(ir) {
  mv <- c("dmnorm", "ddirch", "dwish", "dinvwish")
  for (d in ir$decls) {
    if (d$type == "stoch" && (d$dist %in% mv || is.null(dist_spec[[d$dist]]))) next
    lhs <- d$refs[[1]]
    if (lhs$bare && prod(ir$vars[[lhs$var]]$dims) > 1) next
    if (any(vapply(lhs$axes, \(ax) is.null(ax) || (is.list(ax) && any(lengths(ax) > 1L)), logical(1)))) next
    args <- if (d$type == "stoch") {
      a <- ir_dist_args(d)
      a[setdiff(names(a), ir_vector_args[[d$dist]])]
    } else {
      list(d$rhs)
    }
    all_args <- if (d$type == "stoch") as.list(d$rhs)[-1] else list(value = d$rhs)
    asts <- NULL
    walk <- function(e) {
      if (is.name(e)) {
        v <- as.character(e)
        x <- ir$vars[[v]]
        if (!v %in% d$index_names && !is.null(x) && prod(x$dims) > 1) return(v)
        return(NULL)
      }
      if (!is.call(e) || !is.name(e[[1]])) return(NULL)
      fn <- as.character(e[[1]])
      if (fn == "[") {
        idx <- as.list(e)[-(1:2)]
        wide <- vapply(idx, \(ix) identical(ix, quote(expr = )) || (is.call(ix) && identical(ix[[1]], as.name(":"))), logical(1))
        if (!any(wide)) return(NULL)
        if (is.null(asts)) asts <<- unlist(lapply(all_args[!startsWith(names(all_args), ".")], ir_index_refs), recursive = FALSE)
        r <- d$refs[-1][[which(vapply(asts, identical, logical(1), e))[1]]]
        dims <- ir$vars[[r$var]]$dims
        big <- vapply(which(wide), \(a) if (is.null(r$axes[[a]])) dims[a] > 1 else any(lengths(r$axes[[a]]) > 1L), logical(1))
        return(if (any(big)) deparse1(e))
      }
      if (!fn %in% dsl_elementwise || fn == "log_mix_k") return(NULL)
      for (a in as.list(e)[-1]) {
        hit <- walk(a)
        if (!is.null(hit)) return(hit)
      }
      NULL
    }
    for (a in args) {
      hit <- walk(a)
      if (!is.null(hit)) {
        stop(sprintf(paste0("jaba: `%s` gives several values where every row of `%s` needs one: %s. ",
          "Index it with the loop variable (x[i]), or reduce it with sum() or inprod()"), hit, d$target, deparse1(d$code)),
        call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

# 模型定義了一部分的未知變數：讀到沒有任何敘述定義、inits 也沒有給值的元素就停
ir_check_defined <- function(ir, inits = list()) {
  for (v in names(ir$def)) {
    x <- ir$vars[[v]]
    none <- is.na(ir$def[[v]])
    if (x$data || all(none) || !any(none)) next
    given <- inits[[v]]
    if (!is.null(given) && identical(as.integer(dim(given) %||% length(given)), x$dims)) none <- none & is.na(as.vector(given))
    at <- which(ir$reads$var == v)
    at <- at[none[ir$reads$elem[at]]]
    if (length(at) == 0L) next
    how <- if (any(ir$row_stoch[ir$def[[v]]], na.rm = TRUE)) "has no prior" else "never defined"
    stop(sprintf("jaba: %s is used in the model but %s, unlike other elements of `%s`: %s",
      ir_elem_names(ir, v, ir$reads$elem[at[1]]), how, v,
      deparse1(ir$decls[[ir$row_decl[ir$reads$row[at[1]]]]]$code)), call. = FALSE)
  }
  invisible(TRUE)
}

# 列層級的圖與宣告一致
ir_check_graph <- function(ir) {
  fail <- function(...) stop("jaba.ir: the IR is damaged: ", sprintf(...), call. = FALSE)
  need <- c("decls", "vars", "order", "gid0", "def", "reads", "edges", "row_decl", "row_stoch", "row_obs")
  miss <- setdiff(need, names(ir))
  if (length(miss) > 0L) fail("it has no %s", paste0("`", miss, "`", collapse = ", "))
  n_rows <- vapply(ir$decls, `[[`, integer(1), "n_rows")
  n <- sum(n_rows)
  if (!identical(as.integer(ir$gid0), c(0L, cumsum(n_rows))[seq_along(n_rows)]) ||
    !identical(as.integer(ir$row_decl), rep(seq_along(n_rows), n_rows)) || length(ir$row_stoch) != n || length(ir$row_obs) != n) {
    fail("the row numbers do not match the statements")
  }
  if (any(ir$row_stoch != rep(vapply(ir$decls, \(d) d$type == "stoch", logical(1)), n_rows)) || any(ir$row_obs & !ir$row_stoch)) {
    fail("the type of some rows does not match their statement")
  }

  # 每個元素由左邊寫到它的那一列定義，只有一列
  n_def <- list()
  for (k in seq_along(ir$decls)) {
    d <- ir$decls[[k]]
    el <- ir_ref_elems(d$refs[[1]], ir$vars[[d$target]]$dims, d$n_rows)
    if (anyNA(el$elem) || !identical(ir$def[[d$target]][el$elem], as.integer(ir$gid0[k] + el$row))) {
      fail("`def` of `%s` does not point to the rows that define it", d$target)
    }
    n_def[[d$target]] <- (n_def[[d$target]] %||% 0L) + length(el$elem)
  }
  for (v in names(ir$def)) {
    if (length(ir$def[[v]]) != prod(ir$vars[[v]]$dims) || sum(!is.na(ir$def[[v]])) != (n_def[[v]] %||% 0L)) {
      fail("`def` of `%s` does not point to the rows that define it", v)
    }
  }

  # 讀取：和宣告的參考一致，元素都存在
  rd <- ir$reads
  var_id <- match(rd$var, names(ir$vars))
  size <- vapply(ir$vars, \(x) prod(x$dims), numeric(1))
  off <- cumsum(c(0, size))
  out <- which(is.na(var_id) | is.na(rd$elem) | rd$elem < 1 | rd$elem > size[var_id] | is.na(rd$row) | rd$row < 1 | rd$row > n)
  if (length(out) > 0L) {
    fail("row %s reads element %s of `%s`, which does not exist", rd$row[out[1]], rd$elem[out[1]], rd$var[out[1]])
  }
  want <- ir_collect_reads(ir$decls, ir$vars, ir$gid0)
  key <- function(r, id) sort((off[id] + r$elem) * (n + 1) + r$row)
  if (!identical(key(rd, var_id), key(want, match(want$var, names(ir$vars))))) {
    fail("`reads` does not match the statements")
  }

  # 邊 = 定義接上讀取
  def_all <- rep(NA_integer_, off[length(off)])
  for (v in names(ir$def)) {
    o <- off[match(v, names(ir$vars))]
    def_all[o + seq_along(ir$def[[v]])] <- ir$def[[v]]
  }
  src <- def_all[off[var_id] + rd$elem]
  has <- !is.na(src)
  e_key <- function(f, t) sort(as.numeric(f) * (n + 1) + t)
  if (!identical(e_key(ir$edges$from, ir$edges$to), unique(e_key(src[has], rd$row[has])))) {
    fail("`edges` does not match the reads and definitions")
  }

  # 計算順序：每個宣告一次；決定性宣告排在讀它的決定性宣告前面（同一個強連通分量裡的除外）
  if (!identical(sort(as.integer(ir$order)), seq_along(ir$decls))) fail("`order` does not list every statement once")
  kf <- ir$row_decl[ir$edges$from]
  kt <- ir$row_decl[ir$edges$to]
  det <- vapply(ir$decls, \(d) d$type == "determ", logical(1))
  u <- which(kf != kt & !duplicated(kf * (length(ir$decls) + 1) + kt))
  if (length(u) > 0L) {
    comps <- scc_topo(length(ir$decls), kf[u], kt[u])
    comp_of <- rep(seq_along(comps), lengths(comps))[order(unlist(comps))]
    pos <- order(ir$order)
    wrong <- u[det[kf[u]] & det[kt[u]] & comp_of[kf[u]] != comp_of[kt[u]] & pos[kf[u]] > pos[kt[u]]]
    if (length(wrong) > 0L) {
      fail("`order` computes `%s` before `%s`, which it reads", ir$decls[[kt[wrong[1]]]]$target, ir$decls[[kf[wrong[1]]]]$target)
    }
  }
  invisible(TRUE)
}

# 分層的列角色和「進不進目標函數」一致（邊際化的變數另外加總，不看）
ir_check_layer_rows <- function(ir) {
  l <- ir$layer
  if (is.null(l$row_layer) || is.null(l$row_in_obj)) return(invisible(TRUE))
  if (length(l$row_layer) != ir_n_rows(ir) || any((l$row_layer == "out") == l$row_in_obj & l$row_layer != "marginalize")) {
    stop("jaba.ir: the IR is damaged: `layer$row_layer` does not match `layer$row_in_obj`", call. = FALSE)
  }
  invisible(TRUE)
}

# 分層裡要估計的變數：要估計的元素不能是 fix() 固定的元素（它們沒有先驗，也不該動）
ir_check_held <- function(ir) {
  idx <- ir$layer$idx
  for (v in intersect(names(ir$held), names(idx))) {
    if (length(intersect(idx[[v]], ir$held[[v]])) > 0L) {
      stop(sprintf("jaba.ir: the IR is damaged: the layers estimate elements of `%s` that fix() holds", v), call. = FALSE)
    }
  }
  invisible(TRUE)
}
