# fix()：固定的元素算不算先驗裡未知數的資料（決定 2，2026-12-25）
#
# x ~ dist(...) |> fix(v) 翻成
#   for (i in 1:M) x[x_free_a1[i]] ~ dist(...)      只有自由元素有先驗列，引數照各元素自己的索引
#   for (i in 1:F) x[x_fix_a1[i]] <- x_fix_val[i]   固定元素是常數，讀到它們的列照舊
# 預設就是這樣：固定元素的密度不在聯合密度裡。fix(v, as_data = TRUE) 再加一個敘述，固定值是同一個先驗的觀測值：
#   for (i in 1:F) x_fixed[i] ~ dist(...)           引數是固定元素自己的（mu[x_fix_a1[i]]）
# 引擎看到的是常數、先驗列和觀測列，不必自己算哪些列要跳過，也沒有「估計但不動」的元素。
# 哪些元素固定、算不算、先驗有哪些未知數記在 $held，引擎照它印一行

# fix(dist, values, as_data = )：values 一個，as_data 只收 TRUE 或 FALSE
dsl_parse_fix <- function(rhs, name) {
  args <- as.list(rhs)[-(1:2)]
  nm <- names(args) %||% rep("", length(args))
  flag <- which(nm == "as_data")
  rest <- which(nm != "as_data")
  if (length(flag) > 1L || length(rest) != 1L || nzchar(nm[rest])) {
    stop(sprintf("jaba_model: write `%s ~ dist(...) |> fix(values)`, NA for the elements to estimate, or `|> fix(values, as_data = TRUE)`",
      name), call. = FALSE)
  }
  as_data <- if (length(flag) == 1L) args[[flag]] else FALSE
  if (!isTRUE(as_data) && !isFALSE(as_data)) {
    stop(sprintf(paste0("jaba_model: fix(as_data = ) for `%s` must be TRUE (the fixed values count as data for the parameters ",
      "of the prior) or FALSE (they do not; the default)"), name), call. = FALSE)
  }
  list(values = args[[rest]], as_data = as_data)
}

# fix() 的值：和變數同長、同形狀的數字，自由的元素是 NA
dsl_fix_values <- function(s, dims, ctx) {
  vals <- dsl_eval(s$fix, ctx, paste0("fix() of `", s$name, "`"))
  if (!is.null(dim(vals)) && !identical(as.integer(dim(vals)), as.integer(dims))) {
    stop(sprintf("jaba_model: fix() for `%s` has dimensions %s, expected %s",
      s$name, paste(dim(vals), collapse = " x "), paste(dims, collapse = " x ")), call. = FALSE)
  }
  n_el <- prod(dims)
  if (length(vals) == 1L) vals <- rep(vals, n_el)
  if (length(vals) != n_el) {
    stop(sprintf("jaba_model: fix() for `%s` needs %d values (NA for the ones to estimate)", s$name, n_el), call. = FALSE)
  }
  vals <- as.vector(vals)
  if (!is.numeric(vals) && !all(is.na(vals))) {
    stop(sprintf("jaba_model: fix() for `%s` must be numbers, with NA for the elements to estimate", s$name), call. = FALSE)
  }
  as.numeric(vals)
}

# 變數 name 的元素 pos 的索引（每軸一個）：一個元素是數字；多個是常數向量 name_<prefix>_a1[loop_v]、...
dsl_pos_index <- function(name, prefix, pos, dims, ctx, loop_v) {
  at <- arrayInd(pos, dims)
  if (length(pos) == 1L) return(lapply(seq_along(dims), \(a) as.integer(at[1L, a])))
  lapply(seq_along(dims), \(a) {
    cn <- dsl_new_name(ctx, paste0(name, "_", prefix, "_a", a))
    ctx$constants[[cn]] <- as.integer(at[, a])
    ctx$dims[[cn]] <- length(pos)
    call("[", as.name(cn), loop_v)
  })
}

# 固定的元素寫成常數，值放在 <name>_fix_val（IR 靠這個名字認出固定的元素，見 ir_find_held()）。
# 整個變數都固定時直接用迴圈變數當索引
dsl_fixed_values_stmt <- function(name, vals, dims, ctx, iv) {
  x <- as.name(name)
  pos <- which(!is.na(vals))
  fv <- dsl_new_name(ctx, paste0(name, "_fix_val"))
  if (length(pos) == 1L) {
    ctx$constants[[fv]] <- as.numeric(vals[pos])
    ctx$dims[[fv]] <- 1L
    if (length(vals) == 1L) return(call("<-", x, as.name(fv)))
    return(call("<-", as.call(c(list(as.name("["), x), dsl_pos_index(name, "fix", pos, dims, ctx, iv$i))), as.name(fv)))
  }
  if (length(pos) == length(vals)) {
    idx <- list(iv$i, iv$j, iv$k)[seq_along(dims)]
    ctx$constants[[fv]] <- if (length(dims) == 1L) vals else array(vals, dim = dims)
    ctx$dims[[fv]] <- as.integer(dims)
    st <- call("<-", as.call(c(list(as.name("["), x), idx)), as.call(c(list(as.name("["), as.name(fv)), idx)))
    for (a in rev(seq_along(dims))) st <- dsl_loop(st, idx[[a]], dims[a])
    return(st)
  }
  ctx$constants[[fv]] <- vals[pos]
  ctx$dims[[fv]] <- length(pos)
  lhs <- as.call(c(list(as.name("["), x), dsl_pos_index(name, "fix", pos, dims, ctx, iv$i)))
  dsl_loop(call("<-", lhs, call("[", as.name(fv), iv$i)), iv$i, length(pos))
}

# 敘述外層的 for 剝掉：list(stmt, loops = 迴圈變數的名稱)
dsl_unloop <- function(st) {
  loops <- character()
  while (is.call(st) && identical(st[[1]], as.name("for"))) {
    loops <- c(loops, as.character(st[[2]]))
    st <- st[[4]]
  }
  list(stmt = st, loops = loops)
}

# 先驗的敘述 st（迴圈已經剝掉）改成只有前幾軸位置 pos 的列：迴圈變數換成那些位置，引數與界限跟著走。
# lead：列的各軸長度（單變量分配是全部的軸，向量值的分配不含最後一軸）；axis_of：各軸的迴圈變數；rhs：換掉先驗時給
dsl_rows_at <- function(st, name, prefix, pos, lead, axis_of, ctx, iv, rhs = st[[3]], tail = NULL) {
  if (length(axis_of) == 0L) return(call("~", if (is.null(tail)) st[[2]] else as.call(c(list(as.name("["), as.name(name)), tail)), rhs))
  whole <- length(pos) == prod(lead)
  at <- if (whole) lapply(axis_of, as.name) else dsl_pos_index(name, prefix, pos, lead, ctx, iv$i)
  rhs <- do.call(substitute, list(rhs, stats::setNames(at, axis_of)))
  out <- call("~", as.call(c(list(as.name("["), as.name(name)), at, tail)), rhs)
  if (whole) {
    for (a in rev(seq_along(lead))) out <- dsl_loop(out, at[[a]], lead[a])
    return(out)
  }
  if (length(pos) == 1L) out else dsl_loop(out, iv$i, length(pos))
}

# as_data = TRUE 的觀測列：x_fixed[i] ~ dist(...)，第 i 列是第 i 個固定的元素（向量值的分配是第 i 個固定的列）
dsl_held_data <- function(st, name, vals, pos, lead, axis_of, ctx, iv, tail = NULL) {
  nm <- dsl_new_name(ctx, paste0(name, "_fixed"))
  ctx$constants[[nm]] <- vals
  ctx$dims[[nm]] <- as.integer(dim(vals) %||% length(vals))
  rhs <- st[[3]]
  if (length(axis_of) > 0L) {
    rhs <- do.call(substitute, list(rhs, stats::setNames(dsl_pos_index(name, "held", pos, lead, ctx, iv$i), axis_of)))
  }
  list(name = nm, code = dsl_loop(call("~", as.call(c(list(as.name("["), as.name(nm), iv$i), tail)), rhs), iv$i, length(pos)))
}

# tie() 加 fix(as_data = TRUE)：哪些固定元素算進先驗。同一個標籤是一個值，只算一次，所以固定值要相同
dsl_held_once <- function(name, vals, tie) {
  pos <- which(!is.na(vals))
  key <- ifelse(is.na(tie[pos]), paste0("F:", pos), paste0("T:", as.character(tie[pos])))
  same <- vapply(split(vals[pos], key), \(v) max(v) - min(v) <= 1e-12 * max(1, abs(v)), logical(1))
  if (!all(same)) {
    stop(sprintf(paste0("jaba_model: tie() label `%s` on `%s` holds different fixed values. With fix(as_data = TRUE) a label ",
      "counts once, so its elements need one value"), sub("^T:", "", names(same)[!same][1L]), name), call. = FALSE)
  }
  pos[!duplicated(key)]
}

# 有固定元素的敘述。code：dsl_dist_stmt() 的結果，最後一個是先驗。回傳 list(code, data_var)
dsl_fix_stmt <- function(s, code, vals, dims, ctx, iv) {
  n_code <- length(code)
  u <- dsl_unloop(code[[n_code]])
  kind <- dsl_dist_table()[[s$dist]]$out %||% "scalar"
  K <- if (kind == "vector") dims[length(dims)] else if (kind == "scalar") 1L else length(vals)
  lead <- if (kind == "vector") dims[-length(dims)] else if (kind == "scalar") dims else integer()
  free <- matrix(is.na(vals), ncol = K)
  is_held <- !free[, 1L]
  part <- rowSums(free) %in% seq_len(K - 1L)
  if (kind != "scalar") dsl_check_fix_vector(s, matrix(vals, ncol = K), part)
  axis_of <- u$loops
  tail <- switch(kind, vector = list(call(":", 1L, K)), matrix = rep(list(call(":", 1L, dims[1L])), 2L))
  # 自由的列：每個自由元素的樣式一個敘述
  key <- apply(free, 1L, \(z) paste(which(z), collapse = ","))
  prior <- lapply(setdiff(unique(key), ""), \(g) {
    rows <- which(key == g)
    f <- which(free[rows[1L], ])
    if (length(f) == K) return(dsl_rows_at(u$stmt, s$name, "free", rows, lead, axis_of, ctx, iv, tail = tail))
    m <- dsl_mvn_margin(s, u$stmt[[3]], f)
    dsl_rows_at(u$stmt, s$name, "free", rows, lead, axis_of, ctx, iv, rhs = m$rhs, tail = list(m$slot))
  })
  data <- if (s$as_data) {
    rows <- which(is_held)
    dsl_held_data(u$stmt, s$name, switch(kind, scalar = vals[rows], vector = matrix(vals, ncol = K)[rows, , drop = FALSE],
      array(vals, dim = c(1L, dims))), rows, lead, axis_of, ctx, iv, tail)
  }
  # 前面的敘述（由 sd 與 corr 組成的共變異矩陣）只給先驗的列用：沒有先驗的列時不留
  keep <- if (length(prior) > 0L || s$as_data) code[-n_code]
  list(code = c(keep, prior, if (!is.null(data)) list(data$code), list(dsl_fixed_values_stmt(s$name, vals, dims, ctx, iv))),
    data_var = data$name)
}

# multi_normal() 的一列只有元素 f 自由：它們的先驗是自己的邊際分配（子平均、子共變異矩陣），不是給定固定值的條件分配。
# 自由的只有一個時是 normal；兩個以上要相鄰，因為引擎的平均與共變異矩陣用範圍 a:b 讀
dsl_mvn_margin <- function(s, rhs, f) {
  if (length(f) > 1L && any(diff(f) != 1L)) {
    stop(sprintf(paste0("jaba_model: in fix() for `%s`, a row leaves elements %s free, which are not next to each other. Order the ",
      "dimensions so that the free elements of every row are next to each other"), s$name, paste(f, collapse = " and ")), call. = FALSE)
  }
  if (!is.null(s$args$prec)) {
    stop(sprintf(paste0("jaba_model: fix() holds a part of a row of `%s`. The prior of the free elements needs their covariance matrix, ",
      "so write multi_normal(mu, cov = ) and not prec = "), s$name), call. = FALSE)
  }
  one <- length(f) == 1L
  slot <- if (one) as.integer(f) else call(":", as.integer(f[1L]), as.integer(f[length(f)]))
  mu <- dsl_replace_range_slots(rhs$mean, list(slot))
  cov <- dsl_replace_range_slots(rhs$cov, list(slot, slot))
  list(slot = slot, rhs = if (one) call("dnorm", mean = mu, sd = call("sqrt", cov)) else call("dmnorm", mean = mu, cov = cov))
}

# 多變量的分配：整列（矩陣是整個）固定都可以。只固定一部分時，multi_normal() 的自由元素有自己的邊際分配，其他的沒有。
# held：固定值，每列一個向量；part：哪些列只固定一部分
dsl_check_fix_vector <- function(s, held, part) {
  fail <- function(...) stop(sprintf(paste0("jaba_model: ", ...), s$name), call. = FALSE)
  if (any(part)) {
    if (s$dist == "dirichlet") {
      fail("fix() holds a part of a row of `%s`, which is dirichlet(): the row adds up to 1, so the free elements have no prior ",
        "of their own. Fix the whole row, or write the free part as beta() or a smaller dirichlet() times what the fixed elements leave")
    }
    if (s$dist != "multi_normal") {
      fail("fix() holds a part of the matrix `%s`: its elements depend on each other, so the free ones have no prior of their own. ",
        "Fix the whole matrix, or build it from standard deviations and correlations that have their own priors")
    }
    if (s$as_data) {
      fail("fix(as_data = TRUE) holds a part of a row of `%s`. The fixed part would count for the prior and also change the prior of ",
        "the free part. Write the columns one by one, the fixed one first: `u1 ~ normal(m1, s1, dim = N) |> fix(v, as_data = TRUE)`, ",
        "then `u2 ~ normal(m2 + b * (u1 - m1), s2, dim = N)`")
    }
  }
  full <- held[!is.na(held[, 1L]) & !part, , drop = FALSE]
  if (s$dist == "dirichlet" && any(full < 0 | abs(rowSums(full) - 1) > 1e-8)) {
    fail("the fixed rows of `%s` must be probabilities that add up to 1")
  }
  if (s$dist %in% c("wishart", "inv_wishart", "lkj_corr") && nrow(full) > 0L) {
    m <- matrix(full, sqrt(length(full)))
    if (!isTRUE(all.equal(m, t(m))) || inherits(try(chol(m), silent = TRUE), "try-error")) {
      fail("the fixed value of `%s` must be a symmetric positive definite matrix")
    }
    if (s$dist == "lkj_corr" && any(abs(diag(m) - 1) > 1e-8)) fail("the fixed value of `%s` must be a correlation matrix, with 1 on the diagonal")
  }
}

# 沒有「一個元素（一列）一個先驗」的分配：在翻譯之前就停
dsl_check_fix_dist <- function(s) {
  if (s$dist %in% c("ar1", "random_walk")) {
    stop(sprintf(paste0("jaba_model: fix() is not available for %s() (`%s`): every element is the parent of the next one, so a fixed ",
      "element is also in the prior row of the next one. Fix the parameters of the series, or write each time point as its own ",
      "statement, `x2 ~ normal(rho * x1, s)`, with fix() where it is needed"), s$dist, s$name), call. = FALSE)
  }
  if (s$dist == "markov") {
    stop(sprintf(paste0("jaba_model: fix() is not available for markov() (`%s`): the states are summed over, and every state is the ",
      "parent of the next one"), s$name), call. = FALSE)
  }
  if (s$dist == "lkj_corr" && s$as_data) {
    stop(sprintf(paste0("jaba_model: fix(as_data = TRUE) is not available for lkj_corr() (`%s`). Without as_data the matrix is a constant ",
      "of the model"), s$name), call. = FALSE)
  }
}

# 式子 e 裡讀到的變數，只留讀到自由元素的：v、v[i]、v[, k] 對 held 查元素。索引照資料算；算不出來就當成讀到自由元素。
# at：只看先驗的這些列（一個元素一列時固定的位置），n 是列數
dsl_reads_free <- function(e, held, data, at = NULL, n = 0L) {
  if (is.name(e)) {
    v <- as.character(e)
    if (!v %in% names(held)) return(if (nzchar(v)) v)
    free <- is.na(held[[v]]$values)
    if (!is.null(at) && length(free) == n) free <- free[at]
    return(if (any(free)) v)
  }
  if (!is.call(e)) return(NULL)
  if (dsl_is_reducer(e) || identical(e[[1L]], as.name("%*%"))) at <- NULL
  if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
    v <- as.character(e[[2L]])
    idx <- as.list(e)[-(1:2)]
    inner <- unlist(lapply(Filter(Negate(dsl_is_empty), idx), dsl_reads_free, held = held, data = data))
    if (!v %in% names(held)) return(c(v, inner))
    free <- is.na(held[[v]]$values)
    pos <- lapply(idx, \(ix) {
      if (dsl_is_empty(ix)) return(TRUE)
      x <- tryCatch(eval(ix, data, baseenv()), error = \(err) NULL)
      if (!is.numeric(x)) return(NULL)
      if (!is.null(at) && length(x) == n) x[at] else x
    })
    if (any(vapply(pos, is.null, logical(1)))) return(c(v, inner))
    rows <- unique(do.call(cbind, lapply(pos, rep_len, max(lengths(pos)))))
    hit <- any(apply(rows, 1L, \(r) any(do.call(`[`, c(list(free), Map(\(p, i) if (isTRUE(p)) TRUE else i, pos, r))), na.rm = TRUE)))
    return(c(if (hit) v, inner))
  }
  unlist(lapply(as.list(e)[-1L], \(x) if (!dsl_is_empty(x)) dsl_reads_free(x, held, data, at, n)))
}

# 固定元素的先驗讀到的未知數：引數與界限裡的名稱，經過決定性的量往上找，碰到隨機的變數就停。
# 只讀到其他變數固定的元素（s[1]，而 s[1] 是 fix() 給的）時沒有讀到未知數；自己（鏈狀的先驗）不算
dsl_prior_unknowns <- function(s, stmts, held, data) {
  by_name <- stats::setNames(stmts, vapply(stmts, `[[`, "", "name"))
  vals <- held[[s$name]]$values
  by_element <- is.null(dsl_dist_table()[[s$dist]]$out) && length(dim(vals)) < 2L && length(vals) > 1L
  at <- if (by_element) which(!is.na(vals))
  todo <- unique(unlist(lapply(c(s$args, list(s$lower, s$upper)), dsl_reads_free, held = held, data = data, at = at, n = length(vals))))
  seen <- character()
  out <- character()
  while (length(todo) > 0L) {
    v <- todo[1L]
    todo <- todo[-1L]
    if (v %in% seen) next
    seen <- c(seen, v)
    p <- by_name[[v]]
    if (is.null(p)) next
    if (p$kind == "determ") {
      todo <- c(todo, dsl_reads_free(p$value, held, data))
    } else if (v != s$name && (is.null(data[[v]]) || anyNA(data[[v]]))) {
      out <- c(out, v)
    }
  }
  out
}

# $held 的一筆：引擎要印的那一行也在這裡寫好，三個引擎的字就相同
dsl_held_entry <- function(name, h, unknown) {
  n <- length(h$values)
  n_fixed <- sum(!is.na(h$values))
  what <- if (n == 1L) sprintf("the value of `%s`", name) else sprintf("%d of the %d elements of `%s`", n_fixed, n, name)
  par <- paste0("`", unknown, "`", collapse = ", ")
  note <- if (length(unknown) == 0L) {
    sprintf("fix() holds %s. Its prior has no unknown parameters: the fixed values %s, which changes the log posterior by a constant only",
      what, if (h$as_data) "are in the joint density (as_data = TRUE)" else "are not in the joint density")
  } else if (h$as_data) {
    sprintf("fix(as_data = TRUE) holds %s, and the fixed values count as data for %s", what, par)
  } else {
    sprintf("fix() holds %s, and the fixed values do not count as data for %s. fix(as_data = TRUE) counts them", what, par)
  }
  c(h[c("values", "as_data")], list(n = n, n_fixed = n_fixed, unknown = unknown, free_var = h$free_var, data_var = h$data_var, note = note))
}

# print() 用：一個敘述的 fix() 算不算資料；沒有 fix() 是 NULL
dsl_fix_mark <- function(st) {
  if (!is.call(st) || !identical(st[[1L]], as.name("~")) || length(st) != 3L) return(NULL)
  p <- tryCatch(dsl_peel_pipes(st[[3L]], deparse1(st[[2L]])), error = function(err) NULL)
  if (is.null(p$fix)) return(NULL)
  sprintf("`%s` (%s)", deparse1(st[[2L]]),
    if (isTRUE(p$as_data)) "data for the parameters of its prior, as_data = TRUE" else "not data for the parameters of its prior")
}
