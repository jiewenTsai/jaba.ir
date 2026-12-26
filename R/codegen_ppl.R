# 轉譯的 Stan 與 PyMC 輸出端（核心在 codegen_core.R）

j2p_pos_lam <- function(s, data) {
  u <- j2p_const(s$args$u, data); a <- j2p_const(s$args$alpha %||% 0.01, data)
  if (is.null(u) || is.null(a)) j2p_stop("pc_sd(u, alpha) needs constant u and alpha")
  -log(a) / u
}

# 長度 → Stan 裡的尺寸名稱（優先用資料裡同值、而且出現在 dim = 的整數純量）
j2p_size_namer <- function(data, stmts, ctx) {
  dim_syms <- unique(unlist(lapply(stmts, \(s) if (!is.null(s$dim)) all.vars(s$dim))))
  scal <- names(data)[vapply(data, \(x) length(x) == 1L && is.numeric(x) && x == round(x), logical(1))]
  scal <- c(intersect(dim_syms, scal), setdiff(scal, dim_syms))
  extra <- list()
  from_data <- character()
  env <- environment()
  list(
    get = function(L, hint) {
      hit <- scal[vapply(scal, \(nm) data[[nm]] == L, logical(1))]
      if (length(hit)) {
        env$from_data <- union(env$from_data, hit[1])
        return(hit[1])
      }
      old <- names(env$extra)[vapply(env$extra, \(v) v == L, logical(1))]
      if (length(old)) return(old[1])
      nm <- j2p_new_name(ctx, paste0("n_", hint))
      env$extra[[nm]] <- as.integer(L)
      nm
    },
    extra = function() env$extra,
    from_data = function() env$from_data
  )
}

j2p_dim_code <- function(s, data, sizer, hint) {
  if (is.name(s$dim) && !is.null(data[[as.character(s$dim)]])) return(as.character(s$dim))
  d <- j2p_eval_dim(s$dim, data)
  vapply(seq_along(d), \(k) sizer$get(d[k], paste0(hint, k)), "")
}

# ============================== Stan ==============================
jaba_to_stan <- function(model, data, noncentered = TRUE, strict = getOption("jaba.ir.strict", TRUE)) {
  stmts <- j2p_parse(model, data, strict = strict)
  ctx <- new.env()
  ctx$target <- "stan"; ctx$sym <- j2p_symbols(stmts, data); ctx$data <- data
  ctx$taken <- j2p_taken(stmts, data, "stan")
  ctx$stan_int <- character(); ctx$stan_real <- character()
  ctx$need_gather2 <- FALSE; ctx$need_pcm <- FALSE; ctx$need_tppcm <- FALSE
  ctx$need_ald <- FALSE; ctx$need_shash <- FALSE
  ctx$need_pow_prod <- FALSE; ctx$need_pow_prod_mat <- FALSE
  ctx$enum_c_name <- NULL
  ctx$extra_data <- list(); ctx$extra_decls <- character()
  ei <- j2p_enum_info(stmts)
  defer_idx <- if (is.null(ei)) integer() else c(ei$enum_idx, ei$det_idx, ei$obs_idx)
  j2p_check_obs(stmts, ei$obs_idx)
  sizer <- j2p_size_namer(data, stmts, ctx)
  B <- list(par = character(), tpar = character(), model = character(), gq = character(), tdata = character())
  add <- function(block, ...) if (length(..1) > 0L) B[[block]] <<- c(B[[block]], paste0(...))
  E <- function(e) j2p_expr(e, ctx)
  bnd <- function(b) {
    x <- c(if (!is.null(b$lo)) paste0("lower=", b$lo), if (!is.null(b$hi)) paste0("upper=", b$hi))
    if (length(x)) paste0("<", paste(x, collapse = ", "), ">") else ""
  }
  decl <- function(shape, dimc, b = "") {
    if (length(shape$dims) == 0L) return(paste0("real", b))
    if (length(shape$dims) == 1L) return(sprintf("vector%s[%s]", b, dimc[1]))
    sprintf("matrix%s[%s, %s]", b, dimc[1], dimc[2])
  }
  new_name <- function(v) j2p_new_name(ctx, v)
  loop_i <- new_name("i"); loop_k <- new_name("k")
  uses_param <- function(e) any(vapply(j2p_vars(e), \(v) !is.null(ctx$sym[[v]]) && !isTRUE(ctx$sym[[v]]$is_data), logical(1)))
  obs_lengths <- integer()

  stan_dist <- function(s) {
    a <- lapply(s$args, \(x) if (is.null(x)) NULL else E(x)$code)
    switch(s$dist,
      normal = sprintf("normal(%s, %s)", a$mu, a$sigma),
      lognormal = sprintf("lognormal(%s, %s)", a$mu, a$sigma),
      half_normal = sprintf("normal(0, %s)", a$sigma),
      student_t = sprintf("student_t(%s, %s, %s)", a$nu, a$mu, a$sigma),
      exponential = sprintf("exponential(%s)", a$lam),
      pc_sd = sprintf("exponential(%s)", j2p_num(j2p_pos_lam(s, data))),
      gamma = sprintf("gamma(%s, %s)", a$alpha, a$beta),
      inv_gamma = sprintf("inv_gamma(%s, %s)", a$alpha, a$beta),
      double_exponential = sprintf("double_exponential(%s, %s)", a$mu, a$sigma),
      beta = sprintf("beta(%s, %s)", a$alpha, a$beta),
      uniform = sprintf("uniform(%s, %s)", a$lower, a$upper),
      weibull = sprintf("weibull(%s, %s)", a$shape, a$scale),
      logistic = sprintf("logistic(%s, %s)", a$mu, a$s),
      beta_proportion = sprintf("beta_proportion(%s, %s)", a$mu, a$phi),
      bernoulli = if (!is.null(a$logit)) sprintf("bernoulli_logit(%s)", a$logit)
                  else if (!is.null(a$probit)) sprintf("bernoulli(Phi(%s))", a$probit) else sprintf("bernoulli(%s)", a$p),
      binomial = if (!is.null(a$logit)) sprintf("binomial_logit(%s, %s)", sub("^to_vector\\((.*)\\)$", "\\1", a$n), a$logit)
                 else sprintf("binomial(%s, %s)", sub("^to_vector\\((.*)\\)$", "\\1", a$n),
                              if (!is.null(a$probit)) sprintf("Phi(%s)", a$probit) else a$p),
      poisson = if (!is.null(a$log)) sprintf("poisson_log(%s)", a$log) else sprintf("poisson(%s)", a$mu),
      negative_binomial = if (!is.null(a$log)) sprintf("neg_binomial_2_log(%s, %s)", a$log, a$phi)
                          else sprintf("neg_binomial_2(%s, %s)", a$mu, a$phi),
      ordered_logistic = if (is.null(a$scale)) sprintf("ordered_logistic(%s, %s)", a$eta, a$cutpoints)
                         else sprintf("ordered_logistic((%s) / %s, %s / %s)", a$eta, a$scale, a$cutpoints, a$scale),
      ordered_probit = if (is.null(a$scale)) sprintf("ordered_probit(%s, %s)", a$eta, a$cutpoints)
                       else sprintf("ordered_probit((%s) / %s, %s / %s)", a$eta, a$scale, a$cutpoints, a$scale),
      half_flat = NULL,
      flat = NULL,
      j2p_stop("Stan: distribution `", s$dist, "()` is not mapped yet"))
  }
  # target ~ dist(...) 的敘述。n：target 的長度（程式碼），純量是 NULL；flat：target 是矩陣。
  # lower、upper 是截斷：機率 P(lower < x < upper) 含未知數時不是常數，要寫 T[lower, upper]。Stan 只收一個元素的截斷，所以寫成迴圈
  stan_prior <- function(s, target, n = NULL, flat = FALSE) {
    if (flat) {
      target <- sprintf("to_vector(%s)", target)
      s <- j2p_map_args(s, \(e) {
        x <- E(e)
        if (length(x$shape$dims) == 2L) j2p_code(sprintf("to_vector(%s)", x$code), prod(x$shape$dims), j2p_vars(e)) else e
      })
    }
    d <- stan_dist(s)
    if (is.null(d)) return(character())
    if (!j2p_has_bounds(s) || !any(vapply(c(s$args, list(s$lower, s$upper)), uses_param, logical(1)))) {
      return(sprintf("%s ~ %s;", target, d))
    }
    decls <- character()
    s <- j2p_map_args(s, \(e) {
      x <- E(e)
      if (length(x$shape$dims) == 0L) return(e)
      v <- new_name(paste0("each_", s$name))
      decls <<- c(decls, sprintf("  vector[%s] %s = %s;", n, v, x$code))
      j2p_code(sprintf("%s[%s]", v, loop_i), integer(), j2p_vars(e))
    })
    limit <- function(b) if (is.null(b)) "" else E(b)$code
    tail <- sprintf("%s T[%s, %s];", stan_dist(s), limit(s$lower), limit(s$upper))
    if (is.null(n)) return(sprintf("%s ~ %s", target, tail))
    c("{", decls, sprintf("  for (%s in 1:%s) %s[%s] ~ %s", loop_i, n, target, loop_i, tail), "}")
  }

  for (k_st in seq_along(stmts)) {
    if (k_st %in% defer_idx) next
    s <- stmts[[k_st]]
    nm <- s$name
    if (s$role == "determ") {
      r <- E(s$value)
      dimc <- vapply(seq_along(r$shape$dims), \(k) sizer$get(r$shape$dims[k], paste0(nm, k)), "")
      sh <- r$shape; ctx$sym[[nm]] <- list(type = "real", dims = sh$dims)
      line <- sprintf("%s %s = %s;", decl(sh, dimc), nm, r$code)
      if (!uses_param(s$value)) add("tdata", line)
      else if (length(sh$dims) == 1L && sh$dims[1] > 200L) add("model", line)
      else add("tpar", line)
      next
    }
    if (s$role == "obs") {
      if (!is.null(s$mixture)) {
        K_mix <- length(s$mixture$comps)
        obs1 <- s$lhs_vars[1L]
        N_mix <- length(data[[obs1]])
        N_mix_c <- sizer$get(N_mix, obs1)
        w_r <- E(s$mixture$weight)
        w_is_simplex <- is.name(s$mixture$weight) && isTRUE(ctx$sym[[as.character(s$mixture$weight)]]$is_simplex)
        use_scalar_2 <- (K_mix == 2L) && !w_is_simplex &&
          (length(w_r$shape$dims) == 0L || (length(w_r$shape$dims) == 1L && w_r$shape$dims[1] == N_mix && N_mix != 2L))
        decls <- new.env(parent = emptyenv()); decls$lines <- character()
        comp_strs <- vapply(seq_len(K_mix), \(ci) {
          j2p_mix_comp(s$mixture$comps[[ci]], ctx, stan_decls = decls, N_nm = N_mix_c,
                       idx_i = "mix_i", tag = paste0(nm, "_c", ci))
        }, "")
        add("model", "{")
        for (dl in decls$lines) add("model", dl)
        if (use_scalar_2) {
          if (length(w_r$shape$dims) > 0L) {
            add("model", sprintf("  vector[%s] mix_w_%s = %s;", N_mix_c, nm, w_r$code))
            w_el <- sprintf("mix_w_%s[mix_i]", nm)
          } else {
            w_el <- w_r$code
          }
          add("model", sprintf("  for (mix_i in 1:%s) target += log_mix(%s, %s, %s);",
                               N_mix_c, w_el, comp_strs[1], comp_strs[2]))
        } else {
          if (length(w_r$shape$dims) == 1L) {
            add("model", sprintf("  vector[%d] mix_lw_%s = log(%s) - log(sum(%s));", K_mix, nm, w_r$code, w_r$code))
            lw_fn <- function(ci) sprintf("mix_lw_%s[%d]", nm, ci)
          } else {
            add("model", sprintf("  matrix[%s, %d] mix_w_%s = %s;", N_mix_c, K_mix, nm, w_r$code))
            lw_fn <- function(ci) sprintf("(log(mix_w_%s[mix_i, %d]) - log(sum(mix_w_%s[mix_i, :])))", nm, ci, nm)
          }
          add("model", sprintf("  for (mix_i in 1:%s) {", N_mix_c))
          add("model", sprintf("    vector[%d] mix_lps_%s;", K_mix, nm))
          for (ci in seq_len(K_mix)) {
            add("model", sprintf("    mix_lps_%s[%d] = %s + %s;", nm, ci, lw_fn(ci), comp_strs[ci]))
          }
          add("model", sprintf("    target += log_sum_exp(mix_lps_%s);", nm))
          add("model", "  }")
        }
        add("model", "}")
        next
      }
      if (identical(s$dist, "loglik")) {
        ll_r <- E(s$args$ll)
        if (length(ll_r$shape$dims) > 0L) {
          add("model", sprintf("target += sum(%s);", ll_r$code))
        } else {
          add("model", sprintf("target += %s;", ll_r$code))
        }
        next
      }
      sh <- ctx$sym[[nm]]
      N_nm <- if (length(sh$dims) > 0L) sizer$get(sh$dims[1], nm) else NULL
      if (!is.null(s$censor)) {
        ctx$stan_real <- union(ctx$stan_real, nm)
        c_dists <- c("normal", "lognormal", "weibull", "exponential", "gamma", "student_t", "logistic")
        if (!(s$dist %in% c_dists)) {
          j2p_stop("Stan: censor() is not mapped for `", s$dist, "()` yet")
        }
        arg_order <- switch(s$dist,
          normal = c("mu", "sigma"),
          lognormal = c("mu", "sigma"),
          weibull = c("shape", "scale"),
          exponential = c("lam"),
          gamma = c("alpha", "beta"),
          student_t = c("nu", "mu", "sigma"),
          logistic = c("mu", "s")
        )
        decls <- character()
        pargs <- character()
        for (an in arg_order) {
          ar <- E(s$args[[an]])
          if (length(ar$shape$dims) > 0L) {
            vn <- paste0(an, "_", nm)
            decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, ar$code))
            pargs <- c(pargs, sprintf("%s[i]", vn))
          } else {
            pargs <- c(pargs, ar$code)
          }
        }
        pstr <- paste(pargs, collapse = ", ")
        lo_code <- NULL; hi_code <- NULL
        if (!is.null(s$censor$lower)) {
          lr <- E(s$censor$lower)
          if (length(lr$shape$dims) > 0L) {
            vn <- paste0("lo_", nm)
            decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, lr$code))
            lo_code <- sprintf("%s[i]", vn)
          } else {
            lo_code <- lr$code
          }
        }
        if (!is.null(s$censor$upper)) {
          hr <- E(s$censor$upper)
          if (length(hr$shape$dims) > 0L) {
            vn <- paste0("hi_", nm)
            decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, hr$code))
            hi_code <- sprintf("%s[i]", vn)
          } else {
            hi_code <- hr$code
          }
        }
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) {", N_nm))
        if (!is.null(lo_code) && !is.null(hi_code)) {
          add("model", sprintf("    if (%s[i] <= %s) target += %s_lcdf(%s | %s);", nm, lo_code, s$dist, lo_code, pstr))
          add("model", sprintf("    else if (%s[i] >= %s) target += %s_lccdf(%s | %s);", nm, hi_code, s$dist, hi_code, pstr))
          add("model", sprintf("    else target += %s_lpdf(%s[i] | %s);", s$dist, nm, pstr))
        } else if (!is.null(hi_code)) {
          add("model", sprintf("    if (%s[i] >= %s) target += %s_lccdf(%s | %s);", nm, hi_code, s$dist, hi_code, pstr))
          add("model", sprintf("    else target += %s_lpdf(%s[i] | %s);", s$dist, nm, pstr))
        } else {
          add("model", sprintf("    if (%s[i] <= %s) target += %s_lcdf(%s | %s);", nm, lo_code, s$dist, lo_code, pstr))
          add("model", sprintf("    else target += %s_lpdf(%s[i] | %s);", s$dist, nm, pstr))
        }
        add("model", "  }")
        add("model", "}")
        next
      }
      if (identical(s$dist, "partial_credit")) {
        ctx$stan_int <- union(ctx$stan_int, nm)
        eta_r <- E(s$args$eta)
        steps_e <- s$args$steps
        disc_e <- s$args$disc
        steps_sliced <- is.call(steps_e) && identical(steps_e[[1]], as.name("[")) &&
          length(steps_e) == 4L && is.name(steps_e[[2]]) &&
          is.symbol(steps_e[[4]]) && !nzchar(as.character(steps_e[[4]]))
        disc_sliced <- !is.null(disc_e) && is.call(disc_e) && identical(disc_e[[1]], as.name("[")) &&
          length(disc_e) == 4L && is.name(disc_e[[2]]) &&
          is.symbol(disc_e[[4]]) && !nzchar(as.character(disc_e[[4]]))
        decls <- character()
        if (length(eta_r$shape$dims) > 0L) {
          decls <- c(decls, sprintf("  vector[%s] eta_%s = %s;", N_nm, nm, eta_r$code))
          eta_el <- sprintf("eta_%s[i]", nm)
        } else {
          eta_el <- eta_r$code
        }
        if (steps_sliced) {
          s_idx <- j2p_expr(steps_e[[3]], ctx, index_ctx = TRUE)
          steps_el <- sprintf("%s[%s[i], :]", as.character(steps_e[[2]]), s_idx$code)
        } else {
          steps_el <- sprintf("to_row_vector(%s)", E(steps_e)$code)
        }
        if (disc_sliced) {
          ctx$need_tppcm <- TRUE
          d_idx <- j2p_expr(disc_e[[3]], ctx, index_ctx = TRUE)
          disc_el <- sprintf("%s[%s[i], :]", as.character(disc_e[[2]]), d_idx$code)
          call_fn <- sprintf("tppcm_logits(%s, %s, %s)", eta_el, steps_el, disc_el)
        } else {
          ctx$need_pcm <- TRUE
          if (is.null(disc_e)) {
            disc_el <- "1.0"
          } else {
            disc_r <- E(disc_e)
            if (length(disc_r$shape$dims) > 0L) {
              decls <- c(decls, sprintf("  vector[%s] disc_%s = %s;", N_nm, nm, disc_r$code))
              disc_el <- sprintf("disc_%s[i]", nm)
            } else {
              disc_el <- disc_r$code
            }
          }
          call_fn <- sprintf("pcm_logits(%s, %s, %s)", eta_el, steps_el, disc_el)
        }
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) %s[i] ~ categorical_logit(%s);", N_nm, nm, call_fn))
        add("model", "}")
        next
      }
      if (identical(s$dist, "zero_inflated_poisson")) {
        ctx$stan_int <- union(ctx$stan_int, nm)
        use_log <- !is.null(s$args$log)
        rate_r <- E(if (use_log) s$args$log else s$args$mu)
        zi_r <- E(s$args$zi)
        decls <- character()
        if (length(rate_r$shape$dims) > 0L) {
          vn <- paste0(if (use_log) "lp_" else "mu_", nm)
          decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, rate_r$code))
          rate_el <- sprintf("%s[i]", vn)
        } else {
          rate_el <- rate_r$code
        }
        if (length(zi_r$shape$dims) > 0L) {
          vn <- paste0("zi_", nm)
          decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, zi_r$code))
          zi_el <- sprintf("%s[i]", vn)
        } else {
          zi_el <- zi_r$code
        }
        lpmf <- if (use_log) "poisson_log_lpmf" else "poisson_lpmf"
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) {", N_nm))
        add("model", sprintf("    if (%s[i] == 0) target += log_sum_exp(log(%s), log1m(%s) + %s(0 | %s));", nm, zi_el, zi_el, lpmf, rate_el))
        add("model", sprintf("    else target += log1m(%s) + %s(%s[i] | %s);", zi_el, lpmf, nm, rate_el))
        add("model", "  }")
        add("model", "}")
        next
      }
      if (identical(s$dist, "asymmetric_laplace")) {
        ctx$stan_real <- union(ctx$stan_real, nm)
        ctx$need_ald <- TRUE
        decls <- character(); pargs <- character()
        for (an in c("mu", "sigma", "p")) {
          ar <- E(s$args[[an]])
          if (length(ar$shape$dims) > 0L) {
            vn <- paste0(an, "_", nm)
            decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, ar$code))
            pargs <- c(pargs, sprintf("%s[i]", vn))
          } else {
            pargs <- c(pargs, ar$code)
          }
        }
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) target += ald_elem_lp(%s[i], %s);", N_nm, nm, paste(pargs, collapse = ", ")))
        add("model", "}")
        next
      }
      if (identical(s$dist, "shash")) {
        ctx$stan_real <- union(ctx$stan_real, nm)
        ctx$need_shash <- TRUE
        decls <- character(); pargs <- character()
        sh_defs <- list(mu = NULL, sigma = NULL, skew = "0.0", tail = "1.0")
        for (an in names(sh_defs)) {
          if (is.null(s$args[[an]])) {
            pargs <- c(pargs, sh_defs[[an]])
          } else {
            ar <- E(s$args[[an]])
            if (length(ar$shape$dims) > 0L) {
              vn <- paste0(an, "_", nm)
              decls <- c(decls, sprintf("  vector[%s] %s = %s;", N_nm, vn, ar$code))
              pargs <- c(pargs, sprintf("%s[i]", vn))
            } else {
              pargs <- c(pargs, ar$code)
            }
          }
        }
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) target += shash_elem_lp(%s[i], %s);", N_nm, nm, paste(pargs, collapse = ", ")))
        add("model", "}")
        next
      }
      if (identical(s$dist, "categorical")) {
        ctx$stan_int <- union(ctx$stan_int, nm)
        use_logit <- !is.null(s$args$logit)
        pr <- E(if (use_logit) s$args$logit else s$args$p)
        stan_cat <- if (use_logit) "categorical_logit" else "categorical"
        if (length(pr$shape$dims) == 2L) {
          Kc <- sizer$get(pr$shape$dims[2], paste0(nm, "_k"))
          add("model", "{")
          add("model", sprintf("  matrix[%s, %s] %s_%s = %s;", N_nm, Kc, if (use_logit) "logits" else "probs", nm, pr$code))
          add("model", sprintf("  for (i in 1:%s) %s[i] ~ %s(%s_%s[i, :]');", N_nm, nm, stan_cat, if (use_logit) "logits" else "probs", nm))
          add("model", "}")
        } else {
          add("model", sprintf("%s ~ %s(%s);", nm, stan_cat, pr$code))
        }
        next
      }
      discrete <- s$dist %in% c("bernoulli", "binomial", "poisson", "negative_binomial", "ordered_logistic", "ordered_probit")
      if (discrete) ctx$stan_int <- union(ctx$stan_int, nm) else ctx$stan_real <- union(ctx$stan_real, nm)
      # 若 ordered_logistic/probit 的切點是普通 matrix（未加 |> ordered(axis=2)）或有向量 scale，
      # 改寫成逐列迴圈
      cp <- s$args$cutpoints
      cp_is_mat <- FALSE
      if (s$dist %in% c("ordered_logistic", "ordered_probit")) {
        cp_r_chk <- tryCatch(E(cp), error = \(e) NULL)
        cp_is_mat <- !is.null(cp_r_chk) && length(cp_r_chk$shape$dims) == 2L &&
          !(is.call(cp) && identical(cp[[1]], as.name("[")) && is.name(cp[[2]]) &&
            isTRUE(ctx$sym[[as.character(cp[[2]])]]$rows_array))
        sc_r_chk <- if (is.null(s$args$scale)) NULL else tryCatch(E(s$args$scale), error = \(e) NULL)
        sc_is_vec <- !is.null(sc_r_chk) && length(sc_r_chk$shape$dims) > 0L
      } else {
        sc_is_vec <- FALSE
      }
      if (cp_is_mat || sc_is_vec) {
        eta_r <- E(s$args$eta)
        cp_r <- E(cp)
        sc_r <- if (is.null(s$args$scale)) NULL else E(s$args$scale)
        decls <- character()
        if (length(eta_r$shape$dims) > 0L) {
          decls <- c(decls, sprintf("  vector[%s] eta_%s = %s;", N_nm, nm, eta_r$code))
          eta_el <- sprintf("eta_%s[i]", nm)
        } else {
          eta_el <- eta_r$code
        }
        if (cp_is_mat) {
          Kc <- sizer$get(cp_r$shape$dims[2], paste0(nm, "_kc"))
          decls <- c(decls, sprintf("  matrix[%s, %s] cp_%s = %s;", N_nm, Kc, nm, cp_r$code))
          cp_el <- sprintf("cp_%s[i, :]'", nm)
        } else {
          cp_el <- cp_r$code
        }
        if (!is.null(sc_r)) {
          if (length(sc_r$shape$dims) > 0L) {
            decls <- c(decls, sprintf("  vector[%s] sc_%s = %s;", N_nm, nm, sc_r$code))
            sc_el <- sprintf("sc_%s[i]", nm)
          } else {
            sc_el <- sc_r$code
          }
          eta_el <- sprintf("(%s) / %s", eta_el, sc_el)
          cp_el <- sprintf("(%s) / %s", cp_el, sc_el)
        }
        add("model", "{")
        for (dl in decls) add("model", dl)
        add("model", sprintf("  for (i in 1:%s) %s[i] ~ %s(%s, %s);", N_nm, nm, s$dist, eta_el, cp_el))
        add("model", "}")
      } else {
        add("model", stan_prior(s, nm, N_nm))
      }
      next
    }
    # ---- 參數 ----
    sh <- j2p_param_shape(s, data, ctx$sym)
    if (s$dist == "lkj_corr") {
      K <- j2p_dim_code(s, data, sizer, nm)
      L_nm <- new_name(paste0("L_", nm))
      add("par", sprintf("cholesky_factor_corr[%s] %s;", K, L_nm))
      add("model", sprintf("%s ~ lkj_corr_cholesky(%s);", L_nm, E(s$args$eta)$code))
      add("tpar", sprintf("corr_matrix[%s] %s = multiply_lower_tri_self_transpose(%s);", K, nm, L_nm))
      ctx$sym[[nm]] <- c(sh, list(chol = L_nm))
      next
    }
    if (s$dist %in% c("inv_wishart", "wishart")) {
      Kc <- sizer$get(sh$dims[1], paste0(nm, "_k"))
      add("par", sprintf("cov_matrix[%s] %s;", Kc, nm))
      add("model", sprintf("%s ~ %s(%s, %s);", nm, s$dist, E(s$args$nu)$code, E(s$args$Sigma)$code))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "dirichlet") {
      alpha_r <- E(s$args$alpha)
      Kc <- sizer$get(sh$dims[length(sh$dims)], paste0(nm, "_k"))
      sh$is_simplex <- TRUE
      if (length(sh$dims) == 1L) {
        add("par", sprintf("simplex[%s] %s;", Kc, nm))
        add("model", sprintf("%s ~ dirichlet(%s);", nm, alpha_r$code))
      } else if (length(sh$dims) == 2L) {
        Mc <- sizer$get(sh$dims[1], paste0(nm, "1"))
        add("par", sprintf("array[%s] simplex[%s] %s;", Mc, Kc, nm))
        add("model", sprintf("for (r in 1:%s) %s[r] ~ dirichlet(%s);", Mc, nm, alpha_r$code))
        sh$rows_array <- TRUE
      } else if (length(sh$dims) == 3L) {
        M1c <- sizer$get(sh$dims[1], paste0(nm, "1"))
        M2c <- sizer$get(sh$dims[2], paste0(nm, "2"))
        add("par", sprintf("array[%s, %s] simplex[%s] %s;", M1c, M2c, Kc, nm))
        add("model", sprintf("for (r1 in 1:%s) for (r2 in 1:%s) %s[r1, r2] ~ dirichlet(%s);", M1c, M2c, nm, alpha_r$code))
        sh$array3d <- TRUE
      } else {
        j2p_stop("dirichlet() on `", nm, "` supports up to 3 dims")
      }
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "ar1") {
      Tc <- j2p_dim_code(s, data, sizer, nm)[1]
      rho_c <- E(s$args$rho)$code
      sg_c <- E(s$args$sigma)$code
      add("par", sprintf("vector[%s] %s;", Tc, nm))
      add("model", sprintf("%s[1] ~ normal(0.0, %s / sqrt(1.0 - square(%s)));", nm, sg_c, rho_c))
      add("model", sprintf("%s[2:%s] ~ normal(%s * %s[1:(%s - 1)], %s);", nm, Tc, rho_c, nm, Tc, sg_c))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "random_walk") {
      Tc <- j2p_dim_code(s, data, sizer, nm)[1]
      sg_c <- E(s$args$sigma)$code
      isg_c <- E(s$args$init_sigma)$code
      add("par", sprintf("vector[%s] %s;", Tc, nm))
      add("model", sprintf("%s[1] ~ normal(0.0, %s);", nm, isg_c))
      add("model", sprintf("%s[2:%s] ~ normal(%s[1:(%s - 1)], %s);", nm, Tc, nm, Tc, sg_c))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "multi_normal") {
      mu <- E(s$args$mu)$code
      chol <- if (!is.null(s$args$corr)) {
        cr <- as.character(s$args$corr)
        Lc <- ctx$sym[[cr]]$chol %||% sprintf("cholesky_decompose(%s)", cr)
        sprintf("diag_pre_multiply(%s, %s)", E(s$args$sd)$code, Lc)
      } else if (!is.null(s$args$cov)) {
        cv <- s$args$cov
        if (is.name(cv) && !is.null(ctx$sym[[as.character(cv)]]$chol)) ctx$sym[[as.character(cv)]]$chol
        else sprintf("cholesky_decompose(%s)", E(cv)$code)
      }
      else j2p_stop("multi_normal(prec =) is not supported yet")
      if (length(sh$dims) == 1L) {
        add("par", sprintf("vector[%s] %s;", sizer$get(sh$dims, nm), nm))
        add("model", sprintf("%s ~ multi_normal_cholesky(%s, %s);", nm, mu, chol))
        ctx$sym[[nm]] <- sh; next
      }
      Nc <- if (is.name(s$dim)) as.character(s$dim) else sizer$get(sh$dims[1], paste0(nm, "1"))
      Kc <- sizer$get(sh$dims[2], paste0(nm, "2"))
      if (j2p_noncenter(s, ctx$sym, noncentered)) {
        z_nm <- new_name(paste0("z_", nm))
        add("par", sprintf("matrix[%s, %s] %s;", Nc, Kc, z_nm))
        add("tpar", sprintf("matrix[%s, %s] %s = rep_matrix(%s', %s) + %s * (%s)';", Nc, Kc, nm, mu, Nc, z_nm, chol))
        add("model", sprintf("to_vector(%s) ~ std_normal();", z_nm))
      } else {
        add("par", sprintf("matrix[%s, %s] %s;", Nc, Kc, nm))
        add("model", sprintf("for (n in 1:%s) %s[n] ~ multi_normal_cholesky(%s, %s);", Nc, nm, mu, chol))
      }
      ctx$sym[[nm]] <- sh; next
    }
    dimc <- if (length(sh$dims)) j2p_dim_code(s, data, sizer, nm) else character()
    discrete <- s$dist %in% c("bernoulli", "binomial", "poisson", "negative_binomial", "zero_inflated_poisson", "categorical",
      "ordered_logistic", "ordered_probit")
    ft <- if (!is.null(s$fix) || !is.null(s$tie)) j2p_fix_tie_spec(s, sh, data)
    if (discrete && (is.null(ft) || ft$n_free > 0L || !is.null(ft$held_idx))) {
      j2p_stop("Stan has no discrete parameters: `", nm, " ~ ", s$dist, "()`. Sum it out with |> enumerate() (categorical, Bernoulli), ",
        "or, when all its values are known, give them in `data`")
    }
    if (!is.null(s$ordered)) {
      j2p_check_ordered(s, sh, data)
      # 分配本身只在正數上（half_normal、gamma）時，遞增的向量也只能是正的
      b <- j2p_bounds(s, ctx)
      if (!is.null(b$hi)) j2p_stop("Stan: ordered() on `", nm, " ~ ", s$dist, "()` is not written, because its values have an upper limit")
      ord <- if (is.null(b$lo)) "ordered" else "positive_ordered"
      if (length(sh$dims) == 1L) {
        add("par", sprintf("%s[%s] %s;", ord, dimc[1], nm))
        add("model", sprintf("%s ~ %s;", nm, stan_dist(s)))
      } else if (length(sh$dims) == 2L) {
        add("par", sprintf("array[%s] %s[%s] %s;", dimc[1], ord, dimc[2], nm))
        add("model", sprintf("for (r in 1:%s) %s[r] ~ %s;", dimc[1], nm, stan_dist(s)))
        sh$rows_array <- TRUE
      } else j2p_stop("ordered() on `", nm, "` needs 1 or 2 dims")
      ctx$sym[[nm]] <- sh; next
    }
    if (!is.null(ft)) {
      two <- length(ft$dims) == 2L
      # 資料裡一個整數（n）或一條長度 n 的向量
      give_n <- function(v, x) {
        v <- new_name(v)
        ctx$extra_data[[v]] <- x
        ctx$extra_decls <- c(ctx$extra_decls, sprintf("int<lower=0> %s;", v))
        v
      }
      give <- function(v, x, n, type = "array[%s] int %s;") {
        v <- new_name(v)
        ctx$extra_data[[v]] <- as.array(x)
        ctx$extra_decls <- c(ctx$extra_decls, sprintf(type, n, v))
        v
      }
      # 位置 pos 的索引，每軸一條
      give_index <- function(pos, tag, n) {
        if (!two) return(give(paste0(nm, "_", tag, "_idx"), pos, n))
        rc <- arrayInd(pos, ft$dims)
        c(give(paste0(nm, "_", tag, "_r"), rc[, 1L], n), give(paste0(nm, "_", tag, "_c"), rc[, 2L], n))
      }
      # fix(as_data = TRUE)：固定值是先驗的觀測值
      if (!is.null(ft$held_idx)) {
        hn_nm <- give_n(paste0("n_held_", nm), length(ft$held_idx))
        at <- give_index(ft$held_idx, "held", hn_nm)
        hv_nm <- give(paste0(nm, "_fixed"), ft$held_val, hn_nm, "vector[%s] %s;")
        add("model", stan_prior(j2p_args_at(s, ctx, ft, at, ft$has_tie), hv_nm, hn_nm))
      }
      # 全部自由的純量：fix(NA)
      if (ft$scalar && ft$n_free > 0L) {
        add("par", sprintf("real%s %s;", bnd(j2p_bounds(s, ctx)), nm))
        add("model", stan_prior(s, nm))
        ctx$sym[[nm]] <- sh
        next
      }
      fv_nm <- new_name(paste0(nm, "_fix_val"))
      ctx$extra_data[[fv_nm]] <- ft$fix_val
      ctx$extra_decls <- c(ctx$extra_decls, sprintf("%s %s;", decl(sh, dimc), fv_nm))
      add("tpar", sprintf("%s %s = %s;", decl(sh, dimc), nm, fv_nm))
      if (ft$n_free > 0L) {
        free_nm <- new_name(paste0(nm, "_free"))
        nf_nm <- give_n(paste0("n_free_", nm), ft$n_free)
        nfill_nm <- if (ft$has_tie) give_n(paste0("n_fill_", nm), ft$n_fill) else nf_nm
        at <- give_index(ft$free_pos, "free", nfill_nm)
        rhs_free <- if (ft$has_tie) sprintf("%s[%s[%s]]", free_nm, give(paste0(nm, "_src_idx"), ft$src_idx, nfill_nm), loop_k) else sprintf("%s[%s]", free_nm, loop_k)
        s_free <- j2p_args_at(s, ctx, ft, at, ft$has_tie)
        add("par", sprintf("vector%s[%s] %s;", bnd(j2p_bounds(s_free, ctx)), nf_nm, free_nm))
        add("tpar", sprintf("for (%s in 1:%s) %s[%s] = %s;", loop_k, nfill_nm, nm, paste0(at, "[", loop_k, "]", collapse = ", "), rhs_free))
        add("model", stan_prior(s_free, free_nm, nf_nm))
      }
      ctx$sym[[nm]] <- sh
      next
    }
    s <- j2p_matrix_args(s, ctx, sh)
    if (j2p_noncenter(s, ctx$sym, noncentered)) {
      mu <- E(s$args$mu); sg <- E(s$args$sigma)
      op <- if (length(sg$shape$dims) > 0L) ".*" else "*"
      z_nm <- new_name(paste0("z_", nm))
      add("par", sprintf("%s %s;", decl(sh, dimc), z_nm))
      add("tpar", sprintf("%s %s = %s + %s %s %s;", decl(sh, dimc), nm, mu$code, sg$code, op, z_nm))
      add("model", sprintf("%s ~ std_normal();", if (length(sh$dims) == 2L) sprintf("to_vector(%s)", z_nm) else z_nm))
      ctx$sym[[nm]] <- sh; next
    }
    add("par", sprintf("%s %s;", decl(sh, dimc, bnd(j2p_bounds(s, ctx))), nm))
    add("model", stan_prior(s, nm, if (length(dimc) > 0L) paste(dimc, collapse = " * "), flat = length(sh$dims) == 2L))
    ctx$sym[[nm]] <- sh
  }

  # ---- 離散潛在變數 |> enumerate() 的精確邊際化（單一、多重笛卡兒積、以及 markov 前向演算法） ----
  if (!is.null(ei) && identical(ei$mode, "markov")) {
    es <- ei$enum_s
    z_nm <- ei$z_nm
    dims_e <- j2p_eval_dim(es$dim, data)
    is_panel <- length(dims_e) == 2L
    N_u <- if (is_panel) as.integer(dims_e[1]) else 1L
    T_len <- as.integer(dims_e[length(dims_e)])
    init_nm <- as.character(es$args$init)
    trans_nm <- as.character(es$args$trans)
    init_d <- ctx$sym[[init_nm]]$dims
    trans_d <- ctx$sym[[trans_nm]]$dims
    K <- as.integer(init_d[length(init_d)])
    init_varies <- length(init_d) == 2L
    trans_static <- length(trans_d) == 2L
    c_sym <- paste0("hmm_c_", z_nm)
    add("model", "{")
    add("model", sprintf("  array[%d, %d] row_vector[%d] hmm_emit_%s;", N_u, T_len, K, z_nm))
    add("model", sprintf("  for (hmm_u in 1:%d) for (hmm_t in 1:%d) hmm_emit_%s[hmm_u, hmm_t] = rep_row_vector(0.0, %d);",
                         N_u, T_len, z_nm, K))
    add("model", sprintf("  for (%s in 1:%d) {", c_sym, K))
    ut_env <- new.env(parent = emptyenv()); ut_env$u_expr <- NULL; ut_env$t_expr <- NULL
    ctx$enum_c_names <- c_sym
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      val_sub <- j2p_markov_subst(ds$value, z_nm, c_sym, ut_env, is_panel)
      dr <- E(val_sub)
      d_dimc <- vapply(seq_along(dr$shape$dims), \(dk) sizer$get(dr$shape$dims[dk], paste0(ds$name, dk)), "")
      add("model", sprintf("    %s %s = %s;", decl(dr$shape, d_dimc), ds$name, dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]
      onm <- os$name
      osh <- ctx$sym[[onm]]
      N_obs_c <- sizer$get(osh$dims[1], onm)
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else j2p_markov_subst(a, z_nm, c_sym, ut_env, is_panel))
      u_el <- if (!is_panel) "1" else sprintf("%s[hmm_io]", j2p_expr(ut_env$u_expr, ctx, index_ctx = TRUE)$code)
      t_el <- if (is.null(ut_env$t_expr)) "hmm_io" else sprintf("%s[hmm_io]", j2p_expr(ut_env$t_expr, ctx, index_ctx = TRUE)$code)
      discrete_o <- os$dist %in% c("bernoulli", "binomial", "poisson", "negative_binomial", "ordered_logistic", "ordered_probit", "categorical")
      if (discrete_o) ctx$stan_int <- union(ctx$stan_int, onm) else ctx$stan_real <- union(ctx$stan_real, onm)
      bind_h <- function(nm_a, expr_a) {
        ar <- E(expr_a)
        if (length(ar$shape$dims) > 0L) {
          vn <- paste0("hmm_", nm_a, "_", onm)
          add("model", sprintf("    vector[%s] %s = %s;", N_obs_c, vn, ar$code))
          sprintf("%s[hmm_io]", vn)
        } else {
          ar$code
        }
      }
      tgt_acc <- sprintf("hmm_emit_%s[%s, %s][%s]", z_nm, u_el, t_el, c_sym)
      if (os$dist == "normal") {
        mu_e <- bind_h("mu", args_sub$mu); sg_e <- bind_h("sg", args_sub$sigma)
        add("model", sprintf("    for (hmm_io in 1:%s) %s += normal_lpdf(%s[hmm_io] | %s, %s);", N_obs_c, tgt_acc, onm, mu_e, sg_e))
      } else if (os$dist == "bernoulli") {
        if (!is.null(args_sub$logit)) {
          lp_e <- bind_h("lg", args_sub$logit)
          add("model", sprintf("    for (hmm_io in 1:%s) %s += bernoulli_logit_lpmf(%s[hmm_io] | %s);", N_obs_c, tgt_acc, onm, lp_e))
        } else if (!is.null(args_sub$probit)) {
          pb_e <- bind_h("pb", args_sub$probit)
          add("model", sprintf("    for (hmm_io in 1:%s) %s += bernoulli_lpmf(%s[hmm_io] | Phi(%s));", N_obs_c, tgt_acc, onm, pb_e))
        } else {
          pr_e <- bind_h("pr", args_sub$p)
          add("model", sprintf("    for (hmm_io in 1:%s) %s += bernoulli_lpmf(%s[hmm_io] | %s);", N_obs_c, tgt_acc, onm, pr_e))
        }
      } else if (os$dist == "poisson") {
        if (!is.null(args_sub$log)) {
          lp_e <- bind_h("lp", args_sub$log)
          add("model", sprintf("    for (hmm_io in 1:%s) %s += poisson_log_lpmf(%s[hmm_io] | %s);", N_obs_c, tgt_acc, onm, lp_e))
        } else {
          mu_e <- bind_h("mu", args_sub$mu)
          add("model", sprintf("    for (hmm_io in 1:%s) %s += poisson_lpmf(%s[hmm_io] | %s);", N_obs_c, tgt_acc, onm, mu_e))
        }
      } else {
        j2p_stop("Stan markov(): observation distribution `", os$dist, "()` is not supported yet")
      }
    }
    ctx$enum_c_names <- NULL
    add("model", "  }")
    if (init_varies) {
      add("model", sprintf("  matrix[%d, %d] hmm_linit_%s;", N_u, K, z_nm))
      add("model", sprintf("  for (hmm_u in 1:%d) {", N_u))
      add("model", sprintf("    for (hmm_k in 1:%d) hmm_linit_%s[hmm_u, hmm_k] = log(%s[hmm_u, hmm_k]);", K, z_nm, init_nm))
      add("model", sprintf("    hmm_linit_%s[hmm_u, :] -= log_sum_exp(hmm_linit_%s[hmm_u, :]);", z_nm, z_nm))
      add("model", "  }")
      linit_u <- sprintf("hmm_linit_%s[hmm_u, :]", z_nm)
    } else {
      add("model", sprintf("  row_vector[%d] hmm_linit_%s = to_row_vector(log(%s) - log(sum(%s)));", K, z_nm, init_nm, init_nm))
      linit_u <- sprintf("hmm_linit_%s", z_nm)
    }
    if (trans_static) {
      add("model", sprintf("  matrix[%d, %d] hmm_lP_%s;", K, K, z_nm))
      add("model", sprintf("  for (hmm_j in 1:%d) {", K))
      add("model", sprintf("    for (hmm_k in 1:%d) hmm_lP_%s[hmm_j, hmm_k] = log(%s[hmm_j, hmm_k]);", K, z_nm, trans_nm))
      add("model", sprintf("    hmm_lP_%s[hmm_j, :] -= log_sum_exp(hmm_lP_%s[hmm_j, :]);", z_nm, z_nm))
      add("model", "  }")
      lP_col <- sprintf("hmm_lP_%s[:, hmm_k]", z_nm)
    } else {
      add("model", sprintf("  array[%d] matrix[%d, %d] hmm_lP_%s;", T_len - 1L, K, K, z_nm))
      add("model", sprintf("  for (hmm_s in 1:%d) for (hmm_j in 1:%d) {", T_len - 1L, K))
      add("model", sprintf("    for (hmm_k in 1:%d) hmm_lP_%s[hmm_s][hmm_j, hmm_k] = log(%s[hmm_s, hmm_j, hmm_k]);", K, z_nm, trans_nm))
      add("model", sprintf("    hmm_lP_%s[hmm_s][hmm_j, :] -= log_sum_exp(hmm_lP_%s[hmm_s][hmm_j, :]);", z_nm, z_nm))
      add("model", "  }")
      lP_col <- sprintf("hmm_lP_%s[hmm_t - 1][:, hmm_k]", z_nm)
    }
    add("model", sprintf("  for (hmm_u in 1:%d) {", N_u))
    add("model", sprintf("    row_vector[%d] hmm_a = %s + hmm_emit_%s[hmm_u, 1];", K, linit_u, z_nm))
    add("model", sprintf("    for (hmm_t in 2:%d) {", T_len))
    add("model", sprintf("      row_vector[%d] hmm_an;", K))
    add("model", sprintf("      for (hmm_k in 1:%d) hmm_an[hmm_k] = hmm_emit_%s[hmm_u, hmm_t][hmm_k] + log_sum_exp(hmm_a' + %s);",
                         K, z_nm, lP_col))
    add("model", "      hmm_a = hmm_an;")
    add("model", "    }")
    add("model", "    target += log_sum_exp(hmm_a);")
    add("model", "  }")
    add("model", "}")
  } else if (!is.null(ei) && length(ei$enum_ss) >= 2L) {
    # 多個獨立 |> enumerate() 變數：展開為笛卡兒積（上限 C_tot <= 64）
    ess <- ei$enum_ss
    M_e <- length(ess)
    z_nms <- ei$z_nms
    N_u <- as.integer(j2p_eval_dim(ess[[1L]]$dim, data)[1L])
    Nu_c <- if (is.name(ess[[1L]]$dim)) as.character(ess[[1L]]$dim) else sizer$get(N_u, "enum_n")
    Cs <- integer(M_e)
    cinfos <- vector("list", M_e)
    for (m in seq_len(M_e)) {
      es <- ess[[m]]
      dm <- j2p_eval_dim(es$dim, data)
      if (as.integer(dm[1L]) != N_u) j2p_stop("multiple enumerate() variables must share the same unit count N")
      if (identical(es$dist, "bernoulli")) {
        if (length(dm) != 2L) j2p_stop("enumerate(bernoulli()) expects 2D dim = c(N, K)")
        K_m <- as.integer(dm[2L])
        if (K_m > 6L) j2p_stop("enumerate(bernoulli()) K = ", K_m, " too large")
        Cs[m] <- as.integer(2L^K_m)
        sts <- as.matrix(expand.grid(rep(list(0:1), K_m))); dimnames(sts) <- NULL; storage.mode(sts) <- "integer"
        st_nm <- paste0("enum_states_", es$name)
        ctx$extra_data[[st_nm]] <- sts
        ctx$extra_decls <- c(ctx$extra_decls, sprintf("array[%d, %d] int %s;", Cs[m], K_m, st_nm))
        cinfos[[m]] <- list(dist = "bernoulli", K = K_m, st_nm = st_nm)
      } else {
        ci <- j2p_enum_cat_info(es, ctx$sym, data)
        Cs[m] <- as.integer(ci$C)
        cinfos[[m]] <- c(list(dist = "categorical"), ci)
      }
    }
    C_tot <- as.integer(prod(Cs))
    if (C_tot > 64L) j2p_stop("Cartesian product of enumerate() states (", C_tot, ") exceeds limit 64")
    combo <- as.matrix(expand.grid(lapply(Cs, seq_len))); dimnames(combo) <- NULL; storage.mode(combo) <- "integer"
    ctx$extra_data[["enum_combo"]] <- combo
    ctx$extra_decls <- c(ctx$extra_decls, sprintf("array[%d, %d] int enum_combo;", C_tot, M_e))
    add("model", "{")
    add("model", sprintf("  matrix[%s, %d] enum_lp_all;", Nu_c, C_tot))
    for (m in seq_len(M_e)) {
      es <- ess[[m]]; zm <- es$name; inf <- cinfos[[m]]
      if (inf$dist == "bernoulli") {
        pk_c <- E(es$args$p)$code
        add("model", sprintf("  vector[%d] enum_lpri_%s;", Cs[m], zm))
        add("model", sprintf("  for (enum_s in 1:%d) { real lp0 = 0.0; for (enum_k in 1:%d) lp0 += bernoulli_lpmf(%s[enum_s, enum_k] | %s[enum_k]); enum_lpri_%s[enum_s] = lp0; }",
                             Cs[m], inf$K, inf$st_nm, pk_c, zm))
      } else if (inf$kind == "p") {
        pr_c <- E(inf$expr)$code
        add("model", sprintf("  vector[%d] enum_lpri_%s = log(%s) - log(sum(%s));", Cs[m], zm, pr_c, pr_c))
      } else if (!inf$unit_varying) {
        add("model", sprintf("  vector[%d] enum_lpri_%s = log_softmax(%s * (%s));", Cs[m], zm, E(inf$k_expr)$code, E(inf$lin_expr)$code))
      } else {
        add("model", sprintf("  matrix[%s, %d] enum_lg_%s = (%s) * to_row_vector(%s);", Nu_c, Cs[m], zm, E(inf$lin_expr)$code, E(inf$k_expr)$code))
        add("model", sprintf("  matrix[%s, %d] enum_lpri_%s;", Nu_c, Cs[m], zm))
        add("model", sprintf("  for (enum_iu in 1:%s) enum_lpri_%s[enum_iu, :] = log_softmax(enum_lg_%s[enum_iu, :]')';", Nu_c, zm, zm))
      }
    }
    add("model", sprintf("  for (enum_g in 1:%d) {", C_tot))
    c_syms <- paste0("enum_c_", z_nms)
    st_syms <- paste0("enum_st_", z_nms)
    for (m in seq_len(M_e)) {
      add("model", sprintf("    int %s = enum_combo[enum_g, %d];", c_syms[m], m))
      if (cinfos[[m]]$dist == "bernoulli") {
        add("model", sprintf("    row_vector[%d] %s = to_row_vector(%s[%s, :]);", cinfos[[m]]$K, st_syms[m], cinfos[[m]]$st_nm, c_syms[m]))
        ctx$sym[[st_syms[m]]] <- list(type = "real", dims = cinfos[[m]]$K)
      }
    }
    prior_terms <- vapply(seq_len(M_e), \(m) {
      zm <- z_nms[m]; inf <- cinfos[[m]]
      if (inf$dist == "categorical" && isTRUE(inf$unit_varying)) sprintf("enum_lpri_%s[:, %s]", zm, c_syms[m])
      else sprintf("rep_vector(enum_lpri_%s[%s], %s)", zm, c_syms[m], Nu_c)
    }, "")
    add("model", sprintf("    enum_lp_all[:, enum_g] = %s;", paste(prior_terms, collapse = " + ")))
    unit_env <- new.env(parent = emptyenv()); unit_env$unit_expr <- NULL
    ctx$enum_c_names <- c_syms
    subst_all <- function(ex) {
      for (m in seq_len(M_e)) ex <- j2p_enum_subst(ex, z_nms[m], c_syms[m], as.name(st_syms[m]), unit_env)
      ex
    }
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      dr <- E(subst_all(ds$value))
      d_dimc <- vapply(seq_along(dr$shape$dims), \(dk) sizer$get(dr$shape$dims[dk], paste0(ds$name, dk)), "")
      add("model", sprintf("    %s %s = %s;", decl(dr$shape, d_dimc), ds$name, dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]; onm <- os$name; osh <- ctx$sym[[onm]]
      N_obs_c <- sizer$get(osh$dims[1], onm)
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else subst_all(a))
      u_code <- if (is.null(unit_env$unit_expr)) NULL else j2p_expr(unit_env$unit_expr, ctx, index_ctx = TRUE)$code
      u_idx <- if (is.null(u_code)) "enum_io" else sprintf("%s[enum_io]", u_code)
      discrete_o <- os$dist %in% c("bernoulli", "binomial", "poisson", "negative_binomial", "ordered_logistic", "ordered_probit", "categorical")
      if (discrete_o) ctx$stan_int <- union(ctx$stan_int, onm) else ctx$stan_real <- union(ctx$stan_real, onm)
      bind_m <- function(nm_a, expr_a) {
        ar <- E(expr_a)
        if (length(ar$shape$dims) > 0L) {
          vn <- paste0("enum_", nm_a, "_", onm)
          add("model", sprintf("    vector[%s] %s = %s;", N_obs_c, vn, ar$code))
          sprintf("%s[enum_io]", vn)
        } else ar$code
      }
      if (os$dist == "normal") {
        mu_e <- bind_m("mu", args_sub$mu); sg_e <- bind_m("sg", args_sub$sigma)
        add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += normal_lpdf(%s[enum_io] | %s, %s);", N_obs_c, u_idx, onm, mu_e, sg_e))
      } else if (os$dist == "bernoulli") {
        if (!is.null(args_sub$logit)) {
          lp_e <- bind_m("lg", args_sub$logit)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += bernoulli_logit_lpmf(%s[enum_io] | %s);", N_obs_c, u_idx, onm, lp_e))
        } else if (!is.null(args_sub$probit)) {
          pb_e <- bind_m("pb", args_sub$probit)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += bernoulli_lpmf(%s[enum_io] | Phi(%s));", N_obs_c, u_idx, onm, pb_e))
        } else {
          pr_e <- bind_m("pr", args_sub$p)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += bernoulli_lpmf(%s[enum_io] | %s);", N_obs_c, u_idx, onm, pr_e))
        }
      } else if (os$dist == "poisson") {
        if (!is.null(args_sub$log)) {
          lp_e <- bind_m("lp", args_sub$log)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += poisson_log_lpmf(%s[enum_io] | %s);", N_obs_c, u_idx, onm, lp_e))
        } else {
          mu_e <- bind_m("mu", args_sub$mu)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_all[%s, enum_g] += poisson_lpmf(%s[enum_io] | %s);", N_obs_c, u_idx, onm, mu_e))
        }
      } else {
        j2p_stop("Stan enumerate(): observation distribution `", os$dist, "()` is not supported yet")
      }
    }
    ctx$enum_c_names <- NULL
    add("model", "  }")
    add("model", sprintf("  for (enum_iu in 1:%s) target += log_sum_exp(enum_lp_all[enum_iu, :]);", Nu_c))
    add("model", "}")
  } else if (!is.null(ei)) {
    es <- ei$enum_s
    z_nm <- ei$z_nm
    dims_e <- j2p_eval_dim(es$dim, data)
    N_u <- as.integer(dims_e[1])
    Nu_c <- if (is.name(es$dim)) as.character(es$dim) else sizer$get(N_u, paste0(z_nm, "_n"))
    c_sym <- paste0("enum_c_", z_nm)
    st_sym <- paste0("enum_st_", z_nm)
    add("model", "{")
    if (identical(es$dist, "bernoulli")) {
      if (length(dims_e) != 2L) j2p_stop("enumerate(bernoulli()) expects 2D dim = c(N, K)")
      K <- as.integer(dims_e[2])
      if (K > 6L) j2p_stop("enumerate(bernoulli()) with K = ", K, " (> 6, 2^K > 64) is too large to enumerate")
      C <- as.integer(2L^K)
      states <- as.matrix(expand.grid(rep(list(0:1), K)))
      dimnames(states) <- NULL
      storage.mode(states) <- "integer"
      st_nm <- paste0("enum_states_", z_nm)
      ctx$extra_data[[st_nm]] <- states
      ctx$extra_decls <- c(ctx$extra_decls,
        sprintf("array[%d, %d] int %s;", C, K, st_nm))
      pk_c <- E(es$args$p)$code
      add("model", sprintf("  matrix[%s, %d] enum_lp_%s;", Nu_c, C, z_nm))
      add("model", sprintf("  for (%s in 1:%d) {", c_sym, C))
      add("model", sprintf("    real enum_lpri_%s = 0.0;", z_nm))
      add("model", sprintf("    for (enum_k_%s in 1:%d) enum_lpri_%s += bernoulli_lpmf(%s[%s, enum_k_%s] | %s[enum_k_%s]);",
                           z_nm, K, z_nm, st_nm, c_sym, z_nm, pk_c, z_nm))
      add("model", sprintf("    enum_lp_%s[:, %s] = rep_vector(enum_lpri_%s, %s);", z_nm, c_sym, z_nm, Nu_c))
      add("model", sprintf("    row_vector[%d] %s = to_row_vector(%s[%s, :]);", K, st_sym, st_nm, c_sym))
      ctx$sym[[st_sym]] <- list(type = "real", dims = K)
    } else {
      ci <- j2p_enum_cat_info(es, ctx$sym, data)
      C <- as.integer(ci$C)
      add("model", sprintf("  matrix[%s, %d] enum_lp_%s;", Nu_c, C, z_nm))
      if (ci$kind == "p") {
        pr_c <- E(ci$expr)$code
        add("model", sprintf("  vector[%d] enum_lpri_%s = log(%s) - log(sum(%s));", C, z_nm, pr_c, pr_c))
        add("model", sprintf("  for (%s in 1:%d) enum_lp_%s[:, %s] = rep_vector(enum_lpri_%s[%s], %s);",
                             c_sym, C, z_nm, c_sym, z_nm, c_sym, Nu_c))
      } else if (!ci$unit_varying) {
        k_c <- E(ci$k_expr)$code
        lin_c <- E(ci$lin_expr)$code
        add("model", sprintf("  vector[%d] enum_lpri_%s = log_softmax(%s * (%s));", C, z_nm, k_c, lin_c))
        add("model", sprintf("  for (%s in 1:%d) enum_lp_%s[:, %s] = rep_vector(enum_lpri_%s[%s], %s);",
                             c_sym, C, z_nm, c_sym, z_nm, c_sym, Nu_c))
      } else {
        k_c <- E(ci$k_expr)$code
        lin_c <- E(ci$lin_expr)$code
        add("model", sprintf("  matrix[%s, %d] enum_lg_%s = (%s) * to_row_vector(%s);", Nu_c, C, z_nm, lin_c, k_c))
        add("model", sprintf("  for (enum_i_%s in 1:%s) enum_lp_%s[enum_i_%s, :] = log_softmax(enum_lg_%s[enum_i_%s, :]')';",
                             z_nm, Nu_c, z_nm, z_nm, z_nm, z_nm))
      }
      add("model", sprintf("  for (%s in 1:%d) {", c_sym, C))
    }
    unit_env <- new.env(parent = emptyenv())
    unit_env$unit_expr <- NULL
    ctx$enum_c_name <- c_sym
    st_row_ast <- as.name(st_sym)
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      val_sub <- j2p_enum_subst(ds$value, z_nm, c_sym, st_row_ast, unit_env)
      dr <- E(val_sub)
      d_dimc <- vapply(seq_along(dr$shape$dims), \(dk) sizer$get(dr$shape$dims[dk], paste0(ds$name, dk)), "")
      add("model", sprintf("    %s %s = %s;", decl(dr$shape, d_dimc), ds$name, dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]
      onm <- os$name
      osh <- ctx$sym[[onm]]
      N_obs_c <- sizer$get(osh$dims[1], onm)
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else j2p_enum_subst(a, z_nm, c_sym, st_row_ast, unit_env))
      u_code <- if (is.null(unit_env$unit_expr)) NULL else j2p_expr(unit_env$unit_expr, ctx, index_ctx = TRUE)$code
      u_idx <- if (is.null(u_code)) "enum_io" else sprintf("%s[enum_io]", u_code)
      discrete_o <- os$dist %in% c("bernoulli", "binomial", "poisson", "negative_binomial", "ordered_logistic", "ordered_probit", "categorical")
      if (discrete_o) ctx$stan_int <- union(ctx$stan_int, onm) else ctx$stan_real <- union(ctx$stan_real, onm)
      bind_arg <- function(nm_a, expr_a) {
        ar <- E(expr_a)
        if (length(ar$shape$dims) > 0L) {
          vn <- paste0("enum_", nm_a, "_", onm)
          add("model", sprintf("    vector[%s] %s = %s;", N_obs_c, vn, ar$code))
          sprintf("%s[enum_io]", vn)
        } else {
          ar$code
        }
      }
      if (os$dist == "normal") {
        mu_e <- bind_arg("mu", args_sub$mu)
        sg_e <- bind_arg("sg", args_sub$sigma)
        add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += normal_lpdf(%s[enum_io] | %s, %s);",
                             N_obs_c, z_nm, u_idx, c_sym, onm, mu_e, sg_e))
      } else if (os$dist == "bernoulli") {
        if (!is.null(args_sub$logit)) {
          lp_e <- bind_arg("lg", args_sub$logit)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += bernoulli_logit_lpmf(%s[enum_io] | %s);",
                               N_obs_c, z_nm, u_idx, c_sym, onm, lp_e))
        } else if (!is.null(args_sub$probit)) {
          pb_e <- bind_arg("pb", args_sub$probit)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += bernoulli_lpmf(%s[enum_io] | Phi(%s));",
                               N_obs_c, z_nm, u_idx, c_sym, onm, pb_e))
        } else {
          pr_e <- bind_arg("pr", args_sub$p)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += bernoulli_lpmf(%s[enum_io] | %s);",
                               N_obs_c, z_nm, u_idx, c_sym, onm, pr_e))
        }
      } else if (os$dist == "poisson") {
        if (!is.null(args_sub$log)) {
          lp_e <- bind_arg("lp", args_sub$log)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += poisson_log_lpmf(%s[enum_io] | %s);",
                               N_obs_c, z_nm, u_idx, c_sym, onm, lp_e))
        } else {
          mu_e <- bind_arg("mu", args_sub$mu)
          add("model", sprintf("    for (enum_io in 1:%s) enum_lp_%s[%s, %s] += poisson_lpmf(%s[enum_io] | %s);",
                               N_obs_c, z_nm, u_idx, c_sym, onm, mu_e))
        }
      } else {
        j2p_stop("Stan enumerate(): observation distribution `", os$dist, "()` is not supported yet")
      }
    }
    ctx$enum_c_name <- NULL
    add("model", "  }")
    add("model", sprintf("  for (enum_i_%s in 1:%s) target += log_sum_exp(enum_lp_%s[enum_i_%s, :]);", z_nm, Nu_c, z_nm, z_nm))
    add("model", "}")
  }

  # 陣列形式的有序切點：索引 cut[item, ] 要寫成 cut[item]
  fix_rows <- function(lines) {
    for (nm in names(ctx$sym)) if (isTRUE(ctx$sym[[nm]]$rows_array)) {
      lines <- gsub(sprintf("\\b%s\\[([^],]+), :\\]", nm), sprintf("%s[\\1]", nm), lines, perl = TRUE)
    }
    lines
  }
  B <- lapply(B, fix_rows)

  # ---- 資料區塊：用到的資料才宣告 ----
  used <- unique(unlist(lapply(stmts, \(s) c(all.vars(s$value %||% quote(x)),
                                             unlist(lapply(c(s$args, list(s$lower, s$upper)), all.vars)),
                                             unlist(lapply(s$censor, all.vars)),
                                             if (!is.null(s$mixture)) c(s$lhs_vars, all.vars(s$mixture$weight),
                                                                        unlist(lapply(s$mixture$comps, all.vars))),
                                             if (s$role == "obs" && is.null(s$mixture)) s$name,
                                             all.vars(s$dim %||% quote(x))))))
  used <- intersect(used, names(data))
  dlines <- character(); sdata <- list()
  for (nm in used) {
    x <- data[[nm]]; sh <- j2p_data_shape(x)
    is_int <- sh$type == "int" && !(nm %in% ctx$stan_real && !(nm %in% ctx$stan_int))
    if (length(sh$dims) == 0L) {
      dlines <- c(dlines, sprintf("%s %s;", if (is_int) "int" else "real", nm))
    } else if (length(sh$dims) == 1L) {
      L <- sizer$get(sh$dims, nm)
      dlines <- c(dlines, if (is_int) sprintf("array[%s] int %s;", L, nm) else sprintf("vector[%s] %s;", L, nm))
    } else {
      r <- sizer$get(sh$dims[1], paste0(nm, "_r")); cc <- sizer$get(sh$dims[2], paste0(nm, "_c"))
      dlines <- c(dlines, if (is_int) sprintf("array[%s, %s] int %s;", r, cc, nm) else sprintf("matrix[%s, %s] %s;", r, cc, nm))
    }
    sdata[[nm]] <- if (is_int) { v <- as.integer(x); dim(v) <- dim(x); v } else x
  }
  ex <- sizer$extra()
  size_decl <- setdiff(names(ex), used)
  scal_used <- vapply(used, \(nm) length(data[[nm]]) == 1L, logical(1))
  need_sizes <- unique(unlist(regmatches(c(dlines, unlist(B)), gregexpr("\\b[A-Za-z_][A-Za-z0-9_]*\\b", c(dlines, unlist(B))))))
  scal_extra <- setdiff(intersect(need_sizes, sizer$from_data()), used)
  for (nm in scal_extra) { sdata[[nm]] <- as.integer(data[[nm]]) }
  all_extra_sizes <- unique(c(scal_extra, size_decl))
  dlines <- c(sprintf("int<lower=0> %s;", all_extra_sizes), dlines, ctx$extra_decls)
  j2p_stop_twice(intersect(names(ctx$extra_data), names(sdata)))
  for (nm in names(ctx$extra_data)) sdata[[nm]] <- ctx$extra_data[[nm]]
  is_scal <- grepl("^(int|real)", dlines)
  dlines <- c(dlines[is_scal], dlines[!is_scal])
  for (nm in size_decl) sdata[[nm]] <- ex[[nm]]

  # 宣告過的名稱：整個程式共用的不能重複，model 區塊裡的與迴圈變數也不能和它們相同
  declared <- function(lines) {
    m <- regmatches(lines, regexec("^ *(?:array\\[[^]]*\\] *)?[a-z_]+(?:<[^>]*>)?(?:\\[[^]]*\\])? +([A-Za-z][A-Za-z0-9_]*) *(?:=|;)", lines, perl = TRUE))
    unlist(lapply(m, `[`, 2L)[lengths(m) == 2L])
  }
  all_blocks <- declared(c(dlines, B$tdata, B$par, B$tpar))
  loops <- unlist(regmatches(c(B$tpar, B$model), gregexpr("(?<=for \\()[A-Za-z0-9_]+", c(B$tpar, B$model), perl = TRUE)))
  j2p_stop_twice(c(all_blocks[duplicated(all_blocks)], intersect(c(declared(B$model), loops), all_blocks)))
  blk <- function(name, lines) if (length(lines)) c(paste0(name, " {"), paste0("  ", lines), "}") else character()
  funs <- character()
  if (isTRUE(ctx$need_gather2)) funs <- c(funs,
    "  // in the model language x[a, b] (a, b of equal length) pairs rows: x[a[i], b[i]]",
    "  vector gather2(matrix x, array[] int r, array[] int c) {",
    "    int n = size(r);",
    "    vector[n] out;",
    "    for (i in 1:n) out[i] = x[r[i], c[i]];",
    "    return out;",
    "  }")
  if (isTRUE(ctx$need_pcm)) funs <- c(funs,
    "  vector pcm_logits(real eta, row_vector steps, real disc) {",
    "    int m = num_elements(steps);",
    "    vector[m + 1] out;",
    "    out[1] = 0.0;",
    "    for (h in 1:m) out[h + 1] = out[h] + disc * (eta - steps[h]);",
    "    return out;",
    "  }")
  if (isTRUE(ctx$need_tppcm)) funs <- c(funs,
    "  vector tppcm_logits(real eta, row_vector steps, row_vector disc) {",
    "    int m = num_elements(steps);",
    "    vector[m + 1] out;",
    "    out[1] = 0.0;",
    "    for (h in 1:m) out[h + 1] = out[h] + disc[h] * (eta - steps[h]);",
    "    return out;",
    "  }")
  if (isTRUE(ctx$need_ald)) funs <- c(funs,
    "  real ald_elem_lp(real y, real mu, real sigma, real tau) {",
    "    real u = (y - mu) / sigma;",
    "    return log(tau) + log1m(tau) - log(sigma) - 0.5 * (abs(u) + (2.0 * tau - 1.0) * u);",
    "  }")
  if (isTRUE(ctx$need_shash)) funs <- c(funs,
    "  real shash_elem_lp(real y, real mu, real sigma, real skew, real tail) {",
    "    real z = (y - mu) / sigma;",
    "    real a = tail * asinh(z) - skew;",
    "    return -log(sigma) + log(tail) + log(cosh(a)) - 0.5 * log1p(square(z)) - 0.5 * log(2.0 * pi()) - 0.5 * square(sinh(a));",
    "  }")
  if (isTRUE(ctx$need_pow_prod)) funs <- c(funs,
    "  vector row_pow_prod(matrix A, row_vector st) {",
    "    int nr = rows(A);",
    "    int nc = cols(A);",
    "    vector[nr] out;",
    "    for (i in 1:nr) {",
    "      real p = 1.0;",
    "      for (k in 1:nc) if (A[i, k] != 0.0) p *= st[k] ^ A[i, k];",
    "      out[i] = p;",
    "    }",
    "    return out;",
    "  }")
  if (isTRUE(ctx$need_pow_prod_mat)) funs <- c(funs,
    "  vector mat_pow_prod(matrix B, matrix A) {",
    "    int nr = rows(A);",
    "    int nc = cols(A);",
    "    vector[nr] out;",
    "    for (i in 1:nr) {",
    "      real p = 1.0;",
    "      for (k in 1:nc) if (A[i, k] != 0.0) p *= B[i, k] ^ A[i, k];",
    "      out[i] = p;",
    "    }",
    "    return out;",
    "  }")
  fun <- if (length(funs)) c("functions {", funs, "}") else character()
  code <- c("// generated by jaba.ir::jaba_to_stan() from a jaba_model()", fun, blk("data", dlines), blk("transformed data", B$tdata),
            blk("parameters", B$par), blk("transformed parameters", B$tpar), blk("model", B$model),
            blk("generated quantities", B$gq))
  list(code = paste(code, collapse = "\n"), data = sdata)
}

# ============================== PyMC ==============================
jaba_to_pymc <- function(model, data, noncentered = TRUE, data_file = "data.json", strict = getOption("jaba.ir.strict", TRUE)) {
  stmts <- j2p_parse(model, data, strict = strict)
  ctx <- new.env()
  ctx$target <- "pymc"; ctx$sym <- j2p_symbols(stmts, data); ctx$data <- data; ctx$idx_names <- character()
  ctx$taken <- j2p_taken(stmts, data, "pymc")
  ctx$enum_c_name <- NULL
  ctx$extra_data <- list(); ctx$extra_pre <- character()
  ei <- j2p_enum_info(stmts)
  defer_idx <- if (is.null(ei)) integer() else c(ei$enum_idx, ei$det_idx, ei$obs_idx)
  j2p_check_obs(stmts, ei$obs_idx)
  body <- character()
  add <- function(...) body <<- c(body, paste0("    ", ...))
  E <- function(e) j2p_expr(e, ctx)
  shp <- function(s, sh) {
    if (!length(sh$dims)) return(NULL)
    if (is.name(s$dim) && !is.null(data[[as.character(s$dim)]]) && length(sh$dims) == 1L) return(j2p_py_id(as.character(s$dim)))
    if (is.call(s$dim) && identical(s$dim[[1]], as.name("c")) && all(vapply(as.list(s$dim)[-1], is.name, logical(1)))) {
      return(paste0("(", paste(vapply(as.list(s$dim)[-1], \(z) j2p_py_id(as.character(z)), ""), collapse = ", "), ")"))
    }
    if (length(sh$dims) == 1L) as.character(sh$dims) else paste0("(", paste(sh$dims, collapse = ", "), ")")
  }
  kw <- function(...) { x <- list(...); x <- x[!vapply(x, is.null, logical(1))]; paste(names(x), x, sep = "=", collapse = ", ") }
  scalar_data <- names(data)[vapply(data, \(x) length(x) == 1L, logical(1))]
  pymc_dist <- function(s, shape = NULL, obs = NULL, extra = NULL) {
    a <- lapply(s$args, \(x) if (is.null(x)) NULL else E(x)$code)
    o <- if (!is.null(obs)) obs
    sp <- shape
    f <- switch(s$dist,
      normal = c("Normal", kw(mu = a$mu, sigma = a$sigma)),
      lognormal = c("LogNormal", kw(mu = a$mu, sigma = a$sigma)),
      half_normal = c("HalfNormal", kw(sigma = a$sigma)),
      student_t = c("StudentT", kw(nu = a$nu, mu = a$mu, sigma = a$sigma)),
      exponential = c("Exponential", kw(lam = a$lam)),
      pc_sd = c("Exponential", kw(lam = j2p_num(j2p_pos_lam(s, data)))),
      half_flat = c("HalfFlat", ""),
      flat = c("Flat", ""),
      gamma = c("Gamma", kw(alpha = a$alpha, beta = a$beta)),
      inv_gamma = c("InverseGamma", kw(alpha = a$alpha, beta = a$beta)),
      double_exponential = c("Laplace", kw(mu = a$mu, b = a$sigma)),
      beta = c("Beta", kw(alpha = a$alpha, beta = a$beta)),
      uniform = c("Uniform", kw(lower = a$lower, upper = a$upper)),
      weibull = c("Weibull", kw(alpha = a$shape, beta = a$scale)),
      logistic = c("Logistic", kw(mu = a$mu, s = a$s)),
      beta_proportion = c("Beta", kw(mu = a$mu, nu = a$phi)),
      bernoulli = c("Bernoulli", if (!is.null(a$logit)) kw(logit_p = a$logit)
                    else if (!is.null(a$probit)) kw(p = sprintf("pm.math.invprobit(%s)", a$probit)) else kw(p = a$p)),
      binomial = c("Binomial", kw(n = a$n, logit_p = a$logit, p = if (!is.null(a$probit)) sprintf("pm.math.invprobit(%s)", a$probit) else a$p)),
      poisson = c("Poisson", kw(mu = if (!is.null(a$log)) sprintf("pm.math.exp(%s)", a$log) else a$mu)),
      negative_binomial = c("NegativeBinomial", kw(mu = if (!is.null(a$log)) sprintf("pm.math.exp(%s)", a$log) else a$mu, alpha = a$phi)),
      zero_inflated_poisson = c("ZeroInflatedPoisson", kw(psi = sprintf("1.0 - (%s)", a$zi),
                                                            mu = if (!is.null(a$log)) sprintf("pm.math.exp(%s)", a$log) else a$mu)),
      ordered_logistic = c("OrderedLogistic", if (is.null(a$scale)) kw(eta = a$eta, cutpoints = a$cutpoints)
                           else kw(eta = sprintf("(%s) / %s", a$eta, a$scale), cutpoints = sprintf("%s / %s", a$cutpoints, a$scale))),
      ordered_probit = c("OrderedProbit", kw(eta = a$eta, cutpoints = a$cutpoints, sigma = a$scale %||% "1.0")),
      j2p_stop("PyMC: distribution `", s$dist, "()` is not mapped yet"))
    args <- c(sprintf("\"%s\"", s$name), if (nzchar(f[2])) f[2], extra, if (!is.null(sp)) paste0("shape=", sp), if (!is.null(o)) paste0("observed=", o))
    sprintf("pm.%s(%s)", f[1], paste(args, collapse = ", "))
  }
  new_name <- function(v) j2p_new_name(ctx, v)
  # 有 lower、upper 的分配是截斷：pm.Truncated 帶著機率 P(lower < x < upper)
  pymc_prior <- function(s, shape = NULL, obs = NULL, extra = NULL) {
    if (!j2p_has_bounds(s)) return(pymc_dist(s, shape = shape, obs = obs, extra = extra))
    b <- j2p_bounds(s, ctx)
    inner <- sub("^pm\\.(\\w+)\\(\"[^\"]*\", ", "pm.\\1.dist(", pymc_dist(s))
    sprintf("pm.Truncated(\"%s\", %s)", s$name, paste(c(inner, paste0("lower=", b$lo %||% "None"), paste0("upper=", b$hi %||% "None"),
      if (!is.null(shape)) paste0("shape=", shape), if (!is.null(obs)) paste0("observed=", obs)), collapse = ", "))
  }

  for (k_st in seq_along(stmts)) {
    if (k_st %in% defer_idx) next
    s <- stmts[[k_st]]
    nm <- s$name
    vnm <- j2p_py_id(nm)
    if (s$role == "determ") {
      r <- E(s$value); ctx$sym[[nm]] <- list(type = "real", dims = r$shape$dims)
      add(sprintf("%s = %s", vnm, r$code)); next
    }
    if (s$role == "obs") {
      if (!is.null(s$mixture)) {
        K_mix <- length(s$mixture$comps)
        obs1 <- s$lhs_vars[1L]
        N_mix <- length(data[[obs1]])
        w_r <- E(s$mixture$weight)
        w_is_simplex <- is.name(s$mixture$weight) && isTRUE(ctx$sym[[as.character(s$mixture$weight)]]$is_simplex)
        use_scalar_2 <- (K_mix == 2L) && !w_is_simplex &&
          (length(w_r$shape$dims) == 0L || (length(w_r$shape$dims) == 1L && w_r$shape$dims[1] == N_mix && N_mix != 2L))
        comp_vars <- character(K_mix)
        for (ci in seq_len(K_mix)) {
          cv <- sprintf("_mix_%s_c%d", nm, ci)
          add(sprintf("%s = %s", cv, j2p_mix_comp(s$mixture$comps[[ci]], ctx)))
          comp_vars[ci] <- cv
        }
        if (use_scalar_2) {
          add(sprintf("pm.Potential(\"%s_ll\", pt.sum(pm.math.logsumexp(pt.stack([pt.log(%s) + %s, pt.log(1.0 - (%s)) + %s], axis=1), axis=1)))",
                      nm, w_r$code, comp_vars[1], w_r$code, comp_vars[2]))
        } else {
          if (length(w_r$shape$dims) == 1L) {
            add(sprintf("_mix_lw_%s = (pt.log(%s) - pt.log(pt.sum(%s)))[None, :]", nm, w_r$code, w_r$code))
          } else {
            add(sprintf("_mix_lw_%s = pt.log(%s) - pt.log(pt.sum(%s, axis=1, keepdims=True))", nm, w_r$code, w_r$code))
          }
          add(sprintf("pm.Potential(\"%s_ll\", pt.sum(pm.math.logsumexp(_mix_lw_%s + pt.stack([%s], axis=1), axis=1)))",
                      nm, nm, paste(comp_vars, collapse = ", ")))
        }
        next
      }
      if (identical(s$dist, "loglik")) {
        ll_c <- E(s$args$ll)$code
        add(sprintf("pm.Potential(\"%s_ll\", pt.sum(%s))", nm, ll_c))
        next
      }
      if (!is.null(s$censor)) {
        lo_c <- if (is.null(s$censor$lower)) "None" else E(s$censor$lower)$code
        hi_c <- if (is.null(s$censor$upper)) "None" else E(s$censor$upper)$code
        inner <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\", ", nm), "pm.\\1.dist(", pymc_dist(s))
        obs_c <- sprintf("data_%s", nm)
        if (!is.null(s$censor$lower)) obs_c <- sprintf("pt.maximum(%s, %s)", obs_c, lo_c)
        if (!is.null(s$censor$upper)) obs_c <- sprintf("pt.minimum(%s, %s)", obs_c, hi_c)
        add(sprintf("%s = pm.Censored(\"%s\", %s, lower=%s, upper=%s, observed=%s)", vnm, nm, inner, lo_c, hi_c, obs_c))
        next
      }
      if (identical(s$dist, "partial_credit")) {
        eta_r <- E(s$args$eta)
        steps_r <- E(s$args$steps)
        eta_col <- if (length(eta_r$shape$dims) == 1L) sprintf("(%s)[:, None]", eta_r$code) else eta_r$code
        if (is.null(s$args$disc)) {
          disc_c <- "1.0"
        } else {
          dr <- E(s$args$disc)
          disc_c <- if (length(dr$shape$dims) == 1L) sprintf("(%s)[:, None]", dr$code) else dr$code
        }
        add(sprintf("inc_%s = %s * (%s - %s)", nm, disc_c, eta_col, steps_r$code))
        add(sprintf("zpos_%s = pt.cumsum(inc_%s, axis=1)", nm, nm))
        add(sprintf("logits_%s = pt.concatenate([pt.zeros((zpos_%s.shape[0], 1)), zpos_%s], axis=1)", nm, nm, nm))
        add(sprintf("%s = pm.Categorical(\"%s\", logit_p=logits_%s, observed=data_%s - 1)", vnm, nm, nm, nm))
        next
      }
      if (identical(s$dist, "asymmetric_laplace")) {
        mu_c <- E(s$args$mu)$code
        sg_c <- E(s$args$sigma)$code
        p_c <- E(s$args$p)$code
        add(sprintf("u_%s = (data_%s - (%s)) / (%s)", nm, nm, mu_c, sg_c))
        add(sprintf("pm.Potential(\"%s_ll\", pt.sum(pm.math.log(%s) + pm.math.log(1.0 - (%s)) - pm.math.log(%s) - 0.5 * (pt.abs(u_%s) + (2.0 * (%s) - 1.0) * u_%s)))",
                    nm, p_c, p_c, sg_c, nm, p_c, nm))
        next
      }
      if (identical(s$dist, "shash")) {
        mu_c <- E(s$args$mu)$code
        sg_c <- E(s$args$sigma)$code
        sk_c <- if (is.null(s$args$skew)) "0.0" else E(s$args$skew)$code
        tl_c <- if (is.null(s$args$tail)) "1.0" else E(s$args$tail)$code
        add(sprintf("z_%s = (data_%s - (%s)) / (%s)", nm, nm, mu_c, sg_c))
        add(sprintf("a_%s = (%s) * pt.arcsinh(z_%s) - (%s)", nm, tl_c, nm, sk_c))
        add(sprintf("pm.Potential(\"%s_ll\", pt.sum(-pm.math.log(%s) + pm.math.log(%s) + pm.math.log(pt.cosh(a_%s)) - 0.5 * pt.log1p(z_%s ** 2) - 0.5 * np.log(2.0 * np.pi) - 0.5 * pt.sinh(a_%s) ** 2))",
                    nm, sg_c, tl_c, nm, nm, nm))
        next
      }
      if (identical(s$dist, "categorical")) {
        use_logit <- !is.null(s$args$logit)
        pr <- E(if (use_logit) s$args$logit else s$args$p)
        arg_nm <- if (use_logit) "logit_p" else "p"
        add(sprintf("%s = pm.Categorical(\"%s\", %s=%s, observed=data_%s - 1)", vnm, nm, arg_nm, pr$code, nm))
        next
      }
      o <- sprintf("data_%s", nm)
      if (s$dist %in% c("ordered_logistic", "ordered_probit")) o <- sprintf("data_%s - 1", nm)
      ctx$obs_names <- c(ctx$obs_names, nm)
      add(sprintf("%s = %s", vnm, pymc_prior(s, obs = o))); next
    }
    sh <- j2p_param_shape(s, data, ctx$sym)
    if (s$dist == "dirichlet") {
      a_c <- E(s$args$alpha)$code
      sh$is_simplex <- TRUE
      if (length(sh$dims) == 1L) {
        add(sprintf("%s = pm.Dirichlet(\"%s\", a=%s)", vnm, nm, a_c))
      } else {
        sp_d <- sprintf("(%s)", paste(sh$dims, collapse = ", "))
        add(sprintf("%s = pm.Dirichlet(\"%s\", a=%s, shape=%s)", vnm, nm, a_c, sp_d))
      }
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "ar1") {
      rho_c <- E(s$args$rho)$code
      sg_c <- E(s$args$sigma)$code
      sp <- shp(s, sh)
      add(sprintf("%s = pm.AR(\"%s\", rho=pt.stack([%s]), sigma=%s, init_dist=pm.Normal.dist(0.0, %s / pm.math.sqrt(1.0 - (%s) ** 2)), steps=%s - 1)",
                  vnm, nm, rho_c, sg_c, sg_c, rho_c, sp))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "random_walk") {
      sg_c <- E(s$args$sigma)$code
      isg_c <- E(s$args$init_sigma)$code
      sp <- shp(s, sh)
      add(sprintf("%s = pm.GaussianRandomWalk(\"%s\", mu=0.0, sigma=%s, init_dist=pm.Normal.dist(0.0, %s), steps=%s - 1)",
                  vnm, nm, sg_c, isg_c, sp))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "wishart") {
      K <- as.integer(sh$dims[1])
      nu_c <- E(s$args$nu)$code
      psi_c <- E(s$args$Sigma)$code
      add(sprintf("%s = pm.Wishart(\"%s\", nu=%s, V=%s, shape=(%d, %d))", vnm, nm, nu_c, psi_c, K, K))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "lkj_corr") {
      K <- shp(s, list(dims = sh$dims[1]))
      # PyMC 6 的 LKJCorr 回傳相關矩陣的 Cholesky 因子 L（同 Stan 的 cholesky_factor_corr）
      L_nm <- new_name(paste0("L_", nm))
      add(sprintf("%s = pm.LKJCorr(\"%s\", n=%s, eta=%s)", L_nm, L_nm, K, E(s$args$eta)$code))
      add(sprintf("%s = pm.Deterministic(\"%s\", %s @ %s.T)", vnm, nm, L_nm, L_nm))
      ctx$sym[[nm]] <- c(sh, list(chol = L_nm)); next
    }
    if (s$dist == "inv_wishart") {
      K <- as.integer(sh$dims[1])
      m_tril <- as.integer(K * (K + 1L) / 2L)
      nu_c <- E(s$args$nu)$code
      psi_c <- E(s$args$Sigma)$code
      add(sprintf("%s_chol_raw = pm.Flat(\"%s_chol_raw\", shape=%d)", nm, nm, m_tril))
      add(sprintf("_ti_%s, _tj_%s = np.tril_indices(%d)", nm, nm, K))
      add(sprintf("_di_%s = np.arange(%d)", nm, K))
      add(sprintf("_L0_%s = pt.set_subtensor(pt.zeros((%d, %d))[_ti_%s, _tj_%s], %s_chol_raw)", nm, K, K, nm, nm, nm))
      add(sprintf("L_%s = pt.set_subtensor(_L0_%s[_di_%s, _di_%s], pt.exp(_L0_%s[_di_%s, _di_%s]))", nm, nm, nm, nm, nm, nm, nm))
      add(sprintf("%s = pm.Deterministic(\"%s\", L_%s @ L_%s.T)", vnm, nm, nm, nm))
      add(sprintf("_logd_%s = pt.log(pt.diag(L_%s))", nm, nm))
      add(sprintf("_lp_psi_%s = pt.linalg.cholesky(%s)", nm, psi_c))
      add(sprintf("_sinv_%s = pt.linalg.solve_triangular(L_%s, _lp_psi_%s, lower=True)", nm, nm, nm))
      add(sprintf("_iww_%s = np.array([%d - i + 1 for i in range(%d)], dtype=float)", nm, K, K))
      add(sprintf("pm.Potential(\"%s_inv_wishart\", -0.5 * (%s + %d + 1.0) * 2.0 * pt.sum(_logd_%s) - 0.5 * pt.sum(_sinv_%s ** 2) + pt.sum(_iww_%s * _logd_%s))",
                  nm, nu_c, K, nm, nm, nm, nm))
      ctx$sym[[nm]] <- c(sh, list(chol = paste0("L_", nm)))
      next
    }
    if (s$dist == "multi_normal") {
      mu <- E(s$args$mu)$code
      chol <- if (!is.null(s$args$corr)) {
        cr <- as.character(s$args$corr)
        sprintf("pt.diag(%s) @ %s", E(s$args$sd)$code, ctx$sym[[cr]]$chol %||% sprintf("pt.linalg.cholesky(%s)", j2p_py_id(cr)))
      } else {
        cv <- s$args$cov
        if (is.name(cv) && !is.null(ctx$sym[[as.character(cv)]]$chol)) ctx$sym[[as.character(cv)]]$chol
        else sprintf("pt.linalg.cholesky(%s)", E(cv)$code)
      }
      chol_nm <- new_name(paste0("chol_", nm))
      add(sprintf("%s = %s", chol_nm, chol))
      sp <- if (length(sh$dims) == 2L) sprintf("(%s, %d)", if (is.name(s$dim)) j2p_py_id(as.character(s$dim)) else sh$dims[1], sh$dims[2]) else as.character(sh$dims)
      if (length(sh$dims) == 2L && j2p_noncenter(s, ctx$sym, noncentered)) {
        z_nm <- new_name(paste0("z_", nm))
        add(sprintf("%s = pm.Normal(\"%s\", 0.0, 1.0, shape=%s)", z_nm, z_nm, sp))
        add(sprintf("%s = %s + %s @ %s.T", vnm, mu, z_nm, chol_nm))
      } else {
        add(sprintf("%s = pm.MvNormal(\"%s\", mu=%s, chol=%s, shape=%s)", vnm, nm, mu, chol_nm, sp))
      }
      ctx$sym[[nm]] <- sh; next
    }
    sp <- shp(s, sh)
    if (!is.null(s$fix) || !is.null(s$tie)) {
      ft <- j2p_fix_tie_spec(s, sh, data)
      give <- function(v, x, type = "int64") {
        v <- new_name(v)
        ctx$extra_data[[v]] <- x
        ctx$extra_pre <- c(ctx$extra_pre, sprintf("%s = data[\"%s\"].astype(\"%s\")", v, v, type))
        v
      }
      # 位置 pos 的索引（0 起算），每軸一條
      give_index <- function(pos, tag) {
        if (length(ft$dims) == 1L) return(give(paste0(nm, "_", tag, "_idx"), as.array(pos - 1L)))
        rc <- arrayInd(pos, ft$dims) - 1L
        c(give(paste0(nm, "_", tag, "_r"), as.array(rc[, 1L])), give(paste0(nm, "_", tag, "_c"), as.array(rc[, 2L])))
      }
      # fix(as_data = TRUE)：固定值是先驗的觀測值
      if (!is.null(ft$held_idx)) {
        s_held <- j2p_args_at(s, ctx, ft, give_index(ft$held_idx, "held"), ft$has_tie)
        s_held$name <- give(paste0(nm, "_fixed"), as.array(ft$held_val), "float64")
        add(pymc_prior(s_held, obs = s_held$name))
      }
      if (ft$scalar && ft$n_free > 0L) {
        add(sprintf("%s = %s", vnm, pymc_prior(s)))
        ctx$sym[[nm]] <- sh
        next
      }
      fv_nm <- give(paste0(nm, "_fix_val"), ft$fix_val, "float64")
      if (ft$n_free == 0L) {
        add(sprintf("%s = pm.Deterministic(\"%s\", pt.as_tensor_variable(%s))", vnm, nm, fv_nm))
      } else {
        at <- give_index(ft$free_pos, "free")
        s_free <- j2p_args_at(s, ctx, ft, at, ft$has_tie)
        s_free$name <- new_name(paste0(nm, "_free"))
        add(sprintf("%s = %s", s_free$name, pymc_prior(s_free, shape = as.character(ft$n_free))))
        rhs_free <- if (ft$has_tie) sprintf("%s[%s]", s_free$name, give(paste0(nm, "_src_idx"), as.array(ft$src_idx - 1L))) else s_free$name
        add(sprintf("%s = pm.Deterministic(\"%s\", pt.set_subtensor(pt.as_tensor_variable(%s)[%s], %s))",
          vnm, nm, fv_nm, paste(at, collapse = ", "), rhs_free))
      }
      ctx$sym[[nm]] <- sh
      next
    }
    s <- j2p_matrix_args(s, ctx, sh)
    if (j2p_noncenter(s, ctx$sym, noncentered)) {
      mu <- E(s$args$mu)$code; sg <- E(s$args$sigma)$code
      z_nm <- new_name(paste0("z_", nm))
      add(sprintf("%s = pm.Normal(\"%s\", 0.0, 1.0%s)", z_nm, z_nm, if (!is.null(sp)) paste0(", shape=", sp) else ""))
      wrap <- prod(sh$dims) <= 100
      add(if (wrap) sprintf("%s = pm.Deterministic(\"%s\", %s + %s * %s)", vnm, nm, mu, sg, z_nm) else sprintf("%s = %s + %s * %s", vnm, mu, sg, z_nm))
      ctx$sym[[nm]] <- sh; next
    }
    extra <- NULL
    if (!is.null(s$ordered)) {
      j2p_check_ordered(s, sh, data)
      K <- sh$dims[length(sh$dims)]
      init <- sprintf("np.linspace(-1.0, 1.0, %d)", K)
      if (length(sh$dims) == 2L) init <- sprintf("np.tile(%s, (%d, 1))", init, sh$dims[1])
      extra <- c("transform=pm.distributions.transforms.ordered", paste0("initval=", init))
    }
    add(sprintf("%s = %s", vnm, pymc_prior(s, shape = sp, extra = extra)))
    ctx$sym[[nm]] <- sh
  }

  # ---- 離散潛在變數 |> enumerate() 的精確邊際化（單一、多重笛卡兒積、以及 markov 前向演算法） ----
  if (!is.null(ei) && identical(ei$mode, "markov")) {
    es <- ei$enum_s
    z_nm <- ei$z_nm
    dims_e <- j2p_eval_dim(es$dim, data)
    is_panel <- length(dims_e) == 2L
    N_u <- if (is_panel) as.integer(dims_e[1]) else 1L
    T_len <- as.integer(dims_e[length(dims_e)])
    init_nm <- as.character(es$args$init)
    trans_nm <- as.character(es$args$trans)
    init_d <- ctx$sym[[init_nm]]$dims
    trans_d <- ctx$sym[[trans_nm]]$dims
    K <- as.integer(init_d[length(init_d)])
    init_varies <- length(init_d) == 2L
    trans_static <- length(trans_d) == 2L
    init_c <- E(es$args$init)$code
    trans_c <- E(es$args$trans)$code
    c_sym <- paste0("_c_", z_nm)
    add(sprintf("_em_cols_%s = []", z_nm))
    add(sprintf("for %s in range(%d):", c_sym, K))
    ut_env <- new.env(parent = emptyenv()); ut_env$u_expr <- NULL; ut_env$t_expr <- NULL
    ctx$enum_c_names <- c_sym
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      val_sub <- j2p_markov_subst(ds$value, z_nm, c_sym, ut_env, is_panel)
      dr <- E(val_sub)
      add(sprintf("    %s = %s", j2p_py_id(ds$name), dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    obs_terms <- character()
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]; onm <- os$name
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else j2p_markov_subst(a, z_nm, c_sym, ut_env, is_panel))
      os_tmp <- os; os_tmp$args <- args_sub
      dist_call <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\", ", onm), "pm.\\1.dist(", pymc_dist(os_tmp))
      o_expr <- sprintf("data_%s", onm)
      if (os$dist %in% c("ordered_logistic", "ordered_probit", "categorical")) o_expr <- sprintf("data_%s - 1", onm)
      ll_nm <- paste0("_ll_", onm, "_", z_nm)
      add(sprintf("    %s = pm.logp(%s, %s)", ll_nm, dist_call, o_expr))
      obs_terms <- c(obs_terms, ll_nm)
    }
    ctx$enum_c_names <- NULL
    ll_sum <- paste(obs_terms, collapse = " + ")
    if (is_panel) {
      u_code <- j2p_expr(ut_env$u_expr, ctx, index_ctx = TRUE)$code
      t_code <- j2p_expr(ut_env$t_expr, ctx, index_ctx = TRUE)$code
      add(sprintf("    _ut_%s = %s * %d + %s", z_nm, u_code, T_len, t_code))
      add(sprintf("    _em_cols_%s.append(pt.inc_subtensor(pt.zeros(%d)[_ut_%s], %s).reshape((%d, %d)))",
                  z_nm, N_u * T_len, z_nm, ll_sum, N_u, T_len))
    } else if (!is.null(ut_env$t_expr)) {
      t_code <- j2p_expr(ut_env$t_expr, ctx, index_ctx = TRUE)$code
      add(sprintf("    _em_cols_%s.append(pt.inc_subtensor(pt.zeros(%d)[%s], %s)[None, :])", z_nm, T_len, t_code, ll_sum))
    } else {
      add(sprintf("    _em_cols_%s.append((%s)[None, :])", z_nm, ll_sum))
    }
    add(sprintf("_emit_%s = pt.stack(_em_cols_%s, axis=2)", z_nm, z_nm))
    if (init_varies) {
      add(sprintf("_linit_%s = pt.log(%s) - pt.log(pt.sum(%s, axis=1, keepdims=True))", z_nm, init_c, init_c))
    } else {
      add(sprintf("_linit_%s = (pt.log(%s) - pt.log(pt.sum(%s)))[None, :]", z_nm, init_c, init_c))
    }
    add(sprintf("_lP_%s = pt.log(%s) - pt.log(pt.sum(%s, axis=-1, keepdims=True))", z_nm, trans_c, trans_c))
    add(sprintf("_alpha_%s = _linit_%s + _emit_%s[:, 0, :]", z_nm, z_nm, z_nm))
    add(sprintf("for _t_%s in range(1, %d):", z_nm, T_len))
    if (trans_static) {
      add(sprintf("    _alpha_%s = _emit_%s[:, _t_%s, :] + pm.math.logsumexp(_alpha_%s[:, :, None] + _lP_%s[None, :, :], axis=1)",
                  z_nm, z_nm, z_nm, z_nm, z_nm))
    } else {
      add(sprintf("    _alpha_%s = _emit_%s[:, _t_%s, :] + pm.math.logsumexp(_alpha_%s[:, :, None] + _lP_%s[_t_%s - 1][None, :, :], axis=1)",
                  z_nm, z_nm, z_nm, z_nm, z_nm, z_nm))
    }
    add(sprintf("pm.Potential(\"%s_hmm_marginal\", pt.sum(pm.math.logsumexp(_alpha_%s, axis=1)))", z_nm, z_nm))
  } else if (!is.null(ei) && length(ei$enum_ss) >= 2L) {
    ess <- ei$enum_ss
    M_e <- length(ess)
    z_nms <- ei$z_nms
    N_u <- as.integer(j2p_eval_dim(ess[[1L]]$dim, data)[1L])
    Nu_c <- if (is.name(ess[[1L]]$dim)) j2p_py_id(as.character(ess[[1L]]$dim)) else as.character(N_u)
    Cs <- integer(M_e)
    cinfos <- vector("list", M_e)
    for (m in seq_len(M_e)) {
      es <- ess[[m]]; dm <- j2p_eval_dim(es$dim, data)
      if (as.integer(dm[1L]) != N_u) j2p_stop("multiple enumerate() variables must share the same unit count N")
      if (identical(es$dist, "bernoulli")) {
        if (length(dm) != 2L) j2p_stop("enumerate(bernoulli()) expects 2D dim = c(N, K)")
        K_m <- as.integer(dm[2L])
        if (K_m > 6L) j2p_stop("enumerate(bernoulli()) K = ", K_m, " too large")
        Cs[m] <- as.integer(2L^K_m)
        sts <- as.matrix(expand.grid(rep(list(0:1), K_m))); dimnames(sts) <- NULL; storage.mode(sts) <- "double"
        st_nm <- paste0("enum_states_", es$name)
        ctx$extra_data[[st_nm]] <- sts
        ctx$extra_pre <- c(ctx$extra_pre, sprintf("%s = data[\"%s\"].astype(\"float64\")", st_nm, st_nm))
        cinfos[[m]] <- list(dist = "bernoulli", K = K_m, st_nm = st_nm)
      } else {
        ci <- j2p_enum_cat_info(es, ctx$sym, data)
        Cs[m] <- as.integer(ci$C)
        cinfos[[m]] <- c(list(dist = "categorical"), ci)
      }
    }
    C_tot <- as.integer(prod(Cs))
    if (C_tot > 64L) j2p_stop("Cartesian product of enumerate() states (", C_tot, ") exceeds limit 64")
    combo <- as.matrix(expand.grid(lapply(Cs, seq_len))) - 1L; dimnames(combo) <- NULL; storage.mode(combo) <- "integer"
    ctx$extra_data[["enum_combo"]] <- combo
    ctx$extra_pre <- c(ctx$extra_pre, "enum_combo = data[\"enum_combo\"].astype(\"int64\")")
    for (m in seq_len(M_e)) {
      es <- ess[[m]]; zm <- es$name; inf <- cinfos[[m]]
      if (inf$dist == "bernoulli") {
        pk_c <- E(es$args$p)$code
        add(sprintf("_lpri_%s = (%s @ pt.log(%s) + (1.0 - %s) @ pt.log(1.0 - %s))", zm, inf$st_nm, pk_c, inf$st_nm, pk_c))
      } else if (inf$kind == "p") {
        pr_c <- E(inf$expr)$code
        add(sprintf("_lpri_%s = pt.log(%s) - pt.log(pt.sum(%s))", zm, pr_c, pr_c))
      } else if (!inf$unit_varying) {
        add(sprintf("_lg_%s = %s * (%s)", zm, E(inf$k_expr)$code, E(inf$lin_expr)$code))
        add(sprintf("_lpri_%s = _lg_%s - pm.math.logsumexp(_lg_%s)", zm, zm, zm))
      } else {
        add(sprintf("_lg_%s = (%s)[:, None] * (%s)[None, :]", zm, E(inf$lin_expr)$code, E(inf$k_expr)$code))
        add(sprintf("_lpri_%s = _lg_%s - pm.math.logsumexp(_lg_%s, axis=1, keepdims=True)", zm, zm, zm))
      }
    }
    c_syms <- paste0("_c_", z_nms)
    st_syms <- paste0("_st_", z_nms)
    add("_cols_all = []")
    add(sprintf("for _g_enum in range(%d):", C_tot))
    for (m in seq_len(M_e)) {
      add(sprintf("    %s = int(enum_combo[_g_enum, %d])", c_syms[m], m - 1L))
      if (cinfos[[m]]$dist == "bernoulli") {
        add(sprintf("    %s = %s[%s]", st_syms[m], cinfos[[m]]$st_nm, c_syms[m]))
        ctx$sym[[st_syms[m]]] <- list(type = "real", dims = cinfos[[m]]$K)
      }
    }
    prior_terms <- vapply(seq_len(M_e), \(m) {
      zm <- z_nms[m]; inf <- cinfos[[m]]
      if (inf$dist == "categorical" && isTRUE(inf$unit_varying)) sprintf("_lpri_%s[:, %s]", zm, c_syms[m])
      else sprintf("_lpri_%s[%s]", zm, c_syms[m])
    }, "")
    unit_env <- new.env(parent = emptyenv()); unit_env$unit_expr <- NULL
    ctx$enum_c_names <- c_syms
    subst_all <- function(ex) {
      for (m in seq_len(M_e)) ex <- j2p_enum_subst(ex, z_nms[m], c_syms[m], as.name(st_syms[m]), unit_env)
      ex
    }
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      dr <- E(subst_all(ds$value))
      add(sprintf("    %s = %s", j2p_py_id(ds$name), dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    obs_terms <- character()
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]; onm <- os$name
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else subst_all(a))
      os_tmp <- os; os_tmp$args <- args_sub
      dist_call <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\", ", onm), "pm.\\1.dist(", pymc_dist(os_tmp))
      o_expr <- sprintf("data_%s", onm)
      if (os$dist %in% c("ordered_logistic", "ordered_probit", "categorical")) o_expr <- sprintf("data_%s - 1", onm)
      ll_nm <- paste0("_ll_", onm, "_all")
      add(sprintf("    %s = pm.logp(%s, %s)", ll_nm, dist_call, o_expr))
      obs_terms <- c(obs_terms, ll_nm)
    }
    ctx$enum_c_names <- NULL
    ll_sum <- paste(obs_terms, collapse = " + ")
    lpri_sum <- paste(prior_terms, collapse = " + ")
    if (is.null(unit_env$unit_expr)) {
      add(sprintf("    _cols_all.append(%s + %s)", lpri_sum, ll_sum))
    } else {
      u_code <- j2p_expr(unit_env$unit_expr, ctx, index_ctx = TRUE)$code
      add(sprintf("    _cols_all.append(%s + pt.inc_subtensor(pt.zeros(%s)[%s], %s))", lpri_sum, Nu_c, u_code, ll_sum))
    }
    add("_lp_mat_all = pt.stack(_cols_all, axis=1)")
    add("pm.Potential(\"enum_marginal\", pt.sum(pm.math.logsumexp(_lp_mat_all, axis=1)))")
  } else if (!is.null(ei)) {
    es <- ei$enum_s
    z_nm <- ei$z_nm
    dims_e <- j2p_eval_dim(es$dim, data)
    N_u <- as.integer(dims_e[1])
    Nu_c <- if (is.name(es$dim)) j2p_py_id(as.character(es$dim)) else as.character(N_u)
    c_sym <- paste0("_c_", z_nm)
    st_sym <- paste0("_st_", z_nm)
    if (identical(es$dist, "bernoulli")) {
      if (length(dims_e) != 2L) j2p_stop("enumerate(bernoulli()) expects 2D dim = c(N, K)")
      K <- as.integer(dims_e[2])
      if (K > 6L) j2p_stop("enumerate(bernoulli()) with K = ", K, " (> 6, 2^K > 64) is too large to enumerate")
      C <- as.integer(2L^K)
      states <- as.matrix(expand.grid(rep(list(0:1), K)))
      dimnames(states) <- NULL
      storage.mode(states) <- "double"
      st_nm <- paste0("enum_states_", z_nm)
      ctx$extra_data[[st_nm]] <- states
      ctx$extra_pre <- c(ctx$extra_pre, sprintf("%s = data[\"%s\"].astype(\"float64\")", st_nm, st_nm))
      pk_c <- E(es$args$p)$code
      add(sprintf("_lpri_%s = (%s @ pt.log(%s) + (1.0 - %s) @ pt.log(1.0 - %s))[None, :]", z_nm, st_nm, pk_c, st_nm, pk_c))
      ctx$sym[[st_sym]] <- list(type = "real", dims = K)
    } else {
      ci <- j2p_enum_cat_info(es, ctx$sym, data)
      C <- as.integer(ci$C)
      if (ci$kind == "p") {
        pr_c <- E(ci$expr)$code
        add(sprintf("_lpri_%s = (pt.log(%s) - pt.log(pt.sum(%s)))[None, :]", z_nm, pr_c, pr_c))
      } else if (!ci$unit_varying) {
        k_c <- E(ci$k_expr)$code
        lin_c <- E(ci$lin_expr)$code
        add(sprintf("_lg_%s = %s * (%s)", z_nm, k_c, lin_c))
        add(sprintf("_lpri_%s = (_lg_%s - pm.math.logsumexp(_lg_%s))[None, :]", z_nm, z_nm, z_nm))
      } else {
        k_c <- E(ci$k_expr)$code
        lin_c <- E(ci$lin_expr)$code
        add(sprintf("_lg_%s = (%s)[:, None] * (%s)[None, :]", z_nm, lin_c, k_c))
        add(sprintf("_lpri_%s = _lg_%s - pm.math.logsumexp(_lg_%s, axis=1, keepdims=True)", z_nm, z_nm, z_nm))
      }
    }
    add(sprintf("_cols_%s = []", z_nm))
    add(sprintf("for %s in range(%d):", c_sym, C))
    if (identical(es$dist, "bernoulli")) {
      add(sprintf("    %s = %s[%s]", st_sym, paste0("enum_states_", z_nm), c_sym))
    }
    unit_env <- new.env(parent = emptyenv())
    unit_env$unit_expr <- NULL
    ctx$enum_c_name <- c_sym
    st_row_ast <- as.name(st_sym)
    for (di in ei$det_idx) {
      ds <- stmts[[di]]
      val_sub <- j2p_enum_subst(ds$value, z_nm, c_sym, st_row_ast, unit_env)
      dr <- E(val_sub)
      add(sprintf("    %s = %s", j2p_py_id(ds$name), dr$code))
      ctx$sym[[ds$name]] <- list(type = "real", dims = dr$shape$dims)
    }
    obs_terms <- character()
    for (oi in ei$obs_idx) {
      os <- stmts[[oi]]
      onm <- os$name
      args_sub <- lapply(os$args, \(a) if (is.null(a)) NULL else j2p_enum_subst(a, z_nm, c_sym, st_row_ast, unit_env))
      os_tmp <- os
      os_tmp$args <- args_sub
      dist_call <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\", ", onm), "pm.\\1.dist(", pymc_dist(os_tmp))
      o_expr <- sprintf("data_%s", onm)
      if (os$dist %in% c("ordered_logistic", "ordered_probit", "categorical")) o_expr <- sprintf("data_%s - 1", onm)
      ll_nm <- paste0("_ll_", onm, "_", z_nm)
      add(sprintf("    %s = pm.logp(%s, %s)", ll_nm, dist_call, o_expr))
      obs_terms <- c(obs_terms, ll_nm)
    }
    ctx$enum_c_name <- NULL
    ll_sum <- paste(obs_terms, collapse = " + ")
    if (is.null(unit_env$unit_expr)) {
      add(sprintf("    _cols_%s.append(%s)", z_nm, ll_sum))
    } else {
      u_code <- j2p_expr(unit_env$unit_expr, ctx, index_ctx = TRUE)$code
      add(sprintf("    _cols_%s.append(pt.inc_subtensor(pt.zeros(%s)[%s], %s))", z_nm, Nu_c, u_code, ll_sum))
    }
    add(sprintf("_lp_mat_%s = _lpri_%s + pt.stack(_cols_%s, axis=1)", z_nm, z_nm, z_nm))
    add(sprintf("pm.Potential(\"%s_marginal\", pt.sum(pm.math.logsumexp(_lp_mat_%s, axis=1)))", z_nm, z_nm))
  }

  # ---- 資料前置：純量、數值向量、索引（0-based） ----
  used <- unique(unlist(regmatches(body, gregexpr("\\b[A-Za-z_][A-Za-z0-9_]*\\b", body))))
  pre <- c("import json", "import numpy as np", "import pymc as pm", "import pytensor.tensor as pt", "",
           "# generated by jaba.ir::jaba_to_pymc() from a jaba_model()",
           sprintf("with open(\"%s\") as f:", data_file),
           "    data = {k: np.asarray(v) for k, v in json.load(f).items()}")
  # 模式沒有讀的資料不進程式：它可能剛好和程式自己的名稱相同
  read <- all.vars(model$expr)
  for (nm in intersect(scalar_data, read)) {
    vnm <- j2p_py_id(nm)
    if (vnm %in% used) pre <- c(pre, sprintf("%s = data[\"%s\"].item()", vnm, nm))
  }
  for (nm in intersect(names(data), read)) {
    if (paste0("data_", nm) %in% used) pre <- c(pre, sprintf("data_%s = data[\"%s\"]", nm, nm))
    if (paste0(nm, "_idx") %in% used) pre <- c(pre, sprintf("%s_idx = data[\"%s\"].astype(\"int64\") - 1", nm, nm))
  }
  pre <- c(pre, ctx$extra_pre)
  j2p_stop_twice(intersect(names(ctx$extra_data), intersect(names(data), read)))
  lines <- c(pre, body)
  assigned <- sub(" = .*", "", trimws(grep("^(    )?[A-Za-z][A-Za-z0-9_]* = ", lines, value = TRUE)))
  # 只有一個值的觀測變數先讀成數字，再是模式的節點：同一個量
  j2p_stop_twice(setdiff(assigned[duplicated(assigned)], intersect(names(data), vapply(stmts, `[[`, "", "name"))))
  out_data <- data
  for (nm in names(ctx$extra_data)) out_data[[nm]] <- ctx$extra_data[[nm]]
  code <- c(pre, "", "with pm.Model() as model:", body)
  code <- paste(code, collapse = "\n")
  # |> fix() 的原始遮罩（含 NA）程式不讀（讀 *_fix_val／*_free_idx），不回傳；程式有讀的欄位一律留著
  unused_na <- vapply(names(out_data), \(nm) anyNA(out_data[[nm]]) &&
    !grepl(sprintf('data["%s"]', nm), code, fixed = TRUE), logical(1))
  list(code = code, data = out_data[!unused_na])
}

# 寫出 JSON（PyMC 讀）：矩陣依列存，數字不截位；含 NA 的欄位（|> fix() 的原始遮罩）不寫，
# 轉出的程式只讀 *_fix_val／*_free_idx（原型由呼叫端自己濾，見 verify_fix_iw_pymc.R）
write_pymc_data <- function(data, path) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("write_pymc_data() needs the jsonlite package", call. = FALSE)
  }
  keep <- !vapply(data, anyNA, logical(1))
  jsonlite::write_json(lapply(data[keep], \(x) if (is.matrix(x)) x else as.vector(x)), path,
    digits = NA, auto_unbox = TRUE, matrix = "rowmajor")
  invisible(path)
}
