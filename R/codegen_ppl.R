# 轉譯的 Stan 與 PyMC 輸出端（核心在 codegen_core.R）

j2p_pos_lam <- function(s, data) {
  u <- j2p_const(s$args$u, data); a <- j2p_const(s$args$alpha %||% 0.01, data)
  if (is.null(u) || is.null(a)) j2p_stop("pc_sd(u, alpha) needs constant u and alpha")
  -log(a) / u
}

# 長度 → Stan 裡的尺寸名稱（優先用資料裡同值、而且出現在 dim = 的整數純量）
j2p_size_namer <- function(data, stmts) {
  dim_syms <- unique(unlist(lapply(stmts, \(s) if (!is.null(s$dim)) all.vars(s$dim))))
  scal <- names(data)[vapply(data, \(x) length(x) == 1L && is.numeric(x) && x == round(x), logical(1))]
  scal <- c(intersect(dim_syms, scal), setdiff(scal, dim_syms))
  extra <- list()
  env <- environment()
  list(
    get = function(L, hint) {
      hit <- scal[vapply(scal, \(nm) data[[nm]] == L, logical(1))]
      if (length(hit)) return(hit[1])
      old <- names(env$extra)[vapply(env$extra, \(v) v == L, logical(1))]
      if (length(old)) return(old[1])
      nm <- paste0("n_", hint)
      while (nm %in% names(data) || nm %in% names(env$extra)) nm <- paste0(nm, "_")
      env$extra[[nm]] <- as.integer(L)
      nm
    },
    extra = function() env$extra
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
  ctx$stan_int <- character(); ctx$stan_real <- character()
  ctx$need_gather2 <- FALSE; ctx$need_pcm <- FALSE; ctx$need_tppcm <- FALSE
  ctx$need_ald <- FALSE; ctx$need_shash <- FALSE
  ctx$need_pow_prod <- FALSE; ctx$need_pow_prod_mat <- FALSE
  ctx$enum_c_name <- NULL
  ctx$extra_data <- list(); ctx$extra_decls <- character(); ctx$skip_data <- character()
  ei <- j2p_enum_info(stmts)
  defer_idx <- if (is.null(ei)) integer() else c(ei$enum_idx, ei$det_idx, ei$obs_idx)
  sizer <- j2p_size_namer(data, stmts)
  B <- list(par = character(), tpar = character(), model = character(), gq = character(), tdata = character())
  add <- function(block, ...) B[[block]] <<- c(B[[block]], paste0(...))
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
  uses_param <- function(e) any(vapply(all.vars(e), \(v) !is.null(ctx$sym[[v]]) && !isTRUE(ctx$sym[[v]]$is_data), logical(1)))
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
      j2p_stop("Stan: distribution `", s$dist, "()` is not mapped yet"))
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
        add("model", sprintf("%s ~ %s;", nm, stan_dist(s)))
      }
      next
    }
    # ---- 參數 ----
    sh <- j2p_param_shape(s, data, ctx$sym)
    b <- j2p_bounds(s, data)
    if (s$dist == "lkj_corr") {
      K <- j2p_dim_code(s, data, sizer, nm)
      add("par", sprintf("cholesky_factor_corr[%s] L_%s;", K, nm))
      add("model", sprintf("L_%s ~ lkj_corr_cholesky(%s);", nm, E(s$args$eta)$code))
      add("tpar", sprintf("corr_matrix[%s] %s = multiply_lower_tri_self_transpose(L_%s);", K, nm, nm))
      ctx$sym[[nm]] <- c(sh, list(chol = paste0("L_", nm)))
      next
    }
    if (s$dist == "inv_wishart") {
      Kc <- sizer$get(sh$dims[1], paste0(nm, "_k"))
      add("par", sprintf("cov_matrix[%s] %s;", Kc, nm))
      add("model", sprintf("%s ~ inv_wishart(%s, %s);", nm, E(s$args$nu)$code, E(s$args$Sigma)$code))
      ctx$sym[[nm]] <- sh
      next
    }
    if (s$dist == "dirichlet") {
      alpha_r <- E(s$args$alpha)
      Kc <- sizer$get(sh$dims[length(sh$dims)], paste0(nm, "_k"))
      if (length(sh$dims) == 1L) {
        add("par", sprintf("simplex[%s] %s;", Kc, nm))
        add("model", sprintf("%s ~ dirichlet(%s);", nm, alpha_r$code))
      } else {
        Mc <- sizer$get(sh$dims[1], paste0(nm, "1"))
        add("par", sprintf("array[%s] simplex[%s] %s;", Mc, Kc, nm))
        add("model", sprintf("for (r in 1:%s) %s[r] ~ dirichlet(%s);", Mc, nm, alpha_r$code))
        sh$rows_array <- TRUE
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
        add("par", sprintf("matrix[%s, %s] z_%s;", Nc, Kc, nm))
        add("tpar", sprintf("matrix[%s, %s] %s = rep_matrix(%s', %s) + z_%s * (%s)';", Nc, Kc, nm, mu, Nc, nm, chol))
        add("model", sprintf("to_vector(z_%s) ~ std_normal();", nm))
      } else {
        add("par", sprintf("matrix[%s, %s] %s;", Nc, Kc, nm))
        add("model", sprintf("for (n in 1:%s) %s[n] ~ multi_normal_cholesky(%s, %s);", Nc, nm, mu, chol))
      }
      ctx$sym[[nm]] <- sh; next
    }
    dimc <- if (length(sh$dims)) j2p_dim_code(s, data, sizer, nm) else character()
    if (!is.null(s$ordered)) {
      if (length(sh$dims) == 1L) {
        add("par", sprintf("ordered[%s] %s;", dimc[1], nm))
        add("model", sprintf("%s ~ %s;", nm, stan_dist(s)))
      } else if (length(sh$dims) == 2L) {
        add("par", sprintf("array[%s] ordered[%s] %s;", dimc[1], dimc[2], nm))
        add("model", sprintf("for (r in 1:%s) %s[r] ~ %s;", dimc[1], nm, stan_dist(s)))
        sh$rows_array <- TRUE
      } else j2p_stop("ordered() on `", nm, "` needs 1 or 2 dims")
      ctx$sym[[nm]] <- sh; next
    }
    if (!is.null(s$fix)) {
      mask <- eval(s$fix, envir = data, enclos = baseenv())
      ctx$skip_data <- union(ctx$skip_data, all.vars(s$fix))
      if (!is.numeric(mask)) j2p_stop("fix() mask for `", nm, "` must be numeric")
      if (length(sh$dims) == 1L) {
        if (length(mask) != sh$dims[1]) j2p_stop("fix() mask length mismatch for `", nm, "`")
        free_idx <- which(is.na(mask))
        fv <- ifelse(is.na(mask), 0.0, as.numeric(mask))
        n_free <- as.integer(length(free_idx))
        fv_nm <- paste0(nm, "_fix_val")
        fi_nm <- paste0(nm, "_free_idx")
        nf_nm <- paste0("n_free_", nm)
        ctx$extra_data[[fv_nm]] <- fv
        ctx$extra_data[[fi_nm]] <- as.integer(free_idx)
        ctx$extra_data[[nf_nm]] <- n_free
        ctx$extra_decls <- c(ctx$extra_decls,
          sprintf("int<lower=0> %s;", nf_nm),
          sprintf("vector[%s] %s;", dimc[1], fv_nm),
          sprintf("array[%s] int %s;", nf_nm, fi_nm))
        add("par", sprintf("vector%s[%s] %s_free;", bnd(b), nf_nm, nm))
        add("tpar", sprintf("vector[%s] %s = %s;", dimc[1], nm, fv_nm))
        add("tpar", sprintf("for (k in 1:%s) %s[%s[k]] = %s_free[k];", nf_nm, nm, fi_nm, nm))
      } else if (length(sh$dims) == 2L) {
        if (!is.matrix(mask) || !identical(as.integer(dim(mask)), sh$dims)) {
          j2p_stop("fix() mask dims mismatch for `", nm, "`")
        }
        rc <- which(is.na(mask), arr.ind = TRUE)
        fv <- matrix(ifelse(is.na(mask), 0.0, as.numeric(mask)), nrow = sh$dims[1], ncol = sh$dims[2])
        n_free <- as.integer(nrow(rc))
        fv_nm <- paste0(nm, "_fix_val")
        fr_nm <- paste0(nm, "_free_r")
        fc_nm <- paste0(nm, "_free_c")
        nf_nm <- paste0("n_free_", nm)
        ctx$extra_data[[fv_nm]] <- fv
        ctx$extra_data[[fr_nm]] <- as.integer(rc[, 1])
        ctx$extra_data[[fc_nm]] <- as.integer(rc[, 2])
        ctx$extra_data[[nf_nm]] <- n_free
        ctx$extra_decls <- c(ctx$extra_decls,
          sprintf("int<lower=0> %s;", nf_nm),
          sprintf("matrix[%s, %s] %s;", dimc[1], dimc[2], fv_nm),
          sprintf("array[%s] int %s;", nf_nm, fr_nm),
          sprintf("array[%s] int %s;", nf_nm, fc_nm))
        add("par", sprintf("vector%s[%s] %s_free;", bnd(b), nf_nm, nm))
        add("tpar", sprintf("matrix[%s, %s] %s = %s;", dimc[1], dimc[2], nm, fv_nm))
        add("tpar", sprintf("for (k in 1:%s) %s[%s[k], %s[k]] = %s_free[k];", nf_nm, nm, fr_nm, fc_nm, nm))
      } else {
        j2p_stop("fix() on `", nm, "` only supports 1D or 2D parameters")
      }
      d <- stan_dist(s)
      if (!is.null(d)) add("model", sprintf("%s_free ~ %s;", nm, d))
      ctx$sym[[nm]] <- sh
      next
    }
    if (j2p_noncenter(s, ctx$sym, noncentered)) {
      mu <- E(s$args$mu); sg <- E(s$args$sigma)
      op <- if (length(sg$shape$dims) > 0L) ".*" else "*"
      add("par", sprintf("%s z_%s;", decl(sh, dimc), nm))
      add("tpar", sprintf("%s %s = %s + %s %s z_%s;", decl(sh, dimc), nm, mu$code, sg$code, op, nm))
      add("model", sprintf("z_%s ~ std_normal();", nm))
      ctx$sym[[nm]] <- sh; next
    }
    add("par", sprintf("%s %s;", decl(sh, dimc, bnd(b)), nm))
    d <- stan_dist(s)
    if (!is.null(d)) {
      tgt <- if (length(sh$dims) == 2L) sprintf("to_vector(%s)", nm) else nm
      add("model", sprintf("%s ~ %s;", tgt, d))
    }
    ctx$sym[[nm]] <- sh
  }

  # ---- 離散潛在變數 |> enumerate() 的精確單位層級 log_sum_exp 邊際化 ----
  if (!is.null(ei)) {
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
                                             unlist(lapply(s$args, all.vars)),
                                             unlist(lapply(s$censor, all.vars)),
                                             if (s$role == "obs") s$name,
                                             all.vars(s$dim %||% quote(x))))))
  used <- setdiff(intersect(used, names(data)), ctx$skip_data)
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
  scal_extra <- setdiff(intersect(need_sizes, names(data)[vapply(data, \(x) length(x) == 1L, logical(1))]), used)
  for (nm in scal_extra) { sdata[[nm]] <- as.integer(data[[nm]]) }
  all_extra_sizes <- unique(c(scal_extra, size_decl))
  dlines <- c(sprintf("int<lower=0> %s;", all_extra_sizes), dlines, ctx$extra_decls)
  for (nm in names(ctx$extra_data)) sdata[[nm]] <- ctx$extra_data[[nm]]
  is_scal <- grepl("^(int|real)", dlines)
  dlines <- c(dlines[is_scal], dlines[!is_scal])
  for (nm in size_decl) sdata[[nm]] <- ex[[nm]]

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
  ctx$enum_c_name <- NULL
  ctx$extra_data <- list(); ctx$extra_pre <- character()
  ei <- j2p_enum_info(stmts)
  defer_idx <- if (is.null(ei)) integer() else c(ei$enum_idx, ei$det_idx, ei$obs_idx)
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
      add(sprintf("%s = %s", vnm, pymc_dist(s, obs = o))); next
    }
    sh <- j2p_param_shape(s, data, ctx$sym)
    if (s$dist == "dirichlet") {
      a_c <- E(s$args$alpha)$code
      if (length(sh$dims) == 1L) {
        add(sprintf("%s = pm.Dirichlet(\"%s\", a=%s)", vnm, nm, a_c))
      } else {
        add(sprintf("%s = pm.Dirichlet(\"%s\", a=%s, shape=%s)", vnm, nm, a_c, shp(s, sh)))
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
    if (s$dist == "lkj_corr") {
      K <- shp(s, list(dims = sh$dims[1]))
      # PyMC 6 的 LKJCorr 回傳相關矩陣的 Cholesky 因子 L（同 Stan 的 cholesky_factor_corr）
      add(sprintf("L_%s = pm.LKJCorr(\"L_%s\", n=%s, eta=%s)", nm, nm, K, E(s$args$eta)$code))
      add(sprintf("%s = pm.Deterministic(\"%s\", L_%s @ L_%s.T)", vnm, nm, nm, nm))
      ctx$sym[[nm]] <- c(sh, list(chol = paste0("L_", nm))); next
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
      add(sprintf("chol_%s = %s", nm, chol))
      sp <- if (length(sh$dims) == 2L) sprintf("(%s, %d)", if (is.name(s$dim)) j2p_py_id(as.character(s$dim)) else sh$dims[1], sh$dims[2]) else as.character(sh$dims)
      if (length(sh$dims) == 2L && j2p_noncenter(s, ctx$sym, noncentered)) {
        add(sprintf("z_%s = pm.Normal(\"z_%s\", 0.0, 1.0, shape=%s)", nm, nm, sp))
        add(sprintf("%s = %s + z_%s @ chol_%s.T", vnm, mu, nm, nm))
      } else {
        add(sprintf("%s = pm.MvNormal(\"%s\", mu=%s, chol=chol_%s, shape=%s)", vnm, nm, mu, nm, sp))
      }
      ctx$sym[[nm]] <- sh; next
    }
    sp <- shp(s, sh)
    if (!is.null(s$fix)) {
      mask <- eval(s$fix, envir = data, enclos = baseenv())
      if (!is.numeric(mask)) j2p_stop("fix() mask for `", nm, "` must be numeric")
      inner_dist <- pymc_dist(s, shape = NULL)
      if (length(sh$dims) == 1L) {
        free_idx <- which(is.na(mask))
        fv <- ifelse(is.na(mask), 0.0, as.numeric(mask))
        n_free <- as.integer(length(free_idx))
        fv_nm <- paste0(nm, "_fix_val")
        fi_nm <- paste0(nm, "_free_idx")
        ctx$extra_data[[fv_nm]] <- fv
        ctx$extra_data[[fi_nm]] <- as.integer(free_idx - 1L)
        ctx$extra_pre <- c(ctx$extra_pre,
          sprintf("%s = data[\"%s\"].astype(\"float64\")", fv_nm, fv_nm),
          sprintf("%s = data[\"%s\"].astype(\"int64\")", fi_nm, fi_nm))
        free_call <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\"", nm), sprintf("pm.\\1(\"%s_free\"", nm), inner_dist)
        free_call <- sub("\\)$", sprintf(", shape=%d)", n_free), free_call)
        add(sprintf("%s_free = %s", nm, free_call))
        add(sprintf("%s = pm.Deterministic(\"%s\", pt.set_subtensor(pt.as_tensor_variable(%s)[%s], %s_free))",
                    vnm, nm, fv_nm, fi_nm, nm))
      } else if (length(sh$dims) == 2L) {
        rc <- which(is.na(mask), arr.ind = TRUE)
        fv <- matrix(ifelse(is.na(mask), 0.0, as.numeric(mask)), nrow = sh$dims[1], ncol = sh$dims[2])
        n_free <- as.integer(nrow(rc))
        fv_nm <- paste0(nm, "_fix_val")
        fr_nm <- paste0(nm, "_free_r")
        fc_nm <- paste0(nm, "_free_c")
        ctx$extra_data[[fv_nm]] <- fv
        ctx$extra_data[[fr_nm]] <- as.integer(rc[, 1] - 1L)
        ctx$extra_data[[fc_nm]] <- as.integer(rc[, 2] - 1L)
        ctx$extra_pre <- c(ctx$extra_pre,
          sprintf("%s = data[\"%s\"].astype(\"float64\")", fv_nm, fv_nm),
          sprintf("%s = data[\"%s\"].astype(\"int64\")", fr_nm, fr_nm),
          sprintf("%s = data[\"%s\"].astype(\"int64\")", fc_nm, fc_nm))
        free_call <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\"", nm), sprintf("pm.\\1(\"%s_free\"", nm), inner_dist)
        free_call <- sub("\\)$", sprintf(", shape=%d)", n_free), free_call)
        add(sprintf("%s_free = %s", nm, free_call))
        add(sprintf("%s = pm.Deterministic(\"%s\", pt.set_subtensor(pt.as_tensor_variable(%s)[%s, %s], %s_free))",
                    vnm, nm, fv_nm, fr_nm, fc_nm, nm))
      } else {
        j2p_stop("fix() on `", nm, "` only supports 1D or 2D parameters")
      }
      ctx$sym[[nm]] <- sh
      next
    }
    if (j2p_noncenter(s, ctx$sym, noncentered)) {
      mu <- E(s$args$mu)$code; sg <- E(s$args$sigma)$code
      add(sprintf("z_%s = pm.Normal(\"z_%s\", 0.0, 1.0%s)", nm, nm, if (!is.null(sp)) paste0(", shape=", sp) else ""))
      wrap <- prod(sh$dims) <= 100
      add(if (wrap) sprintf("%s = pm.Deterministic(\"%s\", %s + %s * z_%s)", vnm, nm, mu, sg, nm) else sprintf("%s = %s + %s * z_%s", vnm, mu, sg, nm))
      ctx$sym[[nm]] <- sh; next
    }
    extra <- NULL
    if (!is.null(s$ordered)) {
      K <- sh$dims[length(sh$dims)]
      init <- sprintf("np.linspace(-1.0, 1.0, %d)", K)
      if (length(sh$dims) == 2L) init <- sprintf("np.tile(%s, (%d, 1))", init, sh$dims[1])
      extra <- c("transform=pm.distributions.transforms.ordered", paste0("initval=", init))
    }
    b <- j2p_bounds(s, data)
    if ((!is.null(s$lower) || !is.null(s$upper))) {
      inner <- sub(sprintf("^pm\\.(\\w+)\\(\"%s\", ", nm), "pm.\\1.dist(", pymc_dist(s))
      add(sprintf("%s = pm.Truncated(\"%s\", %s, lower=%s, upper=%s%s)", vnm, nm, inner, b$lo %||% "None", b$hi %||% "None",
                  if (!is.null(sp)) paste0(", shape=", sp) else ""))
    } else {
      add(sprintf("%s = %s", vnm, pymc_dist(s, shape = sp, extra = extra)))
    }
    ctx$sym[[nm]] <- sh
  }

  # ---- 離散潛在變數 |> enumerate() 的精確單位層級 logsumexp 邊際化 ----
  if (!is.null(ei)) {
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
  for (nm in scalar_data) {
    vnm <- j2p_py_id(nm)
    if (vnm %in% used) pre <- c(pre, sprintf("%s = data[\"%s\"].item()", vnm, nm))
  }
  for (nm in names(data)) {
    if (paste0("data_", nm) %in% used) pre <- c(pre, sprintf("data_%s = data[\"%s\"]", nm, nm))
    if (paste0(nm, "_idx") %in% used) pre <- c(pre, sprintf("%s_idx = data[\"%s\"].astype(\"int64\") - 1", nm, nm))
  }
  pre <- c(pre, ctx$extra_pre)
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
