# 層次指定：IR 進、IR 出（PyMC 的 marginalize / pymc-extras 的改寫是同一個想法：層次是作用在模式圖上的轉換）。
# ir_layer() 只讀 IR 與資料，檢查層次合法，回傳加上 $layer 的 IR；codegen（jaba_build()）只讀 $layer，
# 不再自己推算。這樣每一層的決定（哪些元素估計、哪些列進目標函數、哪些宣告在邊際化區塊裡）可以不經過
# codegen 單獨測試，oracle 與 simulate 也讀同一份。
#
# $layer 的欄位：
#   vars        各層的變數（fixed、random、sr、marginalize、log_par、pd_par）
#   bayes       fixed 的先驗是否進目標函數
#   idx         每個估計變數要估計的元素（變數內行優先的位置）
#   est_rows    估計元素所在的隨機列
#   calc        估計變數下游的列（ML 時不含 fixed 的先驗列）
#   mz          第一個邊際化變數的設定（marg_setup()），沒有時 NULL。變數可能不只一個：用 mz_list
#   mz_list     每個邊際化變數各一份設定，依名稱排好
#   keep_row    隨機列裡要進目標函數的：觀測列與估計元素的列
#   need_det    決定性列裡要算的：保留列的上游（其餘是生成量）
#   row_in_obj  每一列是否進目標函數（codegen 的 decl_gids() 依這個取列）
#   row_layer   每一列的角色："data"、"fixed"、"random"、"sr"、"marginalize"、"determ"，不進目標函數的是 "out"
#   transform   每個 fixed 變數的值空間變換（kind："identity"、"log"、"simplex"、"pd"，與 info；見 transform.R）
ir_layer <- function(ir, data, fixed = character(), random = character(), sr = character(),
                     marginalize = character(), log_par = character(), pd_par = character(),
                     ordered_par = list(), bayes = FALSE) {
  ord_names <- if (is.character(ordered_par)) ordered_par else (names(ordered_par) %||% character())
  check_layers(ir, data, fixed, random, sr, marginalize, log_par, pd_par, ordered_par = ord_names)
  check_missing(ir, data, c(fixed, random, sr, marginalize))
  vars_est <- c(fixed, random, sr)
  idx <- lapply(setNames(vars_est, vars_est), \(v) ir_est_elems(ir, v))
  est_rows <- unlist(lapply(vars_est, \(v) {
    r <- ir$def[[v]][idx[[v]]]
    r[!is.na(r) & ir$row_stoch[r]]
  }), use.names = FALSE)
  n_row <- ir_n_rows(ir)
  calc <- logical(n_row)
  calc[ir_var_dependents(ir, vars_est)] <- TRUE
  if (!bayes) calc[ir_var_rows(ir, fixed)] <- FALSE

  # 邊際化的離散索引節點（支援單一與多組離散變數，以及一階離散馬可夫鏈 LTA/HMM）
  mz <- NULL
  mz_list <- NULL
  if (length(marginalize) >= 1L) {
    bad_m <- intersect(marginalize, vars_est)
    if (length(bad_m) > 0L) stop("marginalize: ", paste(bad_m, collapse = ", "), " must not be in fixed/random/sr")
    mz_list <- stats::setNames(lapply(marginalize, \(zv) marg_setup(ir, zv)), marginalize)
    mz <- mz_list[[1L]]
    # Laplace 變數碰到邊際化區塊時，被積函數是各類別的混合（多峰），Laplace 只抓一個峰，一律攔截
    for (zv in marginalize) {
      mz_i <- mz_list[[zv]]
      lap_in_block <- Filter(\(v) {
        deps <- ir_var_dependents(ir, v, self = FALSE)
        any(!is.na(mz_i$label[deps]))
      }, random)
      if (length(lap_in_block) > 0) {
        stop("marginalize: ", paste(lap_in_block, collapse = ", "), " (in `random`) enter the declarations summed over ",
          zv, ". Given the data, the integrand of a Laplace variable is then a mixture over the classes ",
          "and can have several modes, so the Laplace approximation can be badly wrong. Put it in `sr` instead, ",
          "or integrate it analytically (for Gaussian outcomes, a dmnorm with the implied covariance).", call. = FALSE)
      }
    }
  }
  # 不是資料、也不估計的隨機列（例如資料裡的 NA）積分為 1，不算
  keep_row <- ir$row_obs
  keep_row[est_rows] <- TRUE
  # 決定性列只留往下（經過隨機列也算）碰得到保留列的。其餘是生成量（例如 y_rep 的平均、事後的差值），
  # 每次評估都算是白工；要它們的值時由 jaba_values() 在 IR 上算
  kept_rows <- which(keep_row)
  need_det <- logical(n_row)
  need_det[c(kept_rows, ir_ancestors(ir, kept_rows))] <- TRUE
  # 一列進不進目標函數：決定性列看 need_det；隨機列要是保留列，且在估計變數下游，
  # 或在任一邊際化區塊裡（給定 z 時它們不再是常數）
  all_block_decl <- if (is.null(mz_list)) integer() else unique(unlist(lapply(mz_list, `[[`, "block_decl"), use.names = FALSE))
  in_block_row <- ir$row_decl %in% all_block_decl
  row_in_obj <- ifelse(ir$row_stoch, keep_row & (calc | in_block_row), need_det)

  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  row_var <- target_of[ir$row_decl]
  layer_of <- c(setNames(rep("fixed", length(fixed)), fixed), setNames(rep("random", length(random)), random),
    setNames(rep("sr", length(sr)), sr), setNames(rep("marginalize", length(marginalize)), marginalize))
  row_layer <- ifelse(!ir$row_stoch, "determ", ifelse(ir$row_obs, "data", unname(layer_of[row_var])))
  row_layer[is.na(row_layer)] <- "out"
  row_layer[!row_in_obj] <- "out"
  # z 的列不經 decl_gids()：codegen 對 z 的宣告另外產生加總（含部分觀測的遮罩）
  if (!is.null(mz_list)) {
    for (mz_i in mz_list) row_layer[mz_i$z_gid] <- "marginalize"
  }
  transform <- transform_plan(ir, fixed, log_par, pd_par, idx, ordered_par = ordered_par)
  ir$layer <- list(vars = list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par,
    pd_par = pd_par, ordered_par = ord_names), bayes = bayes, idx = idx, est_rows = est_rows, calc = calc,
    mz = mz, mz_list = mz_list, keep_row = keep_row, need_det = need_det, row_in_obj = row_in_obj,
    row_layer = row_layer, transform = transform)
  ir
}
