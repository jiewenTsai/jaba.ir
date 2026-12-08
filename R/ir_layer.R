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
#   mz          邊際化的設定（marg_setup()），沒有時 NULL
#   keep_row    隨機列裡要進目標函數的：觀測列與估計元素的列
#   need_det    決定性列裡要算的：保留列的上游（其餘是生成量）
#   row_in_obj  每一列是否進目標函數（codegen 的 decl_gids() 依這個取列）
#   row_layer   每一列的角色："data"、"fixed"、"random"、"sr"、"marginalize"、"determ"，不進目標函數的是 "out"
#   transform   每個 fixed 變數的值空間變換（kind："identity"、"log"、"simplex"、"pd"，與 info；見 transform.R）
ir_layer <- function(ir, data, fixed = character(), random = character(), sr = character(),
                     marginalize = character(), log_par = character(), pd_par = character(), bayes = FALSE) {
  check_layers(ir, data, fixed, random, sr, marginalize, log_par, pd_par)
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

  # 邊際化的離散索引節點
  mz <- NULL
  if (length(marginalize) > 1) stop("marginalize: one variable at a time for now")
  if (length(marginalize) == 1) {
    if (marginalize %in% vars_est) stop("marginalize: ", marginalize, " must not be in fixed/random/sr")
    mz <- marg_setup(ir, marginalize)
    # Laplace 變數碰到邊際化區塊時，被積函數是各類別的混合（多峰），Laplace 只抓一個峰。
    # 實測（2 類 GMM，隨機截距與斜率放 random）：-logLik 多 170，參數也錯，而且沒有任何警告。
    # sr 沒有這個問題（格點加總對混合一樣準），所以只擋 random
    # 用圖的相依性判斷（經過中間的確定性節點也算；也包括影響 z 先驗的情形）
    lap_in_block <- Filter(\(v) {
      deps <- ir_var_dependents(ir, v, self = FALSE)
      any(!is.na(mz$label[deps]))
    }, random)
    if (length(lap_in_block) > 0) {
      stop("marginalize: ", paste(lap_in_block, collapse = ", "), " (in `random`) enter the declarations summed over ",
        marginalize, ". Given the data, the integrand of a Laplace variable is then a mixture over the classes ",
        "and can have several modes, so the Laplace approximation can be badly wrong. Put it in `sr` instead, ",
        "or integrate it analytically (for Gaussian outcomes, a dmnorm with the implied covariance).", call. = FALSE)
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
  # 或在邊際化區塊裡（給定 z 時它們不再是常數）
  in_block_row <- if (is.null(mz)) logical(n_row) else ir$row_decl %in% mz$block_decl
  row_in_obj <- ifelse(ir$row_stoch, keep_row & (calc | in_block_row), need_det)

  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  row_var <- target_of[ir$row_decl]
  layer_of <- c(setNames(rep("fixed", length(fixed)), fixed), setNames(rep("random", length(random)), random),
    setNames(rep("sr", length(sr)), sr), setNames(rep("marginalize", length(marginalize)), marginalize))
  row_layer <- ifelse(!ir$row_stoch, "determ", ifelse(ir$row_obs, "data", unname(layer_of[row_var])))
  row_layer[is.na(row_layer)] <- "out"
  row_layer[!row_in_obj] <- "out"
  # z 的列不經 decl_gids()：codegen 對 z 的宣告另外產生加總（含部分觀測的遮罩）
  if (!is.null(mz)) row_layer[mz$z_gid] <- "marginalize"
  transform <- transform_plan(ir, fixed, log_par, pd_par, idx)
  ir$layer <- list(vars = list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par,
    pd_par = pd_par), bayes = bayes, idx = idx, est_rows = est_rows, calc = calc, mz = mz, keep_row = keep_row,
    need_det = need_det, row_in_obj = row_in_obj, row_layer = row_layer, transform = transform)
  ir
}
