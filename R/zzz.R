# jaba.rtmb（RTMB 套件，2026-12-24 前叫 jaba）自己的物件：使用者登記表 .jaba_reg、密度表 vec_dist、函數表 vec_fun。
# 從 jaba 拆出 jaba.ir 時（2026-12-10）這些留在 jaba，jaba.ir 直接寫名稱找不到（2026-12-21 修正）。
# jaba 的命名空間已載入時從那裡取；沒有時回傳 NULL，由呼叫端決定怎麼辦
jaba_side <- function(name) {
  if (!isNamespaceLoaded("jaba.rtmb")) return(NULL)
  ns <- asNamespace("jaba.rtmb")
  if (exists(name, envir = ns, inherits = FALSE)) get(name, envir = ns, inherits = FALSE) else NULL
}
# jaba 的密度表或函數表加上使用者用 jaba_register() 登記的（同 jaba 的 build.R）；jaba 沒載入時是 NULL
jaba_table <- function(kind = c("dist", "fun")) {
  kind <- match.arg(kind)
  base <- jaba_side(if (kind == "dist") "vec_dist" else "vec_fun")
  if (!is.list(base)) return(NULL)
  reg <- jaba_side(".jaba_reg")
  utils::modifyList(base, if (!is.null(reg)) reg[[kind]] %||% list() else list())
}
