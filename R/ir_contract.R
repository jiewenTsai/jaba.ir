# Layer 1 (jaba.ir) Contract: ir_validate() & ir_to_rtmb()
# Zero RTMB / TMB / torch dependency.

# layer = FALSE：只檢查圖（ir_compile() 的結果，還沒分層）
ir_validate <- function(ir, layer = TRUE) {
  if (!is.list(ir)) {
    stop("jaba.ir: `ir` must be a list", call. = FALSE)
  }
  if (!layer) {
    ir_check_graph(ir)
    ir_check_cycles(ir)
    return(invisible(TRUE))
  }
  req <- c("values", "layer")
  miss <- setdiff(req, names(ir))
  if (length(miss) > 0L) {
    stop(sprintf("jaba.ir: `ir` is missing required field(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  }
  if (!is.list(ir$layer) || is.null(ir$layer$transform)) {
    stop("jaba.ir: `ir$layer$transform` is required", call. = FALSE)
  }
  kinds <- vapply(ir$layer$transform, \(x) x$kind %||% "", character(1))
  bad <- setdiff(unique(kinds), c("identity", "log", "logit", "simplex", "pd", "ordered", "bounds"))
  if (length(bad) > 0L) {
    stop(sprintf("jaba.ir: unknown transform kind(s): %s", paste(bad, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(ir$decls)) {
    ir_check_graph(ir)
    ir_check_cycles(ir)
    ir_check_layer_rows(ir)
    ir_check_held(ir)
  }
  invisible(TRUE)
}

ir_to_rtmb <- function(model) {
  if (!is.list(model) || is.null(model$ir)) {
    stop("jaba.ir: `ir_to_rtmb()` requires a built model containing `$ir`", call. = FALSE)
  }
  ir_validate(model$ir)
  if (is.null(model$obj)) {
    stop("jaba.ir: `ir_to_rtmb()` requires compiled RTMB objective `$obj`", call. = FALSE)
  }
  list(
    backend = "rtmb",
    obj = model$obj,
    ir = model$ir,
    layers = model$layers,
    idx = model$idx
  )
}
