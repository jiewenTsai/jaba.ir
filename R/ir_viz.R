# 統一計算圖／因子圖視覺化：Mermaid、Graphviz DOT 與零外部依賴 base R 繪圖
# 一次服務 jaba、jaba.torch、jaba.cond、jaba.code 四個前端。

ir_extract_ir_plan <- function(x) {
  if (inherits(x, "jaba_ir_graph_plan")) {
    return(list(ir = x$ir, plan = x))
  }
  if (is.list(x) && !is.null(x$decls) && !is.null(x$vars)) {
    gp <- if (!is.null(x$graph_plan)) x$graph_plan else NULL
    if (is.null(gp) && !is.null(x$layer$vars)) {
      lv <- x$layer$vars
      rules <- list()
      for (v in lv$sr %||% character()) rules[[v]] <- list(rule = "quadrature")
      for (v in lv$random %||% character()) rules[[v]] <- list(rule = "laplace")
      for (v in lv$marginalize %||% character()) rules[[v]] <- list(rule = "enumerate")
      gp <- ir_graph_plan(x, rules = rules)
    }
    return(list(ir = x, plan = gp))
  }
  # 相容 jaba_model / jaba_cond / jaba_torch / jaba_fit 等包裝物件
  if (is.list(x)) {
    if (!is.null(x$model) && is.list(x$model)) return(ir_extract_ir_plan(x$model))
    if (!is.null(x$meta$ir)) return(list(ir = x$meta$ir, plan = x$meta$graph_plan))
    if (!is.null(x$ir)) {
      gp <- x$graph_plan %||% NULL
      if (is.null(gp) && !is.null(x$layers)) {
        rules <- list()
        for (v in x$layers$sr %||% character()) rules[[v]] <- list(rule = "quadrature")
        for (v in x$layers$random %||% character()) rules[[v]] <- list(rule = "laplace")
        for (v in x$layers$marginalize %||% character()) rules[[v]] <- list(rule = "enumerate")
        gp <- ir_graph_plan(x$ir, rules = rules)
      }
      return(list(ir = x$ir, plan = gp))
    }
  }
  stop("jaba.ir: expected a jaba_ir, jaba_ir_graph_plan, or a compiled jaba/jaba.torch/jaba.cond model", call. = FALSE)
}

#' Extract structured node and edge tables for visualizing an IR graph
#'
#' @param x A `jaba_ir`, `jaba_ir_graph_plan`, or a compiled model from
#'   `jaba`, `jaba.torch`, or `jaba.cond`.
#' @param view One of `"plan"` (DAG colored by inference layer, default),
#'   `"dag"` (raw stochastic/deterministic/observed dependency DAG), or
#'   `"moral"` (adds dashed moral-graph edges between co-occurring parents).
#' @param show_determ Include deterministic intermediate nodes (default `TRUE`).
#' @return A list with `nodes`, `edges`, `view`, `elim_tree`, and `cse_count`.
#' @export
ir_graph_data <- function(x, view = c("plan", "dag", "moral"), show_determ = TRUE) {
  view <- match.arg(view)
  ex <- ir_extract_ir_plan(x)
  ir <- ex$ir
  gp <- ex$plan
  if (is.null(ir)) stop("jaba.ir: graph plan does not carry its source IR", call. = FALSE)
  if (is.null(gp)) gp <- ir_graph_plan(ir)

  est <- gp$est_vars
  bkt <- gp$buckets
  psi_vars <- bkt$psi %||% bkt$laplace %||% character()
  quad_vars <- bkt$quadrature %||% character()
  enum_vars <- bkt$enumerate %||% character()
  vi_vars <- bkt$vi %||% character()
  outer_vars <- bkt$outer %||% character()

  # 每個宣告目標彙整成一個圖節點
  targets <- unique(vapply(ir$decls[ir$order], `[[`, character(1), "target"))
  def_by_var <- split(seq_along(ir$decls), vapply(ir$decls, `[[`, character(1), "target"))

  node_rows <- list()
  for (v in targets) {
    ks <- def_by_var[[v]]
    types <- unique(vapply(ir$decls[ks], `[[`, character(1), "type"))
    is_det <- all(types == "determ")
    if (is_det && !isTRUE(show_determ)) next
    dists <- unique(vapply(ir$decls[ks], \(d) d$dist %||% "", character(1)))
    dists <- dists[nzchar(dists)]
    dims <- ir$vars[[v]]$dims
    dim_txt <- if (length(dims) == 0L || (length(dims) == 1L && dims == 1L)) "1" else paste(dims, collapse = "x")
    is_obs <- isTRUE(ir$vars[[v]]$data) && !is_det
    role <- if (is_det) {
      "determ"
    } else if (is_obs) {
      "obs"
    } else if (v %in% enum_vars) {
      "enumerate"
    } else if (v %in% setdiff(vi_vars, psi_vars)) {
      "variational"
    } else if (v %in% quad_vars) {
      "quadrature"
    } else if (v %in% intersect(vi_vars, psi_vars)) {
      "psi_cvi"
    } else if (v %in% psi_vars) {
      "laplace"
    } else if (v %in% outer_vars) {
      "outer"
    } else {
      "stoch"
    }
    lbl <- if (is_det) {
      sprintf("%s [%s]\ndeterm", v, dim_txt)
    } else if (length(dists) > 0L) {
      sprintf("%s [%s]\n%s", v, dim_txt, paste(dists, collapse = "/"))
    } else {
      sprintf("%s [%s]", v, dim_txt)
    }
    if (view != "dag" && role %in% c("quadrature", "laplace", "psi_cvi", "variational", "enumerate", "outer")) {
      badge <- switch(role,
        quadrature = "quad",
        laplace = "laplace",
        psi_cvi = "psi:cvi",
        variational = "variational",
        enumerate = "enum",
        outer = "outer"
      )
      lbl <- paste0(lbl, " (", badge, ")")
    }
    node_rows[[length(node_rows) + 1L]] <- data.frame(
      id = v, label = lbl, role = role, dim = dim_txt,
      dist = paste(dists, collapse = "/"),
      stringsAsFactors = FALSE
    )
  }
  nodes <- if (length(node_rows) > 0L) do.call(rbind, node_rows) else {
    data.frame(id = character(), label = character(), role = character(), dim = character(), dist = character(),
      stringsAsFactors = FALSE)
  }
  keep_ids <- nodes$id

  # DAG 邊：若 show_determ = FALSE，則穿透決定性中介節點（使用 gp$decls[[k]]$trans_vars）
  e_from <- character()
  e_to <- character()
  e_kind <- character()
  for (k in ir$order) {
    d <- ir$decls[[k]]
    tgt <- d$target
    if (!tgt %in% keep_ids) next
    ps <- if (isTRUE(show_determ)) gp$decls[[k]]$direct_vars else gp$decls[[k]]$trans_vars
    ps <- setdiff(intersect(ps, keep_ids), tgt)
    if (length(ps) > 0L) {
      e_from <- c(e_from, ps)
      e_to <- c(e_to, rep(tgt, length(ps)))
      e_kind <- c(e_kind, rep("dag", length(ps)))
    }
  }

  # 道德圖邊（共現父母）與消去樹邊
  if (view == "moral" || (view == "plan" && identical(gp$elim_tree$kind, "nested_tree"))) {
    if (view == "moral") {
      nz <- ir_sparsity_pattern(ir, vars = intersect(est, keep_ids), active_decls = gp$active_decls)
      if (nrow(nz) >= 2L) {
        vn <- rownames(nz)
        for (i in seq_len(nrow(nz) - 1L)) {
          for (j in seq.int(i + 1L, nrow(nz))) {
            if (isTRUE(nz[i, j])) {
              a <- vn[i]; b <- vn[j]
              already <- any((e_from == a & e_to == b) | (e_from == b & e_to == a))
              if (!already) {
                e_from <- c(e_from, a)
                e_to <- c(e_to, b)
                e_kind <- c(e_kind, "moral")
              }
            }
          }
        }
      }
    }
  }

  edges <- if (length(e_from) > 0L) {
    df <- data.frame(from = e_from, to = e_to, kind = e_kind, stringsAsFactors = FALSE)
    df[!duplicated(paste(df$from, df$to, df$kind, sep = "\r")), , drop = FALSE]
  } else {
    data.frame(from = character(), to = character(), kind = character(), stringsAsFactors = FALSE)
  }
  rownames(edges) <- NULL
  rownames(nodes) <- NULL

  list(
    nodes = nodes,
    edges = edges,
    view = view,
    elim_tree = gp$elim_tree,
    cse_count = length(gp$cse %||% list())
  )
}

ir_viz_id <- function(x) paste0("n_", gsub("[^A-Za-z0-9_]", "_", x))

#' Export an IR graph as Mermaid flowchart syntax
#'
#' @inheritParams ir_graph_data
#' @param direction Flowchart orientation: `"TD"` (top-down) or `"LR"` (left-right).
#' @return A character scalar containing Mermaid syntax.
#' @export
ir_mermaid <- function(x, view = c("plan", "dag", "moral"), direction = c("TD", "LR"), show_determ = TRUE) {
  view <- match.arg(view)
  direction <- match.arg(direction)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  nodes <- gd$nodes
  edges <- gd$edges
  lines <- c(sprintf("flowchart %s", direction))
  for (i in seq_len(nrow(nodes))) {
    nid <- ir_viz_id(nodes$id[i])
    lbl <- gsub("\"", "'", gsub("\n", "<br/>", nodes$label[i], fixed = TRUE), fixed = TRUE)
    r <- nodes$role[i]
    shape <- switch(r,
      determ = sprintf("%s{\"%s\"}", nid, lbl),
      obs = sprintf("%s[[\"%s\"]]", nid, lbl),
      quadrature = sprintf("%s((\"%s\"))", nid, lbl),
      variational = sprintf("%s((\"%s\"))", nid, lbl),
      enumerate = sprintf("%s{{\"%s\"}}", nid, lbl),
      laplace = sprintf("%s([\"%s\"])", nid, lbl),
      psi_cvi = sprintf("%s([\"%s\"])", nid, lbl),
      sprintf("%s[\"%s\"]", nid, lbl)
    )
    lines <- c(lines, paste0("  ", shape, ":::", r))
  }
  for (i in seq_len(nrow(edges))) {
    a <- ir_viz_id(edges$from[i])
    b <- ir_viz_id(edges$to[i])
    if (identical(edges$kind[i], "moral")) {
      lines <- c(lines, sprintf("  %s -.- %s", a, b))
    } else {
      lines <- c(lines, sprintf("  %s --> %s", a, b))
    }
  }
  styles <- c(
    "  classDef outer fill:#E8F1FA,stroke:#2B6CB0,color:#1A365D",
    "  classDef quadrature fill:#E6FFFA,stroke:#2C7A7B,color:#234E52",
    "  classDef variational fill:#FAF5FF,stroke:#6B46C1,color:#44337A",
    "  classDef laplace fill:#FFF5F5,stroke:#C53030,color:#742A2A",
    "  classDef psi_cvi fill:#FEFCBF,stroke:#B7791F,color:#744210",
    "  classDef enumerate fill:#EDF2F7,stroke:#4A5568,color:#1A202C",
    "  classDef determ fill:#F7FAFC,stroke:#718096,stroke-dasharray: 4 2,color:#2D3748",
    "  classDef obs fill:#E2E8F0,stroke:#1A202C,stroke-width:2px,color:#1A202C",
    "  classDef stoch fill:#FFFFFF,stroke:#4A5568,color:#1A202C"
  )
  paste(c(lines, styles), collapse = "\n")
}

#' Export an IR graph as Graphviz DOT syntax
#'
#' @inheritParams ir_graph_data
#' @param rankdir Graphviz rank direction: `"TB"` (top-bottom) or `"LR"` (left-right).
#' @return A character scalar containing Graphviz DOT syntax.
#' @export
ir_dot <- function(x, view = c("plan", "dag", "moral"), rankdir = c("TB", "LR"), show_determ = TRUE) {
  view <- match.arg(view)
  rankdir <- match.arg(rankdir)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  nodes <- gd$nodes
  edges <- gd$edges
  pal <- c(
    outer = "#E8F1FA", quadrature = "#E6FFFA", variational = "#FAF5FF",
    laplace = "#FFF5F5", psi_cvi = "#FEFCBF", enumerate = "#EDF2F7",
    determ = "#F7FAFC", obs = "#E2E8F0", stoch = "#FFFFFF"
  )
  lines <- c(
    "digraph jaba_ir {",
    sprintf("  rankdir=%s;", rankdir),
    "  node [fontname=\"Helvetica\", fontsize=10, style=\"filled\"];"
  )
  for (i in seq_len(nrow(nodes))) {
    nid <- ir_viz_id(nodes$id[i])
    lbl <- gsub("\"", "\\\"", gsub("\n", "\\n", nodes$label[i], fixed = TRUE), fixed = TRUE)
    r <- nodes$role[i]
    sh <- switch(r,
      determ = "diamond",
      obs = "box, peripheries=2",
      quadrature = "ellipse",
      variational = "ellipse",
      enumerate = "hexagon",
      laplace = "box, style=\"rounded,filled\"",
      psi_cvi = "box, style=\"rounded,filled\"",
      "box"
    )
    fill <- pal[[r]] %||% "#FFFFFF"
    lines <- c(lines, sprintf("  %s [label=\"%s\", shape=%s, fillcolor=\"%s\"];", nid, lbl, sh, fill))
  }
  for (i in seq_len(nrow(edges))) {
    a <- ir_viz_id(edges$from[i])
    b <- ir_viz_id(edges$to[i])
    if (identical(edges$kind[i], "moral")) {
      lines <- c(lines, sprintf("  %s -> %s [dir=none, style=dashed, color=\"#A0AEC0\"];", a, b))
    } else {
      lines <- c(lines, sprintf("  %s -> %s;", a, b))
    }
  }
  paste(c(lines, "}"), collapse = "\n")
}

# 零外部依賴拓撲分層座標佈局
ir_layout_layered <- function(nodes, edges) {
  n <- nrow(nodes)
  if (n == 0L) return(data.frame(x = numeric(), y = numeric(), layer = integer()))
  ids <- nodes$id
  dag_e <- edges[edges$kind == "dag", , drop = FALSE]
  layer <- rep(1L, n)
  names(layer) <- ids
  for (iter in seq_len(n)) {
    changed <- FALSE
    for (k in seq_len(nrow(dag_e))) {
      u <- dag_e$from[k]; v <- dag_e$to[k]
      if (layer[[v]] <= layer[[u]]) {
        layer[[v]] <- layer[[u]] + 1L
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  # 觀測節點靠最底層對齊
  max_l <- max(layer)
  if (any(nodes$role == "obs")) {
    layer[nodes$id[nodes$role == "obs"]] <- max(max_l, 2L)
    max_l <- max(layer)
  }
  x <- numeric(n)
  y <- numeric(n)
  for (lv in seq_len(max_l)) {
    idx <- which(layer == lv)
    m <- length(idx)
    if (m == 0L) next
    # 依父母的平均 x 排序減少交叉
    if (lv > 1L && m > 1L && nrow(dag_e) > 0L) {
      score <- vapply(ids[idx], \(id) {
        ps <- dag_e$from[dag_e$to == id]
        if (length(ps) == 0L) 0.5 else mean(x[match(ps, ids)])
      }, numeric(1))
      idx <- idx[order(score, ids[idx])]
    }
    x[idx] <- seq_len(m) / (m + 1)
    y[idx] <- if (max_l == 1L) 0.5 else 1 - (lv - 1) / (max_l - 1)
  }
  data.frame(x = x, y = y, layer = as.integer(layer))
}

#' Plot an IR dependency or inference-plan graph
#'
#' Renders the model graph using zero-dependency base R graphics by default,
#' or optionally via `DiagrammeR` (Graphviz) or `igraph` when installed.
#'
#' @inheritParams ir_graph_data
#' @param engine Graphics engine: `"base"` (default, zero extra dependencies),
#'   `"DiagrammeR"`, or `"igraph"`.
#' @param main Optional plot title.
#' @param ... Additional arguments passed to the underlying plotting call.
#' @return Invisibly returns the structured graph data from [ir_graph_data()].
#' @export
ir_plot <- function(x, view = c("plan", "dag", "moral"), engine = c("base", "DiagrammeR", "igraph"),
                    show_determ = TRUE, main = NULL, ...) {
  view <- match.arg(view)
  engine <- match.arg(engine)
  gd <- ir_graph_data(x, view = view, show_determ = show_determ)
  if (engine == "DiagrammeR") {
    if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
      stop("jaba.ir: engine = \"DiagrammeR\" requires the DiagrammeR package", call. = FALSE)
    }
    print(DiagrammeR::grViz(ir_dot(x, view = view, show_determ = show_determ), ...))
    return(invisible(gd))
  }
  if (engine == "igraph") {
    if (!requireNamespace("igraph", quietly = TRUE)) {
      stop("jaba.ir: engine = \"igraph\" requires the igraph package", call. = FALSE)
    }
    g <- igraph::graph_from_data_frame(gd$edges[, c("from", "to"), drop = FALSE],
      directed = TRUE, vertices = gd$nodes)
    graphics::plot(g, vertex.label = gd$nodes$label, main = main %||% sprintf("jaba.ir (%s)", view), ...)
    return(invisible(gd))
  }

  nodes <- gd$nodes
  edges <- gd$edges
  pos <- ir_layout_layered(nodes, edges)
  n <- nrow(nodes)
  old_par <- graphics::par(mar = c(1.5, 1, 2.8, 1))
  on.exit(graphics::par(old_par), add = TRUE)

  title_txt <- main %||% sprintf("jaba.ir graph (%s%s)", view,
    if (!is.null(gd$elim_tree$kind) && !identical(gd$elim_tree$kind, "none")) paste0(", tree: ", gd$elim_tree$kind) else "")
  graphics::plot.new()
  graphics::plot.window(xlim = c(-0.04, 1.04), ylim = c(-0.14, 1.10))
  graphics::title(main = title_txt, cex.main = 1.05)
  if (n == 0L) return(invisible(gd))

  fill_pal <- c(
    outer = "#E8F1FA", quadrature = "#E6FFFA", variational = "#FAF5FF",
    laplace = "#FFF5F5", psi_cvi = "#FEFCBF", enumerate = "#EDF2F7",
    determ = "#F7FAFC", obs = "#E2E8F0", stoch = "#FFFFFF"
  )
  bord_pal <- c(
    outer = "#2B6CB0", quadrature = "#2C7A7B", variational = "#6B46C1",
    laplace = "#C53030", psi_cvi = "#B7791F", enumerate = "#4A5568",
    determ = "#718096", obs = "#1A202C", stoch = "#4A5568"
  )

  max_per_layer <- max(table(pos$layer))
  n_layers <- length(unique(pos$layer))
  bw <- min(0.16, 0.72 / (2 * max(max_per_layer, 1)))
  bh <- min(0.08, 0.55 / (2 * max(n_layers, 1)))

  # 先畫邊，讓節點蓋在最上層
  for (k in seq_len(nrow(edges))) {
    i1 <- match(edges$from[k], nodes$id)
    i2 <- match(edges$to[k], nodes$id)
    if (is.na(i1) || is.na(i2)) next
    x1 <- pos$x[i1]; y1 <- pos$y[i1]
    x2 <- pos$x[i2]; y2 <- pos$y[i2]
    if (identical(edges$kind[k], "moral")) {
      graphics::segments(x1, y1, x2, y2, col = "#A0AEC0", lty = 2, lwd = 1.2)
    } else {
      dx <- x2 - x1; dy <- y2 - y1
      len <- sqrt(dx^2 + dy^2)
      if (len > 1e-6) {
        sx <- x1 + dx * min(0.45, bh / len)
        sy <- y1 + dy * min(0.45, bh / len)
        ex <- x2 - dx * min(0.45, (bh * 1.15) / len)
        ey <- y2 - dy * min(0.45, (bh * 1.15) / len)
        graphics::arrows(sx, sy, ex, ey, length = 0.08, angle = 22, col = "#4A5568", lwd = 1.2)
      }
    }
  }

  # 畫節點（依角色不同形狀）
  for (i in seq_len(n)) {
    r <- nodes$role[i]
    cx <- pos$x[i]; cy <- pos$y[i]
    fl <- fill_pal[[r]] %||% "#FFFFFF"
    bd <- bord_pal[[r]] %||% "#4A5568"
    if (r %in% c("quadrature", "variational")) {
      th <- seq(0, 2 * pi, length.out = 48L)
      graphics::polygon(cx + bw * cos(th), cy + bh * sin(th), col = fl, border = bd, lwd = 1.5)
    } else if (r == "determ") {
      graphics::polygon(c(cx, cx + bw, cx, cx - bw), c(cy + bh, cy, cy - bh, cy),
        col = fl, border = bd, lty = 2, lwd = 1.3)
    } else if (r == "obs") {
      graphics::rect(cx - bw, cy - bh, cx + bw, cy + bh, col = fl, border = bd, lwd = 2)
      graphics::rect(cx - bw * 0.90, cy - bh * 0.84, cx + bw * 0.90, cy + bh * 0.84,
        col = NA, border = bd, lwd = 0.8)
    } else {
      graphics::rect(cx - bw, cy - bh, cx + bw, cy + bh, col = fl, border = bd, lwd = 1.5)
    }
    graphics::text(cx, cy, labels = nodes$label[i], cex = 0.72, col = "#1A202C")
  }

  # 圖例
  present_roles <- unique(nodes$role)
  if (length(present_roles) > 0L) {
    graphics::legend("bottom", horiz = TRUE, bty = "n", cex = 0.72,
      legend = present_roles,
      pt.bg = unname(fill_pal[present_roles]),
      col = unname(bord_pal[present_roles]),
      pch = 22, pt.cex = 1.4, xpd = TRUE, inset = c(0, -0.04))
  }
  invisible(gd)
}

#' @export
plot.jaba_ir <- function(x, ...) ir_plot(x, ...)

#' @export
plot.jaba_ir_graph_plan <- function(x, ...) ir_plot(x, ...)
