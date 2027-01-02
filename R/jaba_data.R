# Universal wide-to-long & long-format data builder for the jaba ecosystem.
# Supports binary, ordinal/polytomous, and continuous item responses, optional
# response times, person covariates, and missing-data handling across all
# jaba.graph backends (jaba, jaba.torch, jaba.nuts, pyjaba).

#' Prepare psychometric test data (wide or long) for `jaba_graph()`
#'
#' Converts a wide person-by-item response matrix/data frame (or long-format
#' vectors) into the canonical long-format list expected by [jaba_graph()] and
#' all `jaba` backends (`jaba`, `jaba.torch`, `jaba.nuts`). Supports binary,
#' ordinal/polytomous, and continuous responses, optional response times, person
#' covariates, and arbitrary `NA` missingness.
#'
#' The responses come back person by person and without the missing ones, so their order is not that of `c(resp)`. A second
#' matrix with one value for each response, such as log response times, must go through `jaba_data()` as well: pass it as
#' `log_time`, and index it with `person_t` and `item_t`. A column made with `c()` and added to the list is matched to the
#' wrong responses, and nothing can notice it.
#'
#' Persons and items are numbered: in wide data by their rows and columns, in long data text ids in the order in which they
#' first appear (the levels of a factor are not used) and numeric ids in increasing order. The index columns keep the ids, and `summary()` and `predict()` show them in
#' the column `label` next to `a[1]`. To have the names in the results themselves, `a[Item.2]`, make the column a factor:
#' `d$item <- factor(d$item, labels = attr(d, "items"))`.
#'
#' @param resp Item responses. For wide data: an `N x J` numeric/logical matrix
#'   or data frame, or a character vector of column names in `data`. For long
#'   data (when `person` and `item` are supplied): a vector or column name in `data`.
#' @param time Optional response times in seconds (same shape as `resp`). Stored
#'   as `lt = log(time)` with indices `person_t`, `item_t`.
#' @param log_time Optional log response times (mutually exclusive with `time`).
#' @param cov Optional person-level covariates: column names in `data`, or a
#'   numeric matrix/data frame with `N` rows (wide) or `length(resp)` rows (long).
#'   Stored both as individual length-`N` vectors and as the `N x P` matrix `X`
#'   (with `P = ncol(X)`).
#' @param id Optional person labels for wide data (vector or column name in `data`).
#' @param data Optional data frame containing columns named by `resp`, `time`,
#'   `log_time`, `cov`, `id`, `person`, or `item`.
#' @param person,item Optional person and item identifiers for long-format input.
#' @param response_type Validation mode: `"auto"` (accepts binary, integer
#'   ordinal/count, or continuous finite numbers), `"binary"` (0/1 or logical),
#'   `"ordinal"` (whole numbers), or `"continuous"` (any finite numeric).
#' @param quiet Logical; if `FALSE` (default), prints a short message when `NA`
#'   cells or all-missing persons are omitted.
#' @return A list of class `jaba_data` containing `y`, `person`, `item`, `N`,
#'   `J`, plus optional `lt`, `person_t`, `item_t`, `lt_mean`, `lt_sd`, `X`, `P`,
#'   and named covariate vectors. Carries `attr(x, "coords")` (`list(person=..., item=...)`),
#'   `attr(x, "id")`, `attr(x, "items")`, and `attr(x, "n_missing")`.
#' @export
jaba_data <- function(resp, time = NULL, log_time = NULL, cov = NULL, id = NULL,
                      data = NULL, person = NULL, item = NULL,
                      response_type = c("auto", "binary", "ordinal", "continuous"),
                      quiet = FALSE) {
  response_type <- match.arg(response_type)
  if (!is.null(data) && !is.data.frame(data)) {
    stop("jaba_data: `data` must be a data frame", call. = FALSE)
  }
  if (!is.null(time) && !is.null(log_time)) {
    stop("jaba_data: supply either `time` (seconds) or `log_time`, not both", call. = FALSE)
  }
  if (is.null(person) != is.null(item)) {
    stop("jaba_data: long-format input requires both `person` and `item`", call. = FALSE)
  }

  grab_col <- function(x, arg) {
    if (is.character(x) && length(x) == 1L && !is.null(data)) {
      if (!x %in% names(data)) stop(sprintf("jaba_data: column `%s` (%s) not found in `data`", x, arg), call. = FALSE)
      return(data[[x]])
    }
    x
  }

  grab_mat <- function(x, arg) {
    if (is.null(x)) return(NULL)
    if (is.character(x)) {
      if (is.null(data)) stop(sprintf("jaba_data: `%s` is column names, so `data` must be supplied", arg), call. = FALSE)
      miss <- setdiff(x, names(data))
      if (length(miss) > 0L) stop(sprintf("jaba_data: column `%s` (%s) not found in `data`", miss[1L], arg), call. = FALSE)
      x <- data[, x, drop = FALSE]
    }
    if (is.data.frame(x)) {
      x <- as.matrix(as.data.frame(lapply(x, function(col) if (is.logical(col)) as.numeric(col) else col)))
    } else if (is.matrix(x)) {
      if (is.logical(x)) storage.mode(x) <- "double"
    } else {
      stop(sprintf("jaba_data: `%s` must be a matrix, data frame, or column names in `data`", arg), call. = FALSE)
    }
    if (!is.numeric(x)) stop(sprintf("jaba_data: `%s` must contain numeric or logical values", arg), call. = FALSE)
    x
  }

  named <- TRUE  # do the items have names of the user?
  if (is.null(person)) {
    # Wide format: N x J matrix
    Y <- grab_mat(resp, "resp")
    N0 <- nrow(Y)
    J <- ncol(Y)
    if (N0 < 1L || J < 1L) stop("jaba_data: `resp` must have at least 1 row and 1 column", call. = FALSE)
    items <- colnames(Y)
    if (is.null(items) || any(!nzchar(items)) || anyDuplicated(items)) {
      items <- paste0("item", seq_len(J))
      named <- FALSE
    }
    ids <- if (!is.null(id)) as.character(grab_col(id, "id")) else rownames(Y)
    if (!is.null(id) && (anyNA(ids) || anyDuplicated(ids))) {
      twice <- unique(ids[duplicated(ids)])
      stop(sprintf("jaba_data: every row of a wide table is one person, but `id` %s", if (anyNA(ids)) "has missing values" else
        sprintf("has %s more than once. Is this a long table? Use `person =` and `item =`", paste(utils::head(twice, 3), collapse = ", "))), call. = FALSE)
    }
    if (is.null(ids) || length(ids) != N0 || any(!nzchar(ids)) || anyDuplicated(ids)) {
      ids <- as.character(seq_len(N0))
    }
    L <- NULL
    if (!is.null(time) || !is.null(log_time)) {
      Tmat <- grab_mat(if (!is.null(time)) time else log_time, if (!is.null(time)) "time" else "log_time")
      if (!identical(dim(Tmat), dim(Y))) {
        stop(sprintf("jaba_data: time matrix has dim %dx%d, expected %dx%d", nrow(Tmat), ncol(Tmat), N0, J), call. = FALSE)
      }
      if (!is.null(time)) {
        bad_t <- !is.na(Tmat) & (!is.finite(Tmat) | Tmat <= 0)
        if (any(bad_t)) stop("jaba_data: `time` must be strictly positive and finite", call. = FALSE)
        L <- log(Tmat)
      } else {
        bad_l <- !is.na(Tmat) & !is.finite(Tmat)
        if (any(bad_l)) stop("jaba_data: `log_time` must be finite", call. = FALSE)
        L <- Tmat
      }
    }
    X <- NULL
    if (!is.null(cov)) {
      X <- grab_mat(cov, "cov")
      if (nrow(X) != N0) stop(sprintf("jaba_data: `cov` has %d rows, expected %d", nrow(X), N0), call. = FALSE)
      if (any(!is.finite(X))) stop("jaba_data: `cov` contains NA or non-finite values; drop or impute first", call. = FALSE)
      if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
    }
  } else {
    # Long format: vectors
    if (!is.null(id)) stop("jaba_data: `id` is for wide data; long data use `person`", call. = FALSE)
    yv <- grab_col(resp, "resp")
    pv <- grab_col(person, "person")
    iv <- grab_col(item, "item")
    if (is.logical(yv)) yv <- as.numeric(yv)
    if (!is.numeric(yv)) stop("jaba_data: `resp` must be numeric or logical", call. = FALSE)
    n_row <- length(yv)
    if (length(pv) != n_row || length(iv) != n_row) {
      stop("jaba_data: `resp`, `person`, and `item` must have the same length", call. = FALSE)
    }
    u_p <- unique(pv)
    u_i <- unique(iv)
    if (is.numeric(u_p)) u_p <- sort(u_p)
    if (is.numeric(u_i)) u_i <- sort(u_i)
    ids <- as.character(u_p)
    items <- as.character(u_i)
    p_idx <- match(as.character(pv), ids)
    i_idx <- match(as.character(iv), items)
    if (anyDuplicated(cbind(p_idx, i_idx))) {
      stop("jaba_data: duplicate (person, item) pairs in long-format input", call. = FALSE)
    }
    N0 <- length(ids)
    J <- length(items)
    Y <- matrix(NA_real_, nrow = N0, ncol = J)
    Y[cbind(p_idx, i_idx)] <- yv

    L <- NULL
    if (!is.null(time) || !is.null(log_time)) {
      tv <- grab_col(if (!is.null(time)) time else log_time, if (!is.null(time)) "time" else "log_time")
      if (!is.numeric(tv) || length(tv) != n_row) stop("jaba_data: time vector length must match `resp`", call. = FALSE)
      if (!is.null(time)) {
        if (any(!is.na(tv) & (!is.finite(tv) | tv <= 0))) stop("jaba_data: `time` must be strictly positive", call. = FALSE)
        tv <- log(tv)
      }
      L <- matrix(NA_real_, nrow = N0, ncol = J)
      L[cbind(p_idx, i_idx)] <- tv
    }
    X <- NULL
    if (!is.null(cov)) {
      X_raw <- grab_mat(cov, "cov")
      if (nrow(X_raw) == N0) {
        X <- X_raw
      } else if (nrow(X_raw) == n_row) {
        first_row <- match(seq_len(N0), p_idx)
        X <- X_raw[first_row, , drop = FALSE]
      } else {
        stop(sprintf("jaba_data: `cov` must have %d (persons) or %d (rows) rows", N0, n_row), call. = FALSE)
      }
      if (any(!is.finite(X))) stop("jaba_data: `cov` contains NA or non-finite values", call. = FALSE)
      if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
    }
  }

  # Validate response values
  obs_y <- Y[!is.na(Y)]
  if (length(obs_y) == 0L) stop("jaba_data: `resp` has no non-missing values", call. = FALSE)
  if (any(!is.finite(obs_y))) stop("jaba_data: `resp` contains non-finite values (NaN/Inf)", call. = FALSE)
  if (response_type == "binary") {
    if (any(!(obs_y %in% c(0, 1)))) stop("jaba_data: response_type = 'binary' requires values in {0, 1}", call. = FALSE)
  } else if (response_type == "ordinal") {
    if (any(obs_y != round(obs_y))) stop("jaba_data: response_type = 'ordinal' requires integer category values", call. = FALSE)
  }

  # Drop completely empty persons
  empty_p <- rowSums(!is.na(Y)) + (if (is.null(L)) 0L else rowSums(!is.na(L))) == 0L
  n_empty <- sum(empty_p)
  if (n_empty > 0L) {
    keep <- !empty_p
    Y <- Y[keep, , drop = FALSE]
    if (!is.null(L)) L <- L[keep, , drop = FALSE]
    if (!is.null(X)) X <- X[keep, , drop = FALSE]
    ids <- ids[keep]
  }
  N <- nrow(Y)

  # Build canonical long vectors (person-major ordering: all items for person 1, then person 2, ...)
  n_miss_y <- sum(is.na(Y))
  ok_y <- which(!is.na(t(Y)))
  # Transpose indices map row-major over Y: person = ((k-1) %/% J) + 1, item = ((k-1) %% J) + 1
  p_vec <- as.integer(((ok_y - 1L) %/% J) + 1L)
  i_vec <- as.integer(((ok_y - 1L) %% J) + 1L)
  y_vec <- as.numeric(t(Y)[ok_y])
  if (all(y_vec == round(y_vec)) && max(abs(y_vec)) < 1e9 && response_type %in% c("auto", "binary", "ordinal")) {
    # Keep binary/ordinal cleanly as integer when appropriate
    if (response_type %in% c("binary", "ordinal") || all(y_vec %in% c(0, 1))) {
      y_vec <- as.integer(y_vec)
    }
  }

  out <- list(y = y_vec, person = p_vec, item = i_vec, N = as.integer(N), J = as.integer(J))

  n_miss_t <- 0L
  if (!is.null(L)) {
    n_miss_t <- sum(is.na(L))
    ok_t <- which(!is.na(t(L)))
    out$lt <- as.numeric(t(L)[ok_t])
    out$person_t <- as.integer(((ok_t - 1L) %/% J) + 1L)
    out$item_t <- as.integer(((ok_t - 1L) %% J) + 1L)
    out$lt_mean <- mean(out$lt)
    out$lt_sd <- stats::sd(out$lt)
  }

  if (!is.null(X)) {
    out$X <- unname(X)
    out$P <- as.integer(ncol(X))
    for (cn in colnames(X)) {
      if (!cn %in% names(out)) out[[cn]] <- as.numeric(X[, cn])
    }
  }

  if (!isTRUE(quiet) && (n_miss_y > 0L || n_miss_t > 0L || n_empty > 0L)) {
    parts <- character(0)
    if (n_miss_y > 0L) parts <- c(parts, sprintf("%d missing response(s) omitted", n_miss_y))
    if (n_miss_t > 0L) parts <- c(parts, sprintf("%d missing time(s) omitted", n_miss_t))
    if (n_empty > 0L) parts <- c(parts, sprintf("%d all-missing person(s) dropped", n_empty))
    message("jaba_data: ", paste(parts, collapse = "; "), ".")
  }

  # The ids travel on the index columns, so that they stay when other data are added with c()
  for (v in intersect(c("person", "person_t"), names(out))) out[[v]] <- label_column(out[[v]], ids)
  if (named) for (v in intersect(c("item", "item_t"), names(out))) out[[v]] <- label_column(out[[v]], items)

  attr(out, "id") <- ids
  attr(out, "items") <- items
  attr(out, "coords") <- list(person = ids, item = items)
  attr(out, "n_missing") <- c(y = as.integer(n_miss_y), time = as.integer(n_miss_t), empty_persons = as.integer(n_empty))
  # In long data the order of the items is not that of a wide table
  attr(out, "long") <- if (!is.null(person) && !identical(items, as.character(seq_len(J)))) TRUE
  class(out) <- c("jaba_data", "list")
  out
}

# Arithmetic keeps attributes, so d$J + 1 - d$item would carry the labels of the old numbers. first: where each number stands
# first in the column; when the numbers there are others now, the labels do not count any more
label_column <- function(x, labels) structure(x, labels = labels, first = match(seq_along(labels), x))

column_labels_of <- function(x) {
  l <- attr(x, "labels", exact = TRUE)
  first <- attr(x, "first", exact = TRUE)
  if (is.character(l) && length(first) == length(l) && identical(match(seq_along(l), x), first)) l
}

#' @export
print.jaba_data <- function(x, ...) {
  cat(sprintf("jaba_data: %d persons, %d items, %d observed responses", x$N, x$J, length(x$y)))
  if (!is.null(x$lt)) cat(sprintf(", %d response times", length(x$lt)))
  if (!is.null(x$X)) cat(sprintf(", %d covariate(s)", x$P))
  cat("\n")
  items <- attr(x, "items")
  if (isTRUE(attr(x, "long"))) {
    shown <- seq_len(min(length(items), 6L))
    cat(sprintf("  items: %s%s\n", paste(shown, "=", items[shown], collapse = ", "), if (length(items) > 6L) ", ..." else ""))
  }
  nm <- attr(x, "n_missing")
  if (!is.null(nm) && any(nm > 0L)) {
    cat(sprintf("  Omitted: %d NA responses, %d NA times, %d empty persons\n", nm[["y"]], nm[["time"]], nm[["empty_persons"]]))
  }
  invisible(x)
}
