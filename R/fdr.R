#' Apply false discovery rate correction within cell type
#'
#' @param data MR result data frame.
#' @param p_col Raw P-value column.
#' @param cell_col Cell-type column.
#' @param out_col Output column for adjusted P values.
#' @param method Method passed to [stats::p.adjust()].
#' @return A copy of `data` with cell-wise adjusted P values.
#' @export
apply_cellwise_fdr <- function(
    data,
    p_col = "pval",
    cell_col = "cell_type",
    out_col = "fdr_cell",
    method = "BH") {
  validate_columns(data, c(p_col, cell_col), "data")
  p <- data[[p_col]]
  if (!is.numeric(p)) {
    .cellmr_stop("`%s` must be numeric.", p_col)
  }
  invalid <- !is.na(p) & (!is.finite(p) | p < 0 | p > 1)
  if (any(invalid)) {
    .cellmr_stop("`%s` contains %d value(s) outside [0, 1].", p_col, sum(invalid))
  }
  cell <- trimws(as.character(data[[cell_col]]))
  if (anyNA(cell) || any(!nzchar(cell))) {
    .cellmr_stop("`%s` contains missing or empty cell types.", cell_col)
  }
  adjusted <- rep(NA_real_, length(p))
  groups <- split(seq_along(p), cell, drop = TRUE)
  for (idx in groups) {
    adjusted[idx] <- stats::p.adjust(p[idx], method = method)
  }
  data[[out_col]] <- adjusted
  data
}

