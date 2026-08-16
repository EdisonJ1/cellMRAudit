#' Prioritize colocalized gene-cell associations
#'
#' @param coloc Colocalization result data frame.
#' @param pp_h4_col Posterior-probability column for a shared causal variant.
#' @param threshold Minimum PP.H4 retained (inclusive).
#' @param gene_col,cell_col,outcome_col Composite-key columns.
#' @return Selected associations plus compact summary metadata.
#' @export
prioritize_coloc <- function(
    coloc,
    pp_h4_col = "pp_h4",
    threshold = 0.75,
    gene_col = "gene_id",
    cell_col = "cell_type",
    outcome_col = NULL) {
  key_cols <- .cellmr_key_columns(gene_col, cell_col, outcome_col)
  validate_columns(coloc, c(key_cols, pp_h4_col), "coloc")
  if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold) ||
      threshold < 0 || threshold > 1) {
    .cellmr_stop("`threshold` must be one number in [0, 1].")
  }
  pp <- coloc[[pp_h4_col]]
  if (!is.numeric(pp)) .cellmr_stop("`%s` must be numeric.", pp_h4_col)
  invalid <- !is.na(pp) & (!is.finite(pp) | pp < 0 | pp > 1)
  if (any(invalid)) .cellmr_stop("`%s` contains values outside [0, 1].", pp_h4_col)
  key <- .cellmr_key_string(coloc, key_cols, table_name = "coloc")
  duplicate_keys <- unique(key[duplicated(key) | duplicated(key, fromLast = TRUE)])
  selected <- coloc[!is.na(pp) & pp >= threshold, , drop = FALSE]
  selected <- selected[order(selected[[pp_h4_col]], decreasing = TRUE), , drop = FALSE]
  rownames(selected) <- NULL
  list(
    threshold = threshold,
    evaluated = nrow(coloc),
    selected_n = nrow(selected),
    unique_genes_n = length(unique(selected[[gene_col]])),
    unique_cells_n = length(unique(selected[[cell_col]])),
    duplicate_keys = duplicate_keys,
    selected = selected
  )
}

