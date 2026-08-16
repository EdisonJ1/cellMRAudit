#' Run a cell-resolved MR evidence-chain audit
#'
#' @param mr MR result data frame.
#' @param sensitivity Optional long-format sensitivity results.
#' @param coloc Optional colocalization results.
#' @param replication Optional independent replication results.
#' @param gene_col,cell_col,outcome_col Composite-key columns.
#' @param p_col Raw MR P-value column.
#' @param nsnp_col Instrument-count column.
#' @param beta_col MR effect column.
#' @param sensitivity_test_col,sensitivity_p_col,sensitivity_statistic_col
#'   Sensitivity column mappings.
#' @param coloc_pp_h4_col Colocalization PP.H4 column.
#' @param replication_beta_col,replication_fdr_col Replication mappings.
#' @param fdr_alpha,coloc_threshold Thresholds.
#' @return A `cellmr_audit` object.
#' @export
cellmr_audit <- function(
    mr,
    sensitivity = NULL,
    coloc = NULL,
    replication = NULL,
    gene_col = "gene_id",
    cell_col = "cell_type",
    outcome_col = NULL,
    p_col = "pval",
    nsnp_col = "nsnp",
    beta_col = "beta",
    sensitivity_test_col = "test",
    sensitivity_p_col = "p_value",
    sensitivity_statistic_col = "statistic",
    coloc_pp_h4_col = "pp_h4",
    replication_beta_col = "beta",
    replication_fdr_col = "fdr",
    fdr_alpha = 0.05,
    coloc_threshold = 0.75) {
  if (!is.numeric(fdr_alpha) || length(fdr_alpha) != 1L || is.na(fdr_alpha) ||
      !is.finite(fdr_alpha) || fdr_alpha <= 0 || fdr_alpha >= 1) {
    .cellmr_stop("`fdr_alpha` must be one finite number between 0 and 1.")
  }
  key_cols <- .cellmr_key_columns(gene_col, cell_col, outcome_col)
  validate_columns(mr, c(key_cols, p_col, nsnp_col, beta_col), "mr")
  mr_checked <- apply_cellwise_fdr(mr, p_col, cell_col, out_col = ".fdr_cell")
  mr_checked <- build_cell_key(mr_checked, gene_col, cell_col, outcome_col)

  result <- list(
    thresholds = list(fdr_alpha = fdr_alpha, coloc_threshold = coloc_threshold),
    mr = list(
      tested = nrow(mr_checked),
      significant_n = sum(mr_checked$.fdr_cell < fdr_alpha, na.rm = TRUE),
      checked = mr_checked
    ),
    sensitivity = NULL,
    coloc = NULL,
    replication = NULL,
    issues = list()
  )

  if (!is.null(sensitivity)) {
    result$sensitivity <- audit_sensitivity_results(
      mr = mr,
      sensitivity = sensitivity,
      gene_col = gene_col,
      cell_col = cell_col,
      outcome_col = outcome_col,
      nsnp_col = nsnp_col,
      test_col = sensitivity_test_col,
      p_col = sensitivity_p_col,
      statistic_col = sensitivity_statistic_col
    )
    if (!result$sensitivity$ok) {
      result$issues$sensitivity <- result$sensitivity$issues
    }
  }

  if (!is.null(coloc)) {
    result$coloc <- prioritize_coloc(
      coloc,
      pp_h4_col = coloc_pp_h4_col,
      threshold = coloc_threshold,
      gene_col = gene_col,
      cell_col = cell_col,
      outcome_col = outcome_col
    )
    if (length(result$coloc$duplicate_keys)) {
      result$issues$coloc_duplicate_keys <- result$coloc$duplicate_keys
    }
  }

  if (!is.null(replication)) {
    discovery <- if (!is.null(result$coloc)) result$coloc$selected else mr
    validate_columns(discovery, beta_col, "discovery")
    result$replication <- summarize_replication(
      discovery,
      replication,
      gene_col = gene_col,
      cell_col = cell_col,
      outcome_col = outcome_col,
      discovery_beta_col = beta_col,
      replication_beta_col = replication_beta_col,
      replication_fdr_col = replication_fdr_col,
      alpha = fdr_alpha
    )
  }

  class(result) <- "cellmr_audit"
  result
}

print.cellmr_audit <- function(x, ...) {
  cat("cellMRAudit evidence-chain audit\n")
  cat("  MR tested:", x$mr$tested, "\n")
  cat("  MR significant (cell-wise FDR):", x$mr$significant_n, "\n")
  if (!is.null(x$sensitivity)) {
    cat("  Sensitivity integrity:", if (x$sensitivity$ok) "PASS" else "REVIEW", "\n")
    cat("  Sensitivity issues:", x$sensitivity$n_issues, "\n")
  }
  if (!is.null(x$coloc)) {
    cat("  Colocalized signals:", x$coloc$selected_n, "\n")
  }
  if (!is.null(x$replication)) {
    cat("  Replicated signals:", x$replication$replicated_n, "\n")
  }
  cat("  Issue groups:", length(x$issues), "\n")
  invisible(x)
}
