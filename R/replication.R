#' Summarize independent replication
#'
#' @param discovery Discovery data frame.
#' @param replication Replication data frame.
#' @param gene_col,cell_col,outcome_col Composite-key columns shared by both.
#' @param discovery_beta_col Effect column in discovery.
#' @param replication_beta_col Effect column in replication.
#' @param replication_fdr_col Adjusted P-value column in replication.
#' @param alpha Replication FDR threshold.
#' @return Joined associations with direction and replication flags.
#' @export
summarize_replication <- function(
    discovery,
    replication,
    gene_col = "gene_id",
    cell_col = "cell_type",
    outcome_col = NULL,
    discovery_beta_col = "beta",
    replication_beta_col = "beta",
    replication_fdr_col = "fdr",
    alpha = 0.05) {
  key_cols <- .cellmr_key_columns(gene_col, cell_col, outcome_col)
  validate_columns(discovery, c(key_cols, discovery_beta_col), "discovery")
  validate_columns(replication, c(key_cols, replication_beta_col, replication_fdr_col), "replication")
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1) {
    .cellmr_stop("`alpha` must be one number between 0 and 1.")
  }
  if (!is.numeric(discovery[[discovery_beta_col]]) || !is.numeric(replication[[replication_beta_col]])) {
    .cellmr_stop("Discovery and replication effect columns must be numeric.")
  }
  if (!is.numeric(replication[[replication_fdr_col]])) {
    .cellmr_stop("`%s` must be numeric.", replication_fdr_col)
  }

  disc <- discovery[c(key_cols, discovery_beta_col)]
  names(disc)[names(disc) == discovery_beta_col] <- ".discovery_beta"
  rep <- replication
  names(rep)[names(rep) == replication_beta_col] <- ".replication_beta"
  names(rep)[names(rep) == replication_fdr_col] <- ".replication_fdr"
  joined <- safe_cell_join(
    disc,
    rep,
    by = key_cols,
    relationship = "one-to-one",
    all_x = TRUE
  )
  joined$direction_consistent <- with(
    joined,
    !is.na(.discovery_beta) & !is.na(.replication_beta) &
      sign(.discovery_beta) == sign(.replication_beta) &
      sign(.discovery_beta) != 0
  )
  joined$replicated <- with(
    joined,
    direction_consistent & !is.na(.replication_fdr) & .replication_fdr < alpha
  )
  list(
    alpha = alpha,
    tested = sum(!is.na(joined$.replication_beta)),
    replicated_n = sum(joined$replicated, na.rm = TRUE),
    replicated = joined[joined$replicated %in% TRUE, , drop = FALSE],
    all = joined
  )
}

