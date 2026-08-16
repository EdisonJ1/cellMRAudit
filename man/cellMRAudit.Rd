\name{cellMRAudit}
\alias{cellMRAudit}
\alias{validate_columns}
\alias{build_cell_key}
\alias{apply_cellwise_fdr}
\alias{audit_join_cardinality}
\alias{safe_cell_join}
\alias{audit_sensitivity_results}
\alias{prioritize_coloc}
\alias{summarize_replication}
\alias{cellmr_audit}
\title{Audit Cell-Resolved Mendelian Randomization Evidence Chains}
\description{
Dependency-light helpers for validating composite gene-cell keys, join
cardinality, cell-wise multiple testing, sensitivity-test eligibility,
colocalization prioritization, and independent replication.
}
\usage{
validate_columns(data, required, table_name = deparse(substitute(data)))

build_cell_key(data, gene_col = "gene_id", cell_col = "cell_type",
  outcome_col = NULL, key_col = ".cellmr_key", sep = "||")

apply_cellwise_fdr(data, p_col = "pval", cell_col = "cell_type",
  out_col = "fdr_cell", method = "BH")

audit_join_cardinality(left, right, by,
  relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many"),
  left_name = "left", right_name = "right")

safe_cell_join(left, right, by,
  relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many"),
  all_x = TRUE, suffixes = c(".x", ".y"))

audit_sensitivity_results(mr, sensitivity, gene_col = "gene_id",
  cell_col = "cell_type", outcome_col = NULL, nsnp_col = "nsnp",
  test_col = "test", p_col = "p_value", statistic_col = "statistic",
  minimum_instruments = c(heterogeneity = 2, pleiotropy = 3,
    directionality = 1), sep = "||")

prioritize_coloc(coloc, pp_h4_col = "pp_h4", threshold = 0.75,
  gene_col = "gene_id", cell_col = "cell_type", outcome_col = NULL)

summarize_replication(discovery, replication, gene_col = "gene_id",
  cell_col = "cell_type", outcome_col = NULL,
  discovery_beta_col = "beta", replication_beta_col = "beta",
  replication_fdr_col = "fdr", alpha = 0.05)

cellmr_audit(mr, sensitivity = NULL, coloc = NULL, replication = NULL,
  gene_col = "gene_id", cell_col = "cell_type", outcome_col = NULL,
  p_col = "pval", nsnp_col = "nsnp", beta_col = "beta",
  sensitivity_test_col = "test", sensitivity_p_col = "p_value",
  sensitivity_statistic_col = "statistic", coloc_pp_h4_col = "pp_h4",
  replication_beta_col = "beta", replication_fdr_col = "fdr",
  fdr_alpha = 0.05, coloc_threshold = 0.75)
}
\value{
Each function returns either a checked copy of the input data or a structured
audit list. Source data are not modified in place.
}
\examples{
mr <- data.frame(
  gene_id = c("G1", "G1"),
  cell_type = c("B", "T"),
  pval = c(0.001, 0.02),
  nsnp = c(2, 1),
  beta = c(0.2, -0.1)
)
apply_cellwise_fdr(mr)
build_cell_key(mr)
}

