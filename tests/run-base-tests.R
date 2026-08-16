args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1L]) else "tests/run-base-tests.R"
root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)

for (file in c(
  "utils.R", "keys.R", "fdr.R", "join_audit.R", "sensitivity.R",
  "coloc.R", "replication.R", "pipeline.R"
)) {
  source(file.path(root, "R", file))
}

read_example <- function(name) {
  read.csv(file.path(root, "inst", "extdata", name), check.names = FALSE)
}

mr <- read_example("synthetic_mr.csv")
sens <- read_example("synthetic_sensitivity.csv")
sens_bad <- read_example("synthetic_sensitivity_bad.csv")
coloc <- read_example("synthetic_coloc.csv")
rep <- read_example("synthetic_replication.csv")

keyed <- build_cell_key(mr, outcome_col = "outcome")
stopifnot(length(unique(keyed$.cellmr_key)) == nrow(keyed))

adjusted <- apply_cellwise_fdr(mr)
stopifnot(all(adjusted$fdr_cell >= adjusted$pval))

clean_audit <- audit_sensitivity_results(mr, sens, outcome_col = "outcome")
stopifnot(isTRUE(clean_audit$ok), clean_audit$n_issues == 0L)

bad_audit <- audit_sensitivity_results(mr, sens_bad, outcome_col = "outcome")
stopifnot(!isTRUE(bad_audit$ok))
stopifnot(nrow(bad_audit$issues$ineligible_test_rows) == 1L)
stopifnot(nrow(bad_audit$issues$suspicious_repeated_statistics) == 1L)

gene_only <- audit_join_cardinality(
  mr,
  sens_bad,
  by = "gene_id",
  relationship = "many-to-one"
)
stopifnot(!isTRUE(gene_only$ok))

coloc_result <- prioritize_coloc(coloc)
stopifnot(coloc_result$selected_n == 3L, coloc_result$unique_genes_n == 2L)

rep_result <- summarize_replication(
  coloc_result$selected,
  rep,
  outcome_col = "outcome"
)
stopifnot(rep_result$replicated_n == 2L)

full <- cellmr_audit(
  mr,
  sensitivity = sens,
  coloc = coloc,
  replication = rep,
  outcome_col = "outcome"
)
stopifnot(full$mr$tested == 6L)
stopifnot(full$mr$significant_n == 5L)
stopifnot(full$coloc$selected_n == 3L)
stopifnot(full$replication$replicated_n == 2L)

cat("All base R tests passed.\n")
