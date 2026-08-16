root <- normalizePath(".", winslash = "/", mustWork = TRUE)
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
sensitivity <- read_example("synthetic_sensitivity.csv")
coloc <- read_example("synthetic_coloc.csv")
replication <- read_example("synthetic_replication.csv")

audit <- cellmr_audit(
  mr,
  sensitivity = sensitivity,
  coloc = coloc,
  replication = replication,
  outcome_col = "outcome"
)

print(audit)
print(audit$coloc$selected)
print(audit$replication$replicated)

