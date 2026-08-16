# cellMRAudit

[![R-CMD-check](https://github.com/EdisonJ1/cellMRAudit/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EdisonJ1/cellMRAudit/actions/workflows/R-CMD-check.yaml)

`cellMRAudit` is a dependency-light R package for auditing evidence chains in
cell-resolved Mendelian randomization (MR) studies.

It focuses on a common reproducibility failure: results are generated per
gene-cell pair, but downstream sensitivity, colocalization, or replication
tables are joined by gene ID alone. A single gene appearing in several cell
types can then inherit the same statistic several times and be mislabeled as
multiple independent findings.

The package makes the composite biological unit explicit and fails loudly when
a join can inflate or misattribute rows.

## What it does

- creates stable gene-cell or gene-cell-outcome keys;
- applies Benjamini-Hochberg FDR within each cell type;
- audits one-to-one, many-to-one, and other join relationships before merging;
- blocks unsafe joins that omit cell context;
- verifies whether heterogeneity and MR-Egger tests were eligible for the
  available number of instruments;
- prioritizes colocalized gene-cell signals with a configurable PP.H4 cutoff;
- summarizes independent replication with FDR and effect-direction checks;
- produces a compact audit object without changing source data.

`cellMRAudit` does not replace MR estimation packages such as
[TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR) or colocalization methods
such as `coloc`. It validates and integrates their tabular outputs.

## Quick start

```r
source("R/utils.R")
source("R/keys.R")
source("R/fdr.R")
source("R/join_audit.R")
source("R/sensitivity.R")
source("R/coloc.R")
source("R/replication.R")
source("R/pipeline.R")

mr <- read.csv("inst/extdata/synthetic_mr.csv", check.names = FALSE)
sens <- read.csv("inst/extdata/synthetic_sensitivity.csv", check.names = FALSE)
coloc <- read.csv("inst/extdata/synthetic_coloc.csv", check.names = FALSE)
rep <- read.csv("inst/extdata/synthetic_replication.csv", check.names = FALSE)

audit <- cellmr_audit(
  mr = mr,
  sensitivity = sens,
  coloc = coloc,
  replication = rep,
  gene_col = "gene_id",
  cell_col = "cell_type",
  outcome_col = "outcome",
  p_col = "pval",
  nsnp_col = "nsnp"
)

print(audit)
audit$issues
audit$coloc$selected
audit$replication$replicated
```

To install from a local checkout:

```sh
R CMD INSTALL .
```

## Core functions

| Function | Purpose |
|---|---|
| `build_cell_key()` | Build a composite key and reject missing key fields. |
| `apply_cellwise_fdr()` | Apply BH correction separately within each cell type. |
| `audit_join_cardinality()` | Quantify duplicate keys and predicted row inflation. |
| `safe_cell_join()` | Merge only after the declared relationship is validated. |
| `audit_sensitivity_results()` | Check key integrity, test eligibility, and suspicious repeated statistics. |
| `prioritize_coloc()` | Select gene-cell signals by PP.H4 and summarize genes/cells. |
| `summarize_replication()` | Require matching keys, FDR support, and consistent effect direction. |
| `cellmr_audit()` | Run the checks as a single non-destructive audit. |

## Why composite keys matter

Suppose `GENE1` is tested in B cells, T cells, and monocytes. A heterogeneity
result calculated only for the T-cell model cannot be joined safely by
`gene_id` alone. The correct key is at least `gene_id + cell_type`, and often
also includes the outcome or analysis ID.

```r
audit_join_cardinality(
  mr,
  sens,
  by = c("gene_id", "cell_type", "outcome"),
  relationship = "one-to-one"
)
```

## Data policy

The repository contains synthetic examples only. It intentionally excludes
unpublished manuscripts, personal information, credentials, restricted GWAS
data, and study-specific result files. Users should verify the redistribution
terms of every summary-statistics source before publishing derived data.

## Roadmap

- import adapters for common `TwoSampleMR` and `coloc` column names;
- machine-readable audit reports (JSON and HTML);
- optional STROBE-MR reporting checks;
- property-based tests for join and key edge cases;
- a vignette using a fully public, redistributable example dataset.

## Development status

This is an initial package scaffold maintained by Zhiping Jia
(`jzp0517@gmail.com`). Before tagging version `0.1.0`, run `R CMD check` and
review the API. Source and issue tracking are hosted at
<https://github.com/EdisonJ1/cellMRAudit>.
