# Why gene-only joins fail in cell-resolved MR

Cell-resolved analyses estimate associations for biological units such as:

```text
gene + cell type + outcome
```

The gene symbol alone is not a unique identifier. If one gene is tested in
three cell types, a sensitivity statistic calculated for one model must not be
silently copied to the other two models.

## Minimal example

The synthetic files in `inst/extdata/` deliberately include `GENE1` in B
cells, T cells, and monocytes. Joining MR and sensitivity results by `gene_id`
would create a many-to-many match and could attribute the same result to the
wrong cell type.

```r
mr <- read.csv("inst/extdata/synthetic_mr.csv")
sens_bad <- read.csv("inst/extdata/synthetic_sensitivity_bad.csv")

audit_join_cardinality(
  mr,
  sens_bad,
  by = "gene_id",
  relationship = "many-to-one"
)
```

The audit fails because the right-hand table is not unique by gene. The safe
alternative makes the biological unit explicit:

```r
audit_join_cardinality(
  mr,
  sens_bad,
  by = c("gene_id", "cell_type", "outcome"),
  relationship = "one-to-one"
)
```

This second check also fails, but for the correct reason: the synthetic bad
file contains a heterogeneity result for a one-instrument model. That result
is not eligible for the test and should be regenerated or removed.

## Recommended contract

1. Define the analysis unit before running downstream tests.
2. Carry every key field through MR, sensitivity, colocalization, and
   replication outputs.
3. Declare the expected join relationship before merging.
4. Stop when keys are duplicated or rows would inflate unexpectedly.
5. Record which tests were eligible from the number of instruments.

`cellMRAudit` implements this contract without modifying source tables.
