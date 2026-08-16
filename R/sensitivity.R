#' Audit sensitivity-result integrity
#'
#' Checks composite keys, duplicate tests, instrument-count eligibility, orphan
#' results, missing eligible tests, and suspicious reuse of identical statistics
#' across cell types.
#'
#' @param mr MR result data frame for the associations being audited.
#' @param sensitivity Long-format sensitivity result data frame.
#' @param gene_col,cell_col,outcome_col Composite-key columns.
#' @param nsnp_col Instrument-count column in `mr`.
#' @param test_col Test-name column in `sensitivity`.
#' @param p_col P-value column in `sensitivity`.
#' @param statistic_col Optional test-statistic column.
#' @param minimum_instruments Named numeric vector defining eligibility.
#' @param sep Composite-key separator.
#' @return A structured sensitivity audit.
#' @export
audit_sensitivity_results <- function(
    mr,
    sensitivity,
    gene_col = "gene_id",
    cell_col = "cell_type",
    outcome_col = NULL,
    nsnp_col = "nsnp",
    test_col = "test",
    p_col = "p_value",
    statistic_col = "statistic",
    minimum_instruments = c(
      heterogeneity = 2,
      pleiotropy = 3,
      directionality = 1
    ),
    sep = "||") {
  key_cols <- .cellmr_key_columns(gene_col, cell_col, outcome_col)
  validate_columns(mr, c(key_cols, nsnp_col), "mr")
  validate_columns(sensitivity, c(key_cols, test_col, p_col), "sensitivity")
  if (!is.numeric(mr[[nsnp_col]]) || anyNA(mr[[nsnp_col]]) || any(mr[[nsnp_col]] < 1)) {
    .cellmr_stop("`%s` in `mr` must contain positive instrument counts.", nsnp_col)
  }
  if (!is.numeric(sensitivity[[p_col]])) {
    .cellmr_stop("`%s` in `sensitivity` must be numeric.", p_col)
  }
  invalid_p <- !is.na(sensitivity[[p_col]]) &
    (!is.finite(sensitivity[[p_col]]) | sensitivity[[p_col]] < 0 | sensitivity[[p_col]] > 1)
  if (any(invalid_p)) {
    .cellmr_stop("`%s` contains values outside [0, 1].", p_col)
  }
  if (is.null(names(minimum_instruments)) || any(!nzchar(names(minimum_instruments)))) {
    .cellmr_stop("`minimum_instruments` must be a named numeric vector.")
  }
  if (!is.numeric(minimum_instruments) || anyNA(minimum_instruments) ||
      any(!is.finite(minimum_instruments)) || any(minimum_instruments < 1) ||
      any(minimum_instruments != floor(minimum_instruments))) {
    .cellmr_stop("`minimum_instruments` must contain positive whole numbers.")
  }

  mr_key <- .cellmr_key_string(mr, key_cols, sep, "mr")
  sens_key <- .cellmr_key_string(sensitivity, key_cols, sep, "sensitivity")
  tests <- trimws(tolower(as.character(sensitivity[[test_col]])))
  known <- names(minimum_instruments)
  unknown_tests <- sort(unique(tests[!tests %in% known]))

  mr_counts <- table(mr_key)
  sens_test_key <- paste(sens_key, tests, sep = sep)
  sens_counts <- table(sens_test_key)
  duplicate_mr <- names(mr_counts)[mr_counts > 1L]
  duplicate_sensitivity <- names(sens_counts)[sens_counts > 1L]
  orphan_idx <- which(!sens_key %in% mr_key)

  mr_lookup <- match(sens_key, mr_key)
  required_n <- unname(minimum_instruments[tests])
  ineligible_idx <- which(
    !is.na(mr_lookup) & !is.na(required_n) & mr[[nsnp_col]][mr_lookup] < required_n
  )

  expected <- character()
  for (test_name in known) {
    idx <- which(mr[[nsnp_col]] >= minimum_instruments[[test_name]])
    expected <- c(expected, paste(mr_key[idx], test_name, sep = sep))
  }
  missing_expected <- setdiff(unique(expected), unique(sens_test_key))

  repeated <- data.frame()
  if (!is.null(statistic_col) && statistic_col %in% names(sensitivity)) {
    signature <- paste(
      as.character(sensitivity[[gene_col]]),
      tests,
      format(sensitivity[[p_col]], digits = 15, scientific = TRUE),
      format(sensitivity[[statistic_col]], digits = 15, scientific = TRUE),
      sep = sep
    )
    split_rows <- split(seq_len(nrow(sensitivity)), signature)
    suspicious <- lapply(split_rows, function(idx) {
      cells <- unique(as.character(sensitivity[[cell_col]][idx]))
      if (length(cells) <= 1L) return(NULL)
      data.frame(
        gene = as.character(sensitivity[[gene_col]][idx[1L]]),
        test = tests[idx[1L]],
        p_value = sensitivity[[p_col]][idx[1L]],
        statistic = sensitivity[[statistic_col]][idx[1L]],
        cells = paste(sort(cells), collapse = "; "),
        n_cells = length(cells),
        stringsAsFactors = FALSE
      )
    })
    suspicious <- Filter(Negate(is.null), suspicious)
    if (length(suspicious)) repeated <- do.call(rbind, suspicious)
  }

  issues <- list(
    duplicate_mr_keys = duplicate_mr,
    duplicate_sensitivity_test_keys = duplicate_sensitivity,
    orphan_sensitivity_rows = sensitivity[orphan_idx, , drop = FALSE],
    ineligible_test_rows = sensitivity[ineligible_idx, , drop = FALSE],
    missing_eligible_tests = missing_expected,
    unknown_tests = unknown_tests,
    suspicious_repeated_statistics = repeated
  )
  n_issues <- sum(c(
    length(duplicate_mr),
    length(duplicate_sensitivity),
    nrow(issues$orphan_sensitivity_rows),
    nrow(issues$ineligible_test_rows),
    length(missing_expected),
    length(unknown_tests),
    nrow(repeated)
  ))

  result <- list(
    ok = n_issues == 0L,
    n_mr = nrow(mr),
    n_sensitivity = nrow(sensitivity),
    n_issues = n_issues,
    issues = issues
  )
  class(result) <- "cellmr_sensitivity_audit"
  result
}
