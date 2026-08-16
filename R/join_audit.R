.cellmr_normalize_by <- function(by) {
  if (!is.character(by) || !length(by) || anyNA(by)) {
    .cellmr_stop("`by` must be a non-empty character vector.")
  }
  if (is.null(names(by)) || all(!nzchar(names(by)))) {
    return(list(left = unname(by), right = unname(by)))
  }
  if (any(!nzchar(names(by)))) {
    .cellmr_stop("Named `by` mappings must name every left-hand column.")
  }
  list(left = names(by), right = unname(by))
}

#' Audit join cardinality before merging cell-resolved results
#'
#' @param left,right Data frames to be joined.
#' @param by Character vector of shared column names, or a named vector mapping
#'   left names to right names.
#' @param relationship Expected relationship: `one-to-one`, `many-to-one`,
#'   `one-to-many`, or `many-to-many`.
#' @param left_name,right_name Labels used in messages.
#' @return A `cellmr_join_audit` object.
#' @export
audit_join_cardinality <- function(
    left,
    right,
    by,
    relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many"),
    left_name = "left",
    right_name = "right") {
  relationship <- match.arg(relationship)
  .cellmr_assert_data_frame(left, left_name)
  .cellmr_assert_data_frame(right, right_name)
  mapping <- .cellmr_normalize_by(by)
  validate_columns(left, mapping$left, left_name)
  validate_columns(right, mapping$right, right_name)

  left_key <- .cellmr_key_string(left, mapping$left, table_name = left_name)
  right_key <- .cellmr_key_string(right, mapping$right, table_name = right_name)
  left_counts <- table(left_key)
  right_counts <- table(right_key)

  left_dups <- any(left_counts > 1L)
  right_dups <- any(right_counts > 1L)
  ok <- switch(
    relationship,
    "one-to-one" = !left_dups && !right_dups,
    "many-to-one" = !right_dups,
    "one-to-many" = !left_dups,
    "many-to-many" = TRUE
  )

  common <- intersect(names(left_counts), names(right_counts))
  matched_rows <- if (length(common)) {
    sum(as.numeric(left_counts[common]) * as.numeric(right_counts[common]))
  } else 0
  unmatched_left <- sum(left_counts[setdiff(names(left_counts), common)])

  result <- list(
    ok = ok,
    relationship = relationship,
    by = mapping,
    left_rows = nrow(left),
    right_rows = nrow(right),
    matched_rows = as.integer(matched_rows),
    predicted_left_join_rows = as.integer(matched_rows + unmatched_left),
    left_duplicate_keys = .cellmr_compact_keys(names(left_counts), left_counts),
    right_duplicate_keys = .cellmr_compact_keys(names(right_counts), right_counts),
    unmatched_left_keys = setdiff(unique(left_key), unique(right_key)),
    unmatched_right_keys = setdiff(unique(right_key), unique(left_key))
  )
  class(result) <- "cellmr_join_audit"
  result
}

#' Join cell-resolved results only after cardinality validation
#'
#' @param left,right Data frames.
#' @param by Join columns; see [audit_join_cardinality()].
#' @param relationship Expected relationship.
#' @param all_x Keep unmatched rows from `left`.
#' @param suffixes Suffixes for duplicated non-key columns.
#' @return Joined data frame in the original left-row order.
#' @export
safe_cell_join <- function(
    left,
    right,
    by,
    relationship = c("one-to-one", "many-to-one", "one-to-many", "many-to-many"),
    all_x = TRUE,
    suffixes = c(".x", ".y")) {
  relationship <- match.arg(relationship)
  audit <- audit_join_cardinality(left, right, by, relationship)
  if (!audit$ok) {
    .cellmr_stop(
      "Unsafe %s join: duplicate key structure violates the declared relationship. Predicted left-join rows: %d from %d left rows.",
      relationship,
      audit$predicted_left_join_rows,
      audit$left_rows
    )
  }
  if (".cellmr_row_order" %in% names(left)) {
    .cellmr_stop("Reserved column `.cellmr_row_order` already exists in `left`.")
  }
  mapping <- .cellmr_normalize_by(by)
  left$.cellmr_row_order <- seq_len(nrow(left))
  joined <- merge(
    left,
    right,
    by.x = mapping$left,
    by.y = mapping$right,
    all.x = all_x,
    sort = FALSE,
    suffixes = suffixes
  )
  joined <- joined[order(joined$.cellmr_row_order), , drop = FALSE]
  joined$.cellmr_row_order <- NULL
  rownames(joined) <- NULL
  attr(joined, "cellmr_join_audit") <- audit
  joined
}

print.cellmr_join_audit <- function(x, ...) {
  cat("cellMRAudit join audit\n")
  cat("  relationship:", x$relationship, "\n")
  cat("  status:", if (x$ok) "PASS" else "FAIL", "\n")
  cat("  rows (left/right):", x$left_rows, "/", x$right_rows, "\n")
  cat("  predicted left-join rows:", x$predicted_left_join_rows, "\n")
  invisible(x)
}

