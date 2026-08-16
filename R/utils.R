.cellmr_stop <- function(fmt, ...) {
  stop(sprintf(fmt, ...), call. = FALSE)
}

.cellmr_assert_data_frame <- function(x, name) {
  if (!is.data.frame(x)) {
    .cellmr_stop("`%s` must be a data.frame.", name)
  }
  invisible(TRUE)
}

#' Validate required columns
#'
#' @param data A data frame.
#' @param required Character vector of required column names.
#' @param table_name Label used in error messages.
#' @return The input data, invisibly.
#' @export
validate_columns <- function(data, required, table_name = deparse(substitute(data))) {
  .cellmr_assert_data_frame(data, table_name)
  if (!is.character(required) || length(required) == 0L || anyNA(required)) {
    .cellmr_stop("`required` must be a non-empty character vector without NA values.")
  }
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols)) {
    .cellmr_stop(
      "%s is missing required column(s): %s",
      table_name,
      paste(missing_cols, collapse = ", ")
    )
  }
  invisible(data)
}

.cellmr_key_columns <- function(gene_col, cell_col, outcome_col = NULL) {
  cols <- c(gene_col, cell_col)
  if (!is.null(outcome_col)) cols <- c(cols, outcome_col)
  cols
}

.cellmr_key_string <- function(data, cols, sep = "||", table_name = "data") {
  validate_columns(data, cols, table_name)
  values <- lapply(data[cols], function(x) trimws(as.character(x)))
  bad <- Reduce(`|`, lapply(values, function(x) is.na(x) | !nzchar(x)))
  if (any(bad)) {
    .cellmr_stop(
      "%s contains %d row(s) with missing or empty composite-key fields.",
      table_name,
      sum(bad)
    )
  }
  contains_sep <- Reduce(`|`, lapply(values, function(x) grepl(sep, x, fixed = TRUE)))
  if (any(contains_sep)) {
    .cellmr_stop("%s contains the key separator `%s` inside a key field.", table_name, sep)
  }
  do.call(paste, c(values, sep = sep))
}

.cellmr_compact_keys <- function(keys, counts, limit = 10L) {
  idx <- which(counts > 1L)
  if (!length(idx)) {
    return(data.frame(key = character(), n = integer(), stringsAsFactors = FALSE))
  }
  idx <- idx[seq_len(min(length(idx), limit))]
  data.frame(key = keys[idx], n = as.integer(counts[idx]), stringsAsFactors = FALSE)
}

