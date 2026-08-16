#' Build a stable gene-cell composite key
#'
#' @param data A data frame.
#' @param gene_col Gene or exposure identifier column.
#' @param cell_col Cell-type column.
#' @param outcome_col Optional outcome or analysis identifier column.
#' @param key_col Name of the new key column.
#' @param sep Separator used between key fields.
#' @return A copy of `data` with the composite key appended.
#' @export
build_cell_key <- function(
    data,
    gene_col = "gene_id",
    cell_col = "cell_type",
    outcome_col = NULL,
    key_col = ".cellmr_key",
    sep = "||") {
  .cellmr_assert_data_frame(data, "data")
  if (key_col %in% names(data)) {
    .cellmr_stop("Key column `%s` already exists.", key_col)
  }
  cols <- .cellmr_key_columns(gene_col, cell_col, outcome_col)
  data[[key_col]] <- .cellmr_key_string(data, cols, sep = sep, table_name = "data")
  data
}

