# =============================================================================
# DATA-READING HELPERS
# =============================================================================

# Converts character columns that actually hold numbers (including decimal
# commas such as "12,5") into numeric columns. Other columns are left untouched.
coerce_numeric_columns <- function(df) {
  for (col_name in names(df)) {
    col_vals <- df[[col_name]]
    if (!is.character(col_vals)) next

    trimmed    <- trimws(col_vals)
    non_empty  <- !is.na(trimmed) & trimmed != ""
    if (!any(non_empty)) next

    direct <- suppressWarnings(as.numeric(trimmed))
    if (all(!is.na(direct[non_empty]))) {
      df[[col_name]] <- direct
    } else if (all(grepl("^-?[0-9]+(,[0-9]+)?$", trimmed[non_empty]))) {
      df[[col_name]] <- suppressWarnings(as.numeric(sub(",", ".", trimmed, fixed = TRUE)))
    }
  }
  df
}

# Reads a CSV file. Detects the separator (comma, semicolon or tab) and falls back
# to Latin-1 encoding if the file is not valid UTF-8.
read_csv_file <- function(path) {
  first_line <- readLines(path, n = 1, warn = FALSE)
  if (length(first_line) == 0 || !nzchar(gsub("[[:space:]]", "", first_line, useBytes = TRUE))) {
    stop("the file is empty.")
  }
  separators <- c(",", ";", "\t")
  counts <- vapply(separators, function(s) {
    nchar(gsub(paste0("[^", s, "]"), "", first_line, useBytes = TRUE), type = "bytes")
  }, numeric(1))
  sep <- if (max(counts) == 0) "," else separators[which.max(counts)]

  read_with_encoding <- function(enc) {
    utils::read.csv(path, sep = sep, header = TRUE, stringsAsFactors = FALSE,
                    check.names = FALSE, na.strings = c("", "NA", "N/A"),
                    fileEncoding = enc, strip.white = TRUE)
  }

  df <- tryCatch(
    withCallingHandlers(
      read_with_encoding("UTF-8-BOM"),
      warning = function(w) {
        if (grepl("invalid input|multibyte|embedded nul", conditionMessage(w))) {
          stop("encoding problem")
        }
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) read_with_encoding("latin1")
  )
  coerce_numeric_columns(df)
}

# Reads one sheet of an Excel file (.xlsx or .xls).
read_excel_file <- function(path, sheet = NULL) {
  sheets <- readxl::excel_sheets(path)
  if (length(sheets) == 0) stop("the workbook has no sheets.")
  if (is.null(sheet) || !(sheet %in% sheets)) sheet <- sheets[1]
  df <- suppressMessages(suppressWarnings(
    readxl::read_excel(path, sheet = sheet)
  ))
  coerce_numeric_columns(as.data.frame(df, stringsAsFactors = FALSE))
}
