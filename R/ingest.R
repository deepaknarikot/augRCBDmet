#' Standardize an Augmented RCBD Dataset
#'
#' Validates and normalizes a data frame, tibble, or data.table into a
#' standardized `aug_data` S3 object for single- or multi-environment
#' augmented RCBD analysis. Automatically maps common plant-breeding column
#' names, scrubs messy missing tokens and summary rows, coerces text-formatted
#' numeric traits, and detects replicated checks versus unreplicated test lines.
#'
#' @param data A `data.frame` (or tibble/data.table) containing trial data.
#' @param block Optional character scalar naming the block/replication column.
#'   Auto-detected if `NULL`.
#' @param trt Optional character scalar naming the genotype/treatment/accession
#'   column. Auto-detected if `NULL`.
#' @param env Optional character scalar naming the environment/location/year
#'   column. Auto-detected if `NULL`; defaults to a single environment `"Env1"`.
#' @param traits Optional character vector of trait column names to analyze.
#'   If `NULL`, all remaining numeric (or numeric-coercible) columns are used.
#' @param checks Optional character vector of check genotype names. If `NULL`,
#'   treatments appearing in two or more blocks within an environment are
#'   automatically classified as checks.
#' @param na_strings Character vector of tokens treated as missing values.
#'
#' @return An S3 object of class `"aug_data"` containing normalized `$data`,
#'   trial metadata `$meta`, and any data-cleaning `$warnings`.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Blk = rep(1:3, each = 4),
#'   Accessions = c(
#'     "C1", "C2", "T1", "T2",
#'     "C1", "C2", "T3", "T4",
#'     "C1", "C2", "T5", "T6"
#'   ),
#'   Yield = c(12.1, 14.3, 11.0, 15.2, 12.5, 13.9, 10.8, 16.1, 11.9, 14.0, 13.4, 12.8)
#' )
#' aug <- as_aug_data(df)
#' aug
as_aug_data <- function(data,
                        block = NULL,
                        trt = NULL,
                        env = NULL,
                        traits = NULL,
                        checks = NULL,
                        na_strings = c("", "NA", "N/A", "na", "-", ".", "missing", "NULL")) {
  if (!is.data.frame(data)) {
    cli::cli_abort("{.arg data} must be a data.frame, tibble, or data.table.")
  }

  # Coerce tibbles / data.tables safely to plain base data.frame
  df <- as.data.frame(data, stringsAsFactors = FALSE)
  warnings_log <- character(0)

  # Trim whitespace and normalize messy NA tokens across character columns
  for (nm in names(df)) {
    if (is.factor(df[[nm]])) {
      df[[nm]] <- as.character(df[[nm]])
    }
    if (is.character(df[[nm]])) {
      vals <- trimws(df[[nm]])
      vals[vals %in% na_strings] <- NA_character_
      df[[nm]] <- vals
    }
  }

  # Drop completely empty rows and columns
  non_empty_rows <- rowSums(!is.na(df)) > 0L
  if (any(!non_empty_rows)) {
    warnings_log <- c(
      warnings_log,
      sprintf("Dropped %d completely empty row(s).", sum(!non_empty_rows))
    )
    df <- df[non_empty_rows, , drop = FALSE]
  }
  non_empty_cols <- colSums(!is.na(df)) > 0L
  df <- df[, non_empty_cols, drop = FALSE]

  if (nrow(df) == 0L || ncol(df) == 0L) {
    cli::cli_abort("No usable rows or columns remain after removing empty entries.")
  }

  # Resolve block, treatment, and environment columns
  block_col <- .resolve_col(
    names(df), block, "block",
    c("block", "blk", "blocks", "rep", "replication", "replicate", "b"),
    required = TRUE
  )
  trt_col <- .resolve_col(
    names(df), trt, "trt",
    c(
      "trt", "treatment", "treatments", "genotype", "genotypes", "geno",
      "accession", "accessions", "entry", "entries", "line", "lines",
      "variety", "varieties", "cultivar", "genotypecode", "genocode"
    ),
    required = TRUE
  )
  env_col <- .resolve_col(
    names(df), env, "env",
    c(
      "env", "environment", "environments", "loc", "location", "locations",
      "site", "sites", "year", "years", "season", "seasons",
      "trial", "trials", "sheetenv"
    ),
    required = FALSE
  )

  # Drop accidental summary rows at bottom of spreadsheets
  summary_pat <- "^(mean|grand mean|overall mean|total|sum|average|avg|cv|cv%|se|sem|cd|lsd|sd|min|max)$"
  is_summary <- grepl(summary_pat, tolower(as.character(df[[trt_col]]))) |
    grepl(summary_pat, tolower(as.character(df[[block_col]])))
  is_summary[is.na(is_summary)] <- FALSE
  if (any(is_summary)) {
    warnings_log <- c(
      warnings_log,
      sprintf("Dropped %d summary row(s) (e.g., Mean/Total).", sum(is_summary))
    )
    df <- df[!is_summary, , drop = FALSE]
  }

  # Drop stray footnote rows missing block or treatment IDs
  bad_id <- is.na(df[[block_col]]) | is.na(df[[trt_col]])
  if (any(bad_id)) {
    warnings_log <- c(
      warnings_log,
      sprintf("Dropped %d row(s) with missing block or treatment IDs.", sum(bad_id))
    )
    df <- df[!bad_id, , drop = FALSE]
  }

  if (nrow(df) == 0L) {
    cli::cli_abort("No valid trial rows remain after cleaning.")
  }

  # Identify and coerce trait columns
  id_cols <- c(block_col, trt_col, env_col)
  skip_norm <- c(
    "plot", "plotno", "plotid", "row", "col", "column", "range", "pass",
    "srno", "sno", "slno", "serial", "serialno", "id", "index", "notes", "remarks"
  )

  if (is.null(traits)) {
    candidates <- setdiff(names(df), id_cols)
    trait_cols <- character(0)
    for (nm in candidates) {
      if (.norm_name(nm) %in% skip_norm) next
      col_val <- df[[nm]]
      if (is.numeric(col_val)) {
        trait_cols <- c(trait_cols, nm)
      } else if (is.character(col_val)) {
        non_na <- col_val[!is.na(col_val)]
        if (length(non_na) > 0L) {
          parsed <- suppressWarnings(as.numeric(non_na))
          if (mean(!is.na(parsed)) >= 0.8) {
            n_bad <- sum(is.na(parsed))
            df[[nm]] <- suppressWarnings(as.numeric(col_val))
            trait_cols <- c(trait_cols, nm)
            if (n_bad > 0L) {
              warnings_log <- c(
                warnings_log,
                sprintf("Coerced trait '%s' to numeric (%d non-numeric value(s) set to NA).", nm, n_bad)
              )
            }
          }
        }
      }
    }
  } else {
    missing_traits <- setdiff(traits, names(df))
    if (length(missing_traits) > 0L) {
      cli::cli_abort("Trait column(s) not found: {.val {missing_traits}}.")
    }
    trait_cols <- traits
    for (nm in trait_cols) {
      if (!is.numeric(df[[nm]])) {
        non_na <- df[[nm]][!is.na(df[[nm]])]
        parsed <- suppressWarnings(as.numeric(non_na))
        n_bad <- sum(is.na(parsed))
        df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
        if (n_bad > 0L) {
          warnings_log <- c(
            warnings_log,
            sprintf("Coerced trait '%s' to numeric (%d non-numeric value(s) set to NA).", nm, n_bad)
          )
        }
      }
    }
  }

  if (length(trait_cols) == 0L) {
    cli::cli_abort("No numeric trait columns found. Supply {.arg traits} explicitly.")
  }

  # Build canonical output data.frame
  env_vals <- if (is.null(env_col)) rep("Env1", nrow(df)) else as.character(df[[env_col]])
  env_vals[is.na(env_vals)] <- "Env1"

  out <- data.frame(
    env = factor(env_vals),
    block = factor(as.character(df[[block_col]])),
    trt = factor(as.character(df[[trt_col]])),
    stringsAsFactors = FALSE
  )

  # Detect or validate checks (entries appearing in >= 2 distinct blocks in an env)
  if (is.null(checks)) {
    env_split <- split(out, out$env)
    detected <- unique(unlist(lapply(env_split, function(sub) {
      tbl <- table(sub$trt, sub$block)
      n_blks <- rowSums(tbl > 0L)
      names(n_blks)[n_blks >= 2L]
    })))
    if (length(detected) == 0L) {
      cli::cli_abort(
        "Could not auto-detect checks (no treatment appears in 2 or more blocks). Supply {.arg checks} explicitly."
      )
    }
    checks_vec <- sort(as.character(detected))
  } else {
    checks_vec <- unique(trimws(as.character(checks)))
    missing_chk <- setdiff(checks_vec, levels(out$trt))
    if (length(missing_chk) > 0L) {
      cli::cli_abort(
        "Specified check(s) not found in {.field {trt_col}}: {.val {missing_chk}}."
      )
    }
  }

  out$is_check <- as.character(out$trt) %in% checks_vec
  for (nm in trait_cols) {
    out[[nm]] <- as.numeric(df[[nm]])
  }
  rownames(out) <- NULL

  envs <- levels(out$env)
  tests_vec <- sort(setdiff(levels(out$trt), checks_vec))

  structure(
    list(
      data = out,
      meta = list(
        design_type = if (length(envs) > 1L) "multi" else "single",
        n_rows = nrow(out),
        n_env = length(envs),
        envs = envs,
        n_blocks = length(unique(paste(out$env, out$block, sep = "::"))),
        n_checks = length(checks_vec),
        n_tests = length(tests_vec),
        checks = checks_vec,
        tests = tests_vec,
        traits = trait_cols,
        col_map = list(
          block = block_col,
          trt = trt_col,
          env = env_col
        )
      ),
      warnings = warnings_log
    ),
    class = "aug_data"
  )
}

#' Read an Augmented RCBD Trial From CSV, TSV, or Excel
#'
#' Imports trial data from a `.csv`, `.tsv`, `.txt`, or `.xlsx`/`.xls` file and
#' passes it through [as_aug_data()]. For multi-sheet Excel workbooks, pass
#' `sheet = "all"` to combine every sheet and automatically use sheet names as
#' environments when no environment column is present.
#'
#' @param path Path to a CSV, TSV, TXT, or Excel file.
#' @param sheet Sheet name, index, or `"all"` for Excel workbooks. Ignored for
#'   text files.
#' @param ... Additional arguments passed to [as_aug_data()] (such as `block`,
#'   `trt`, `env`, `traits`, or `checks`).
#'
#' @return An S3 object of class `"aug_data"`.
#' @export
#'
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' df <- data.frame(
#'   Blk = rep(1:2, each = 4),
#'   Accessions = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4"),
#'   EY = c(10.2, 11.5, 9.8, 12.1, 10.5, 11.2, 13.0, 8.9)
#' )
#' utils::write.csv(df, tmp, row.names = FALSE)
#' aug <- read_aug(tmp)
#' aug
#' unlink(tmp)
read_aug <- function(path, sheet = NULL, ...) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    cli::cli_abort("File does not exist: {.path {path}}.")
  }

  bn <- basename(path)
  ext <- if (!grepl("\\.", bn)) "" else tolower(sub(".*\\.([^.]+)$", "\\1", bn))

  raw_df <- if (ext == "csv") {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("xlsx", "xls")) {
    rlang::check_installed("readxl", reason = "to import Excel trial workbooks.")
    if (identical(sheet, "all")) {
      sh_names <- readxl::excel_sheets(path)
      dfs <- lapply(sh_names, function(sh) {
        d <- as.data.frame(readxl::read_excel(path, sheet = sh), stringsAsFactors = FALSE)
        if (nrow(d) > 0L) {
          d$sheet_env <- sh
        }
        d
      })
      dfs <- Filter(function(d) nrow(d) > 0L, dfs)
      .rbind_fill(dfs)
    } else if (is.null(sheet)) {
      as.data.frame(readxl::read_excel(path), stringsAsFactors = FALSE)
    } else {
      as.data.frame(readxl::read_excel(path, sheet = sheet), stringsAsFactors = FALSE)
    }
  } else {
    cli::cli_abort(
      "Unsupported file extension {.val {ext}}. Use .csv, .tsv, .txt, .xlsx, or .xls."
    )
  }

  as_aug_data(raw_df, ...)
}

#' @export
print.aug_data <- function(x, ...) {
  m <- x$meta
  chk_str <- paste(utils::head(m$checks, 6L), collapse = ", ")
  if (m$n_checks > 6L) chk_str <- paste0(chk_str, ", ...")

  cli::cli_h3("Augmented RCBD Dataset ({m$design_type}-environment)")
  cli::cli_ul(c(
    "Plots: {m$n_rows} | Environments: {m$n_env} ({paste(m$envs, collapse = ', ')})",
    "Checks ({m$n_checks}): {chk_str}",
    "Test entries: {m$n_tests} | Traits ({length(m$traits)}): {paste(m$traits, collapse = ', ')}"
  ))
  if (length(x$warnings) > 0L) {
    cli::cli_alert_warning("Cleaning notes ({length(x$warnings)}):")
    for (w in x$warnings) {
      cli::cli_bullets(c("!" = w))
    }
  }
  invisible(x)
}

# ---- Internal helpers -------------------------------------------------------

.norm_name <- function(x) {
  gsub("[^a-z0-9]", "", tolower(x))
}

.resolve_col <- function(col_names, user_val, arg_name, candidates, required = TRUE) {
  if (!is.null(user_val)) {
    if (!user_val %in% col_names) {
      cli::cli_abort("Column {.val {user_val}} supplied to {.arg {arg_name}} was not found.")
    }
    return(user_val)
  }
  norm <- .norm_name(col_names)
  idx <- match(candidates, norm)
  idx <- idx[!is.na(idx)]
  if (length(idx) > 0L) {
    return(col_names[idx[1L]])
  }
  if (required) {
    cli::cli_abort(
      "Could not auto-detect the {.arg {arg_name}} column. Supply {.arg {arg_name}} explicitly."
    )
  }
  NULL
}

.rbind_fill <- function(dfs) {
  all_cols <- unique(unlist(lapply(dfs, names)))
  aligned <- lapply(dfs, function(d) {
    missing_cols <- setdiff(all_cols, names(d))
    for (mc in missing_cols) {
      d[[mc]] <- NA
    }
    d[, all_cols, drop = FALSE]
  })
  do.call(rbind, aligned)
}