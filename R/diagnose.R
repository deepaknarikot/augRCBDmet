#' Preflight Health Audit for an Augmented RCBD Trial
#'
#' Audits single- or multi-environment augmented RCBD data prior to analysis.
#' Checks block-by-check completeness, design connectivity across blocks,
#' duplicated test genotypes, error degrees of freedom, missing trait values,
#' near-zero variance traits, skewness, and extreme IQR outliers.
#'
#' @param x An `"aug_data"` object from [as_aug_data()] or [read_aug()], or a
#'   raw `data.frame` (which will be coerced via [as_aug_data()]).
#' @param outlier_mult Numeric multiplier for IQR outlier detection (default `3`
#'   flags extreme outliers; use `1.5` for standard Tukey fences).
#'
#' @return An S3 object of class `"aug_diagnosis"` containing `$design_audit`
#'   (per-environment design checks), `$trait_audit` (per-environment trait
#'   quality metrics), `$issues` (data frame of warnings/errors), and overall
#'   `$status` (`"ok"`, `"warning"`, or `"error"`).
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Block = rep(1:3, each = 4),
#'   Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'   Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
#' )
#' diagnose_trial(df)
diagnose_trial <- function(x, outlier_mult = 3) {
  if (is.data.frame(x)) {
    x <- as_aug_data(x)
  }
  if (!inherits(x, "aug_data")) {
    cli::cli_abort("{.arg x} must be an {.cls aug_data} object or a data.frame.")
  }

  df <- x$data
  envs <- x$meta$envs
  traits <- x$meta$traits
  checks <- x$meta$checks

  design_rows <- list()
  trait_rows <- list()
  issues <- list()

  make_issue <- function(env, severity, code, message) {
    data.frame(
      env = env,
      severity = severity,
      code = code,
      message = message,
      stringsAsFactors = FALSE
    )
  }

  for (ev in envs) {
    sub <- df[df$env == ev, , drop = FALSE]
    sub$block <- droplevels(sub$block)
    sub$trt <- droplevels(sub$trt)

    n_blk <- nlevels(sub$block)
    chk_sub <- sub[sub$is_check, , drop = FALSE]
    tst_sub <- sub[!sub$is_check, , drop = FALSE]

    chk_present <- intersect(checks, as.character(unique(chk_sub$trt)))
    n_chk <- length(chk_present)
    n_tst <- length(unique(as.character(tst_sub$trt)))

    # Check-by-block incidence matrix
    if (nrow(chk_sub) > 0L) {
      chk_tbl <- table(
        factor(as.character(chk_sub$trt), levels = chk_present),
        sub$block[sub$is_check]
      )
      missing_chk_cells <- sum(chk_tbl == 0L)
      dup_chk_cells <- sum(chk_tbl > 1L)
      n_comp <- .count_components(t(chk_tbl > 0L))
    } else {
      missing_chk_cells <- n_blk * length(checks)
      dup_chk_cells <- 0L
      n_comp <- n_blk
    }

    # Duplicated test entries within the same environment
    dup_tests <- if (nrow(tst_sub) > 0L) {
      tst_counts <- table(as.character(tst_sub$trt))
      sum(tst_counts > 1L)
    } else {
      0L
    }

    # Approximate check-block residual degrees of freedom
    df_err <- max(0L, nrow(chk_sub) - n_blk - n_chk + n_comp)

    env_status <- "ok"
    if (n_blk < 2L || n_chk < 2L || df_err < 1L) {
      env_status <- "error"
      issues[[length(issues) + 1L]] <- make_issue(
        ev, "error", "insufficient_df",
        sprintf(
          "Insufficient error df (%d): need >= 2 blocks and >= 2 checks (found %d block(s), %d check(s)).",
          df_err, n_blk, n_chk
        )
      )
    }
    if (n_comp > 1L) {
      env_status <- "error"
      issues[[length(issues) + 1L]] <- make_issue(
        ev, "error", "disconnected_blocks",
        sprintf(
          "Blocks form %d disconnected groups (not linked by shared checks); classical block adjustment is impossible.",
          n_comp
        )
      )
    }
    if (missing_chk_cells > 0L) {
      if (env_status == "ok") env_status <- "warning"
      issues[[length(issues) + 1L]] <- make_issue(
        ev, "warning", "incomplete_checks",
        sprintf(
          "%d missing check-by-block cell(s); fit_aug_single() will use connected OLS BLUEs instead of exact Federer closed-form.",
          missing_chk_cells
        )
      )
    }
    if (dup_chk_cells > 0L) {
      if (env_status == "ok") env_status <- "warning"
      issues[[length(issues) + 1L]] <- make_issue(
        ev, "warning", "duplicate_checks",
        sprintf("%d check-by-block cell(s) have > 1 plot.", dup_chk_cells)
      )
    }
    if (dup_tests > 0L) {
      if (env_status == "ok") env_status <- "warning"
      issues[[length(issues) + 1L]] <- make_issue(
        ev, "warning", "duplicate_tests",
        sprintf("%d test entry(ies) appear more than once in this environment.", dup_tests)
      )
    }

    design_rows[[length(design_rows) + 1L]] <- data.frame(
      env = ev,
      n_plots = nrow(sub),
      n_blocks = n_blk,
      n_checks = n_chk,
      n_tests = n_tst,
      df_error = df_err,
      connected = n_comp == 1L,
      missing_check_cells = missing_chk_cells,
      duplicate_tests = dup_tests,
      status = env_status,
      stringsAsFactors = FALSE
    )

    # Audit every trait within this environment
    for (tr in traits) {
      v <- sub[[tr]]
      n_na <- sum(is.na(v))
      pct_na <- 100 * n_na / length(v)
      v_obs <- v[!is.na(v)]
      sd_val <- if (length(v_obs) >= 2L) stats::sd(v_obs) else NA_real_
      skew_val <- .calc_skewness(v_obs)

      n_out <- 0L
      if (length(v_obs) >= 4L && !is.na(sd_val) && sd_val > 0) {
        q <- stats::quantile(v_obs, probs = c(0.25, 0.75), names = FALSE)
        iqr_val <- q[2L] - q[1L]
        if (iqr_val > 0) {
          n_out <- sum(v_obs < (q[1L] - outlier_mult * iqr_val) |
            v_obs > (q[2L] + outlier_mult * iqr_val))
        }
      }

      if (length(v_obs) < 4L || is.na(sd_val) || sd_val < 1e-10) {
        issues[[length(issues) + 1L]] <- make_issue(
          ev, "error", "zero_variance",
          sprintf("Trait '%s' has near-zero variance or < 4 observations.", tr)
        )
      } else {
        if (pct_na > 10) {
          issues[[length(issues) + 1L]] <- make_issue(
            ev, "warning", "high_missingness",
            sprintf("Trait '%s' has %.1f%% missing values (%d plot(s)).", tr, pct_na, n_na)
          )
        }
        if (!is.na(skew_val) && abs(skew_val) > 1.5) {
          issues[[length(issues) + 1L]] <- make_issue(
            ev, "warning", "high_skewness",
            sprintf("Trait '%s' is strongly skewed (skewness = %.2f); consider a log or Box-Cox transform.", tr, skew_val)
          )
        }
        if (n_out > 0L) {
          issues[[length(issues) + 1L]] <- make_issue(
            ev, "warning", "extreme_outliers",
            sprintf("Trait '%s' has %d extreme outlier(s) beyond %.1f x IQR.", tr, n_out, outlier_mult)
          )
        }
      }

      trait_rows[[length(trait_rows) + 1L]] <- data.frame(
        env = ev,
        trait = tr,
        n_obs = length(v_obs),
        n_na = n_na,
        pct_na = round(pct_na, 1),
        mean = if (length(v_obs) > 0L) mean(v_obs) else NA_real_,
        sd = sd_val,
        skewness = skew_val,
        n_outliers = n_out,
        stringsAsFactors = FALSE
      )
    }
  }

  design_audit <- do.call(rbind, design_rows)
  trait_audit <- do.call(rbind, trait_rows)
  issues_df <- if (length(issues) > 0L) {
    do.call(rbind, issues)
  } else {
    data.frame(
      env = character(0),
      severity = character(0),
      code = character(0),
      message = character(0),
      stringsAsFactors = FALSE
    )
  }

  overall_status <- if (any(issues_df$severity == "error")) {
    "error"
  } else if (any(issues_df$severity == "warning")) {
    "warning"
  } else {
    "ok"
  }

  structure(
    list(
      status = overall_status,
      design_audit = design_audit,
      trait_audit = trait_audit,
      issues = issues_df
    ),
    class = "aug_diagnosis"
  )
}

#' @export
print.aug_diagnosis <- function(x, ...) {
  cli::cli_h3("Augmented RCBD Preflight Audit")
  if (x$status == "ok") {
    cli::cli_alert_success("All design and trait checks passed cleanly.")
  } else if (x$status == "warning") {
    cli::cli_alert_warning("Design is analyzable with {nrow(x$issues)} warning(s).")
  } else {
    cli::cli_alert_danger("Blocking issue(s) found ({sum(x$issues$severity == 'error')} error(s)).")
  }

  print(x$design_audit, row.names = FALSE)

  if (nrow(x$issues) > 0L) {
    cat("\n")
    for (i in seq_len(nrow(x$issues))) {
      prefix <- if (x$issues$severity[i] == "error") "x" else "!"
      txt <- sprintf("[%s] %s", x$issues$env[i], x$issues$message[i])
      cli::cli_bullets(stats::setNames(txt, prefix))
    }
  }
  invisible(x)
}

# ---- Internal helpers -------------------------------------------------------

.count_components <- function(blk_chk_mat) {
  n <- nrow(blk_chk_mat)
  if (n <= 1L) return(n)
  adj <- (blk_chk_mat %*% t(blk_chk_mat)) > 0
  visited <- rep(FALSE, n)
  comps <- 0L
  for (start in seq_len(n)) {
    if (visited[start]) next
    comps <- comps + 1L
    queue <- start
    visited[start] <- TRUE
    while (length(queue) > 0L) {
      curr <- queue[1L]
      queue <- queue[-1L]
      nbrs <- which(adj[curr, ] & !visited)
      if (length(nbrs) > 0L) {
        visited[nbrs] <- TRUE
        queue <- c(queue, nbrs)
      }
    }
  }
  comps
}

.calc_skewness <- function(v) {
  v <- v[!is.na(v)]
  n <- length(v)
  if (n < 3L) return(NA_real_)
  s <- stats::sd(v)
  if (is.na(s) || s == 0) return(NA_real_)
  m <- mean(v)
  (n / ((n - 1) * (n - 2))) * sum(((v - m) / s)^3)
}

.calc_kurtosis <- function(v) {
  v <- v[!is.na(v)]
  n <- length(v)
  if (n < 4L) return(NA_real_)
  s <- stats::sd(v)
  if (is.na(s) || s == 0) return(NA_real_)
  m <- mean(v)
  term1 <- (n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3)) * sum(((v - m) / s)^4)
  term2 <- (3 * (n - 1)^2) / ((n - 2) * (n - 3))
  term1 - term2
}