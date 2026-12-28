#' Fit Single-Environment Augmented RCBD Analysis (Federer 1956)
#'
#' Performs single-environment augmented randomized complete block design
#' analysis across one or more traits. Computes both Treatment-Adjusted and
#' Block-Adjusted ANOVA tables, adjusted genotype means (exact Federer 1956
#' block adjustments when checks are complete, automatically generalizing to
#' connected OLS BLUEs when check plots are missing), 4-way standard errors of
#' difference (SED) and critical differences (CD), descriptive statistics, and
#' genetic variability parameters (PV, GV, EV, GCV, PCV, ECV, broad-sense
#' heritability, GA, and GAM).
#'
#' @param x An `"aug_data"` object from [as_aug_data()] or [read_aug()], or a
#'   raw `data.frame`.
#' @param traits Optional character vector of trait names to analyze. Defaults
#'   to all traits in `x`.
#' @param env Optional character scalar selecting a single environment when `x`
#'   contains multiple environments.
#' @param alpha Significance level for critical differences (default `0.05`).
#' @param k Selection intensity differential for Genetic Advance (default
#'   `2.063`, corresponding to 5% selection intensity).
#' @param gva_source Which test mean square to use for genetic variability
#'   analysis: `"adjusted"` (default, test MS eliminating block effects) or
#'   `"unadjusted"` (legacy unadjusted test MS from Block-Adjusted ANOVA).
#'
#' @return An S3 object of class `"aug_single"` containing per-trait `$results`,
#'   a multi-trait `$overview` table, `$env`, and `$meta`.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Block = rep(1:3, each = 4),
#'   Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'   Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
#' )
#' fit <- fit_aug_single(df)
#' fit
#' summary(fit)
fit_aug_single <- function(x,
                           traits = NULL,
                           env = NULL,
                           alpha = 0.05,
                           k = 2.063,
                           gva_source = c("adjusted", "unadjusted")) {
  gva_source <- match.arg(gva_source)
  if (is.data.frame(x)) {
    x <- as_aug_data(x)
  }
  if (!inherits(x, "aug_data")) {
    cli::cli_abort("{.arg x} must be an {.cls aug_data} object or a data.frame.")
  }

  envs <- x$meta$envs
  if (is.null(env)) {
    if (length(envs) > 1L) {
      cli::cli_abort(
        "Dataset contains {length(envs)} environments ({paste(envs, collapse = ', ')}). Supply {.arg env} to analyze a single environment."
      )
    }
    env_sel <- envs[1L]
  } else {
    if (!env %in% envs) {
      cli::cli_abort("Environment {.val {env}} not found. Available: {.val {envs}}.")
    }
    env_sel <- env
  }

  trait_vec <- if (is.null(traits)) x$meta$traits else traits
  missing_tr <- setdiff(trait_vec, x$meta$traits)
  if (length(missing_tr) > 0L) {
    cli::cli_abort("Trait(s) not found in dataset: {.val {missing_tr}}.")
  }

  env_df <- x$data[x$data$env == env_sel, , drop = FALSE]
  res_list <- stats::setNames(vector("list", length(trait_vec)), trait_vec)
  overview_rows <- list()

  for (tr in trait_vec) {
    tr_res <- .fit_one_trait(env_df, tr, alpha = alpha, k = k, gva_source = gva_source)
    res_list[[tr]] <- tr_res

    overview_rows[[length(overview_rows) + 1L]] <- data.frame(
      trait = tr,
      method = tr_res$method,
      n = tr_res$descriptives$n,
      mean = round(tr_res$descriptives$mean, 3),
      cv_pct = round(tr_res$descriptives$cv_pct, 2),
      trt_adj_p = signif(tr_res$anova_trt_adj$p_value[2L], 3),
      blk_adj_p = signif(tr_res$anova_blk_adj$p_value[5L], 3),
      h2_bs_pct = round(tr_res$gva$h2_bs_pct, 2),
      gam_pct = round(tr_res$gva$gam_pct, 2),
      stringsAsFactors = FALSE
    )
  }

  structure(
    list(
      env = env_sel,
      traits = trait_vec,
      overview = do.call(rbind, overview_rows),
      results = res_list,
      meta = list(
        alpha = alpha,
        k = k,
        gva_source = gva_source,
        checks = x$meta$checks
      )
    ),
    class = "aug_single"
  )
}

#' @export
print.aug_single <- function(x, ...) {
  cli::cli_h3("Single-Environment Augmented RCBD ({x$env})")
  cli::cli_ul(c(
    "Traits analyzed: {length(x$traits)} | alpha = {x$meta$alpha} | k = {x$meta$k} | GVA MS = {x$meta$gva_source}"
  ))
  cat("\n")
  print(x$overview, row.names = FALSE)
  cli::cli_text("")
  cli::cli_text("Use {.code summary(fit)} for full ANOVA, SED/CD, GVA, and adjusted means.")
  invisible(x)
}

#' Summarize a Single-Environment Augmented RCBD Fit
#'
#' Prints detailed ANOVA tables (Treatment-Adjusted and Block-Adjusted), 4-way
#' SED/CD comparisons, genetic variability parameters, and top adjusted means.
#'
#' @param object An `"aug_single"` object from [fit_aug_single()].
#' @param trait Optional character vector restricting output to specific traits.
#' @param top_n Integer number of top-ranked entries to display in the console
#'   preview (default `10`). Full tables live in `object$results[[trait]]$means`.
#' @param ... Unused; included for S3 consistency.
#'
#' @return Invisibly returns `object`.
#' @export
summary.aug_single <- function(object, trait = NULL, top_n = 10L, ...) {
  show_traits <- if (is.null(trait)) object$traits else intersect(trait, object$traits)
  if (length(show_traits) == 0L) {
    cli::cli_abort("Requested trait(s) not found in {.arg object}.")
  }

  for (tr in show_traits) {
    r <- object$results[[tr]]
    cli::cli_h2("Trait: {tr} ({object$env}, method: {r$method})")

    cli::cli_h3("1. ANOVA (Treatment Adjusted)")
    print(r$anova_trt_adj, row.names = FALSE)

    cli::cli_h3("2. ANOVA (Block Adjusted)")
    print(r$anova_blk_adj, row.names = FALSE)

    cli::cli_h3("3. Critical Differences (alpha = {object$meta$alpha})")
    print(r$sed_cd, row.names = FALSE)

    cli::cli_h3("4. Genetic Variability Parameters")
    g <- r$gva
    g_tbl <- data.frame(
      Metric = c("PV", "GV", "EV", "GCV (%)", "PCV (%)", "ECV (%)", "h2 BS (%)", "GA", "GAM (%)"),
      Value = round(c(g$pv, g$gv, g$ev, g$gcv, g$pcv, g$ecv, g$h2_bs_pct, g$ga, g$gam_pct), 3),
      Category = c(
        "", "", "", g$gcv_cat, g$pcv_cat, "", g$h2_cat, "", g$gam_cat
      ),
      stringsAsFactors = FALSE
    )
    print(g_tbl, row.names = FALSE)
    if (!is.null(g$note)) {
      cli::cli_alert_warning(g$note)
    }

    cli::cli_h3("5. Top {min(top_n, nrow(r$means))} Entries by Adjusted Mean (of {nrow(r$means)})")
    print(utils::head(r$means, top_n), row.names = FALSE)
  }
  invisible(object)
}

# ---- Internal single-trait solver -------------------------------------------

.fit_one_trait <- function(env_df, trait, alpha = 0.05, k = 2.063, gva_source = "adjusted") {
  sub <- env_df[!is.na(env_df[[trait]]), c("block", "trt", "is_check", trait), drop = FALSE]
  names(sub)[4L] <- "y"
  sub$block <- droplevels(sub$block)
  sub$trt <- droplevels(sub$trt)

  chk_sub <- sub[sub$is_check, , drop = FALSE]
  tst_sub <- sub[!sub$is_check, , drop = FALSE]
  chk_sub$trt <- droplevels(chk_sub$trt)
  chk_sub$block <- droplevels(chk_sub$block)
  tst_sub$trt <- droplevels(tst_sub$trt)

  b <- nlevels(sub$block)
  c_n <- nlevels(chk_sub$trt)
  v_n <- nlevels(tst_sub$trt)

  if (b < 2L || c_n < 2L) {
    cli::cli_abort("Trait {.val {trait}} needs at least 2 blocks and 2 observed checks.")
  }

  chk_tbl <- table(chk_sub$trt, sub$block[sub$is_check])
  if (.count_components(t(chk_tbl > 0L)) > 1L) {
    cli::cli_abort(
      "Trait {.val {trait}} has disconnected blocks after removing NAs; cannot adjust blocks."
    )
  }

  complete_checks <- all(chk_tbl == 1L)
  dup_tests <- any(table(tst_sub$trt) > 1L)
  method_used <- if (complete_checks && !dup_tests) "federer_exact" else "ols_connected"

  # Full additive fixed models (two sequential orders)
  fit_ta <- stats::lm(y ~ block + trt, data = sub)
  fit_ba <- stats::lm(y ~ trt + block, data = sub)
  a_ta <- stats::anova(fit_ta)
  a_ba <- stats::anova(fit_ba)

  df_err <- a_ta["Residuals", "Df"]
  ss_err <- a_ta["Residuals", "Sum Sq"]
  ms_err <- a_ta["Residuals", "Mean Sq"]

  if (df_err < 1L || is.na(ms_err)) {
    cli::cli_abort("Trait {.val {trait}} has zero error degrees of freedom.")
  }

  make_row <- function(source, df, ss) {
    ms <- if (df > 0) ss / df else NA_real_
    f_val <- if (!is.na(ms) && ms_err > 0) ms / ms_err else NA_real_
    p_val <- if (!is.na(f_val)) stats::pf(f_val, df, df_err, lower.tail = FALSE) else NA_real_
    data.frame(
      source = source,
      df = as.integer(df),
      sum_sq = ss,
      mean_sq = ms,
      f_value = f_val,
      p_value = p_val,
      stringsAsFactors = FALSE
    )
  }

  # ---- Table 1: ANOVA (Treatment Adjusted) ----
  df_blk_unadj <- a_ta["block", "Df"]
  ss_blk_unadj <- a_ta["block", "Sum Sq"]
  df_trt_adj <- a_ta["trt", "Df"]
  ss_trt_adj <- a_ta["trt", "Sum Sq"]

  a_chk_adj <- stats::anova(stats::lm(y ~ block + trt, data = chk_sub))
  df_chk_adj <- a_chk_adj["trt", "Df"]
  ss_chk_adj <- a_chk_adj["trt", "Sum Sq"]

  df_tvsc_comb <- df_trt_adj - df_chk_adj
  ss_tvsc_comb <- max(0, ss_trt_adj - ss_chk_adj)

  anova_trt_adj <- rbind(
    make_row("Block (ignoring Treatments)", df_blk_unadj, ss_blk_unadj),
    make_row("Treatment (eliminating Blocks)", df_trt_adj, ss_trt_adj),
    make_row("  Check", df_chk_adj, ss_chk_adj),
    make_row("  Test and Test vs. Check", df_tvsc_comb, ss_tvsc_comb),
    data.frame(
      source = "Residuals",
      df = as.integer(df_err),
      sum_sq = ss_err,
      mean_sq = ms_err,
      f_value = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )
  )

  # ---- Table 2: ANOVA (Block Adjusted) ----
  df_trt_unadj <- a_ba["trt", "Df"]
  ss_trt_unadj <- a_ba["trt", "Sum Sq"]
  df_blk_adj <- a_ba["block", "Df"]
  ss_blk_adj <- a_ba["block", "Sum Sq"]

  a_chk_unadj <- stats::anova(stats::lm(y ~ trt, data = chk_sub))
  df_chk_unadj <- a_chk_unadj["trt", "Df"]
  ss_chk_unadj <- a_chk_unadj["trt", "Sum Sq"]

  df_tst_unadj <- v_n - 1L
  ss_tst_unadj <- if (df_tst_unadj > 0L) {
    { m_tst <- stats::lm(y ~ trt, data = tst_sub); sum((stats::fitted(m_tst) - mean(m_tst$model$y))^2) }
  } else {
    0
  }

  df_tvsc <- df_trt_unadj - df_chk_unadj - df_tst_unadj
  ss_tvsc <- max(0, ss_trt_unadj - ss_chk_unadj - ss_tst_unadj)

  anova_blk_adj <- rbind(
    make_row("Treatment (ignoring Blocks)", df_trt_unadj, ss_trt_unadj),
    make_row("  Check", df_chk_unadj, ss_chk_unadj),
    make_row("  Test", df_tst_unadj, ss_tst_unadj),
    make_row("  Test vs. Check", df_tvsc, ss_tvsc),
    make_row("Block (eliminating Treatments)", df_blk_adj, ss_blk_adj),
    data.frame(
      source = "Residuals",
      df = as.integer(df_err),
      sum_sq = ss_err,
      mean_sq = ms_err,
      f_value = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )
  )

  # ---- Adjusted means (exact Federer when checks complete; connected BLUEs otherwise) ----
  b_lvls <- levels(sub$block)
  t_lvls <- levels(sub$trt)
  grid <- expand.grid(
    block = factor(b_lvls, levels = b_lvls),
    trt = factor(t_lvls, levels = t_lvls)
  )
  grid$pred <- stats::predict(fit_ta, newdata = grid)
  adj_vec <- tapply(grid$pred, grid$trt, mean)
  raw_vec <- tapply(sub$y, sub$trt, mean)
  n_vec <- .named_tapply(sub$y, sub$trt, length, as.integer)
  blk_vec <- tapply(as.character(sub$block), sub$trt, function(z) paste(unique(z), collapse = ","))
  chk_flag <- t_lvls %in% as.character(unique(chk_sub$trt))

  means_df <- data.frame(
    trt = t_lvls,
    type = ifelse(chk_flag, "Check", "Test"),
    block = as.character(blk_vec[t_lvls]),
    n = n_vec[t_lvls],
    raw_mean = as.numeric(raw_vec[t_lvls]),
    adj_mean = as.numeric(adj_vec[t_lvls]),
    stringsAsFactors = FALSE
  )
  means_df <- means_df[order(means_df$adj_mean, decreasing = TRUE), , drop = FALSE]
  means_df$rank <- seq_len(nrow(means_df))
  rownames(means_df) <- NULL

  # ---- 4-Way SED & CD ----
  t_crit <- stats::qt(1 - alpha / 2, df = df_err)
  seds <- c(
    sqrt(2 * ms_err / b),
    sqrt(2 * ms_err),
    sqrt(2 * ms_err * (1 + 1 / c_n)),
    sqrt(ms_err * (1 + 1 / b + 1 / c_n - 1 / (b * c_n)))
  )
  sed_cd <- data.frame(
    comparison = c(
      "Two checks",
      "Two test entries (same block)",
      "Two test entries (different blocks)",
      "Test entry vs. check"
    ),
    sed = seds,
    cd = seds * t_crit,
    stringsAsFactors = FALSE
  )

  # ---- Genetic Variability Analysis (GVA) ----
  # Test MS eliminating blocks via reduced model (all tests pooled into one level)
  sub$trt_chk <- factor(ifelse(sub$is_check, as.character(sub$trt), "__AUG_TEST_POOL__"))
  fit_red <- stats::lm(y ~ block + trt_chk, data = sub)
  ss_test_adj <- max(0, sum(stats::residuals(fit_red)^2) - ss_err)
  df_test_adj <- fit_red$df.residual - df_err
  ms_test_adj <- if (df_test_adj > 0L) ss_test_adj / df_test_adj else NA_real_
  ms_test_unadj <- if (df_tst_unadj > 0L) ss_tst_unadj / df_tst_unadj else NA_real_

  ms_test_use <- if (gva_source == "adjusted") ms_test_adj else ms_test_unadj
  grand_mean <- mean(means_df$adj_mean, na.rm = TRUE)

  pv <- ms_test_use
  ev <- ms_err
  gv <- pv - ev
  ecv <- if (!is.na(ev) && ev >= 0 && grand_mean != 0) 100 * sqrt(ev) / abs(grand_mean) else NA_real_
  pcv <- if (!is.na(pv) && pv >= 0 && grand_mean != 0) 100 * sqrt(pv) / abs(grand_mean) else NA_real_

  gva_note <- NULL
  if (is.na(gv) || gv <= 0) {
    gcv <- NA_real_
    h2_bs_pct <- NA_real_
    ga <- NA_real_
    gam_pct <- NA_real_
    gva_note <- "Genotypic variance <= 0 (MS_Test <= MS_Error); GCV, h2_BS, GA, and GAM set to NA."
  } else {
    gcv <- if (grand_mean != 0) 100 * sqrt(gv) / abs(grand_mean) else NA_real_
    h2_prop <- gv / pv
    h2_bs_pct <- 100 * h2_prop
    ga <- k * sqrt(pv) * h2_prop
    gam_pct <- if (grand_mean != 0) 100 * ga / abs(grand_mean) else NA_real_
  }

  gva <- list(
    pv = pv,
    gv = gv,
    ev = ev,
    gcv = gcv,
    gcv_cat = .cat_cv(gcv),
    pcv = pcv,
    pcv_cat = .cat_cv(pcv),
    ecv = ecv,
    h2_bs_pct = h2_bs_pct,
    h2_cat = .cat_h2(h2_bs_pct),
    ga = ga,
    gam_pct = gam_pct,
    gam_cat = .cat_cv(gam_pct),
    note = gva_note
  )

  # ---- Descriptive statistics & residual normality ----
  chk_res <- stats::residuals(fit_ta)[sub$is_check]
  shap_p <- if (length(chk_res) >= 3L && length(chk_res) <= 5000L && stats::sd(chk_res) > 0) {
    stats::shapiro.test(chk_res)$p.value
  } else {
    NA_real_
  }

  descriptives <- list(
    n = nrow(sub),
    n_blocks = b,
    n_checks = c_n,
    n_tests = v_n,
    mean = grand_mean,
    sd = stats::sd(sub$y),
    se = stats::sd(sub$y) / sqrt(nrow(sub)),
    min = min(sub$y),
    max = max(sub$y),
    cv_pct = if (grand_mean != 0) 100 * sqrt(ms_err) / abs(grand_mean) else NA_real_,
    skewness = .calc_skewness(sub$y),
    kurtosis = .calc_kurtosis(sub$y),
    shapiro_resid_p = shap_p
  )

  chk_sub <- sub[sub$is_check, , drop = FALSE]
  chk_lvls <- sort(unique(as.character(chk_sub$trt)))
  check_stats <- do.call(rbind, lapply(chk_lvls, function(ck) {
    vals <- chk_sub$y[as.character(chk_sub$trt) == ck]
    n_ck <- length(vals)
    data.frame(
      check = ck,
      r = as.integer(n_ck),
      mean = mean(vals),
      se = if (n_ck > 1L) stats::sd(vals) / sqrt(n_ck) else NA_real_,
      min = min(vals),
      max = max(vals),
      stringsAsFactors = FALSE
    )
  }))

  list(
    trait = trait,
    method = method_used,
    anova_trt_adj = anova_trt_adj,
    anova_blk_adj = anova_blk_adj,
    means = means_df,
    sed_cd = sed_cd,
    gva = gva,
    descriptives = descriptives,
    check_stats = check_stats
  )
}

.cat_cv <- function(val) {
  if (is.na(val)) return(NA_character_)
  if (val < 10) "Low" else if (val <= 20) "Medium" else "High"
}

.cat_h2 <- function(val) {
  if (is.na(val)) return(NA_character_)
  if (val < 30) "Low" else if (val <= 60) "Medium" else "High"
}
