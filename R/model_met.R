#' Fit Multi-Environment Augmented RCBD Analysis (MET)
#'
#' Analyzes multi-environment (multi-location or multi-season) augmented RCBD
#' trials across one or more traits. Supports a weighted two-stage workflow
#' (Stage 1 within-environment adjusted means and inverse-variance weights;
#' Stage 2 combined weighted ANOVA, across-environment BLUEs/BLUPs, variance
#' components, and generalized heritability) as well as a single-stage plot-level
#' mixed model via `'lme4'`. Also performs Bartlett's test for homogeneity of
#' error variances across environments.
#'
#' @param x An `"aug_data"` object from [as_aug_data()] or [read_aug()], or a
#'   raw `data.frame` containing at least two environments.
#' @param traits Optional character vector of traits to analyze. Defaults to all
#'   traits in `x`.
#' @param method Modeling framework: `"two_stage"` (default, inverse-variance
#'   weighted two-stage analysis) or `"single_stage"` (plot-level mixed model
#'   requiring `'lme4'`).
#' @param stage2_engine Engine for Stage-2 random-effect BLUPs and variance
#'   components when `method = "two_stage"`: `"auto"` (uses `'lme4'` REML if
#'   installed, otherwise weighted Method of Moments `"wls"`), `"wls"`, or
#'   `"lme4"`.
#' @param alpha Significance level for Bartlett's test and single-environment
#'   CDs (default `0.05`).
#' @param k Selection intensity differential passed to Stage-1 GVA (default
#'   `2.063`).
#' @param gva_source Test MS source passed to Stage-1 GVA (`"adjusted"` or
#'   `"unadjusted"`).
#'
#' @return An S3 object of class `"aug_met"` containing per-trait `$results`, a
#'   multi-trait `$overview` summary table, `$envs`, `$traits`, and `$meta`.
#' @export
#'
#' @examples
#' set.seed(42)
#' mk_env <- function(ev, shift) {
#'   data.frame(
#'     Env = ev,
#'     Block = rep(1:3, each = 4),
#'     Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'     Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22) + shift + stats::rnorm(12, 0, 0.4)
#'   )
#' }
#' df_met <- rbind(mk_env("E1", 0), mk_env("E2", 3), mk_env("E3", -1.5))
#' fit <- fit_aug_met(df_met, stage2_engine = "wls")
#' fit
#' summary(fit)
fit_aug_met <- function(x,
                        traits = NULL,
                        method = c("two_stage", "single_stage"),
                        stage2_engine = c("auto", "wls", "lme4"),
                        alpha = 0.05,
                        k = 2.063,
                        gva_source = c("adjusted", "unadjusted")) {
  method <- match.arg(method)
  stage2_engine <- match.arg(stage2_engine)
  gva_source <- match.arg(gva_source)

  if (is.data.frame(x)) {
    x <- as_aug_data(x)
  }
  if (!inherits(x, "aug_data")) {
    cli::cli_abort("{.arg x} must be an {.cls aug_data} object or a data.frame.")
  }

  envs <- x$meta$envs
  if (length(envs) < 2L) {
    cli::cli_abort(
      "MET analysis requires at least 2 environments (found {length(envs)}). Use {.fn fit_aug_single} instead."
    )
  }

  if (method == "single_stage") {
    rlang::check_installed("lme4", reason = "for single-stage mixed-model MET analysis.")
  }
  if (method == "two_stage" && stage2_engine == "lme4") {
    rlang::check_installed("lme4", reason = "for Stage-2 REML mixed modeling.")
  }

  trait_vec <- if (is.null(traits)) x$meta$traits else traits
  missing_tr <- setdiff(trait_vec, x$meta$traits)
  if (length(missing_tr) > 0L) {
    cli::cli_abort("Trait(s) not found in dataset: {.val {missing_tr}}.")
  }

  res_list <- stats::setNames(vector("list", length(trait_vec)), trait_vec)
  overview_rows <- list()

  for (tr in trait_vec) {
    tr_res <- .fit_one_met_trait(
      df = x$data,
      envs = envs,
      trait = tr,
      method = method,
      stage2_engine = stage2_engine,
      alpha = alpha,
      k = k,
      gva_source = gva_source
    )
    res_list[[tr]] <- tr_res

    overview_rows[[length(overview_rows) + 1L]] <- data.frame(
      trait = tr,
      method = tr_res$method_used,
      n_env = length(tr_res$envs_used),
      n_geno = nrow(tr_res$means),
      mse_ratio = round(tr_res$heterogeneity$mse_ratio, 2),
      bartlett_p = signif(tr_res$heterogeneity$p_value, 3),
      h2_gen_pct = round(100 * tr_res$heritability$h2_generalized, 2),
      h2_type = tr_res$heritability$type,
      stringsAsFactors = FALSE
    )
  }

  structure(
    list(
      envs = envs,
      traits = trait_vec,
      overview = do.call(rbind, overview_rows),
      results = res_list,
      meta = list(
        method = method,
        stage2_engine = stage2_engine,
        alpha = alpha,
        k = k,
        gva_source = gva_source,
        checks = x$meta$checks
      )
    ),
    class = "aug_met"
  )
}

#' Extract Adjusted Means, BLUEs, or BLUPs as a Clean Table
#'
#' Extracts genotype means from either a single-environment [fit_aug_single()]
#' object or a multi-environment [fit_aug_met()] object. Setting `wide = TRUE`
#' returns a genotype-by-trait matrix ready for downstream QTL mapping, GWAS,
#' PCA, clustering, or GGE biplots.
#'
#' @param fit An `"aug_single"` or `"aug_met"` object.
#' @param what Statistic to extract: `"blue"` (default; returns `adj_mean` for
#'   single-environment fits and across-environment `blue` for MET fits),
#'   `"blup"` (MET fits only), or `"env_blue"` (per-environment Stage-1 BLUEs
#'   from MET fits).
#' @param wide Logical; if `TRUE`, reshapes into one row per genotype with one
#'   column per trait. Ignored when `what = "env_blue"`.
#'
#' @return A `data.frame` of extracted means.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Block = rep(1:3, each = 4),
#'   Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'   Y1 = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22),
#'   Y2 = c(40, 44, 41, 49, 43, 47, 42, 51, 45, 50, 46, 53)
#' )
#' fit <- fit_aug_single(df)
#' get_means(fit, wide = TRUE)
get_means <- function(fit, what = c("blue", "blup", "env_blue"), wide = FALSE) {
  what <- match.arg(what)

  if (inherits(fit, "aug_single")) {
    if (what != "blue") {
      cli::cli_abort("{.arg what} = {.val {what}} is only available for {.cls aug_met} objects.")
    }
    long_list <- lapply(fit$traits, function(tr) {
      m <- fit$results[[tr]]$means[, c("trt", "type", "raw_mean", "adj_mean", "rank"), drop = FALSE]
      m$trait <- tr
      m
    })
    long_df <- do.call(rbind, long_list)
    rownames(long_df) <- NULL
    if (!isTRUE(wide)) return(long_df)
    return(.to_wide_means(long_df, val_col = "adj_mean"))
  }

  if (inherits(fit, "aug_met")) {
    if (what == "env_blue") {
      env_list <- lapply(fit$traits, function(tr) {
        m <- fit$results[[tr]]$env_means
        m$trait <- tr
        m
      })
      out <- do.call(rbind, env_list)
      rownames(out) <- NULL
      return(out)
    }
    val_col <- if (what == "blue") "blue" else "blup"
    long_list <- lapply(fit$traits, function(tr) {
      m <- fit$results[[tr]]$means
      m$trait <- tr
      m
    })
    long_df <- do.call(rbind, long_list)
    rownames(long_df) <- NULL
    if (!isTRUE(wide)) return(long_df)
    return(.to_wide_means(long_df, val_col = val_col))
  }

  cli::cli_abort("{.arg fit} must be an {.cls aug_single} or {.cls aug_met} object.")
}

#' @export
print.aug_met <- function(x, ...) {
  cli::cli_h3("Multi-Environment Augmented RCBD ({length(x$envs)} environments)")
  cli::cli_ul(c(
    "Environments: {paste(x$envs, collapse = ', ')}",
    "Traits analyzed: {length(x$traits)} | Method: {x$meta$method}"
  ))
  cat("\n")
  print(x$overview, row.names = FALSE)
  cli::cli_text("")
  cli::cli_text("Use {.code summary(fit)} for GxE ANOVA, variance components, and ranked BLUEs/BLUPs.")
  invisible(x)
}

#' Summarize a Multi-Environment Augmented RCBD Fit
#'
#' Prints per-environment residual diagnostics (including Bartlett's test for
#' error variance heterogeneity), combined GxE ANOVA, variance components,
#' generalized heritability, and top-ranked genotype BLUEs and BLUPs.
#'
#' @param object An `"aug_met"` object from [fit_aug_met()].
#' @param trait Optional character vector restricting output to specific traits.
#' @param top_n Integer number of top-ranked entries to display per trait
#'   (default `10`).
#' @param ... Unused; included for S3 consistency.
#'
#' @return Invisibly returns `object`.
#' @export
summary.aug_met <- function(object, trait = NULL, top_n = 10L, ...) {
  show_traits <- if (is.null(trait)) object$traits else intersect(trait, object$traits)
  if (length(show_traits) == 0L) {
    cli::cli_abort("Requested trait(s) not found in {.arg object}.")
  }

  for (tr in show_traits) {
    r <- object$results[[tr]]
    cli::cli_h2("Trait: {tr} (MET: {r$method_used})")

    cli::cli_h3("1. Within-Environment Summary & Error Variance Audit")
    print(r$env_summary, row.names = FALSE)
    h <- r$heterogeneity
    if (isTRUE(h$heterogeneous)) {
      cli::cli_alert_warning(
        "Heterogeneous error variances detected (max/min MSE = {round(h$mse_ratio, 2)}, Bartlett p = {signif(h$p_value, 3)}); inverse-variance weighted two-stage estimates are preferred."
      )
    } else if (!is.na(h$p_value)) {
      cli::cli_alert_success(
        "Error variances appear homogeneous (max/min MSE = {round(h$mse_ratio, 2)}, Bartlett p = {signif(h$p_value, 3)})."
      )
    }

    if (!is.null(r$anova_combined)) {
      cli::cli_h3("2. Combined Weighted GxE ANOVA (Stage 2)")
      print(r$anova_combined, row.names = FALSE)
    }

    cli::cli_h3("3. Variance Components & Generalized Heritability")
    print(r$var_components, row.names = FALSE)
    cli::cli_bullets(c(
      "*" = sprintf(
        "Generalized H2 (%s): %.2f%%",
        r$heritability$type,
        100 * r$heritability$h2_generalized
      )
    ))

    cli::cli_h3("4. Top {min(top_n, nrow(r$means))} Genotypes (of {nrow(r$means)})")
    print(utils::head(r$means, top_n), row.names = FALSE)
  }
  invisible(object)
}

# ---- Internal MET trait engine ----------------------------------------------

.named_tapply <- function(x, idx, fun, cast = identity) {
  res <- tapply(x, idx, fun)
  stats::setNames(cast(res), names(res))
}

.fit_one_met_trait <- function(df, envs, trait, method, stage2_engine, alpha, k, gva_source) {
  # Stage 1 across every environment
  stage1_fits <- list()
  env_means_list <- list()
  env_sum_rows <- list()

  for (ev in envs) {
    env_df <- df[df$env == ev, , drop = FALSE]
    s1_fit <- .fit_one_trait(env_df, trait, alpha = alpha, k = k, gva_source = gva_source)
    s1_blues <- .calc_stage1_blues(env_df, trait)

    res_row <- s1_fit$anova_trt_adj[s1_fit$anova_trt_adj$source == "Residuals", ]
    stage1_fits[[ev]] <- s1_fit

    s1_blues$env <- ev
    env_means_list[[ev]] <- s1_blues[, c("env", "trt", "type", "n", "adj_mean", "se_blue", "var_blue", "weight")]

    env_sum_rows[[ev]] <- data.frame(
      env = ev,
      method = s1_fit$method,
      n = s1_fit$descriptives$n,
      mean = round(s1_fit$descriptives$mean, 3),
      mse = res_row$mean_sq,
      df_err = res_row$df,
      cv_pct = round(s1_fit$descriptives$cv_pct, 2),
      h2_bs_pct = round(s1_fit$gva$h2_bs_pct, 2),
      stringsAsFactors = FALSE
    )
  }

  env_means <- do.call(rbind, env_means_list)
  rownames(env_means) <- NULL
  env_summary <- do.call(rbind, env_sum_rows)
  rownames(env_summary) <- NULL

  # Cross-environment connectivity check via shared genotypes
  env_trt_mat <- table(env_means$env, env_means$trt) > 0L
  if (.count_components(env_trt_mat) > 1L) {
    cli::cli_abort(
      "Environments for trait {.val {trait}} are disconnected (no shared checks or entries across environment groups)."
    )
  }

  # Bartlett's test for homogeneity of Stage-1 error variances
  hetero <- .bartlett_mse(env_summary$mse, env_summary$df_err, alpha = alpha)

  if (method == "single_stage") {
    return(.fit_single_stage_lme4(
      df = df,
      trait = trait,
      envs = envs,
      stage1_fits = stage1_fits,
      env_means = env_means,
      env_summary = env_summary,
      hetero = hetero
    ))
  }

  # ---- Stage 2 Weighted Combined Analysis ----
  s2_df <- env_means
  s2_df$env <- factor(s2_df$env, levels = envs)
  s2_df$trt <- factor(s2_df$trt)

  # Normalize weights to mean 1 so Sum Sq / Mean Sq stay in trait units
  w_mean <- mean(s2_df$weight)
  w_vec <- s2_df$weight / w_mean
  s2_df$w_norm <- w_vec

  fit_s2 <- stats::lm(adj_mean ~ env + trt, data = s2_df, weights = w_vec)
  a_s2 <- stats::anova(fit_s2)

  df_env <- as.integer(a_s2["env", "Df"])
  ss_env <- a_s2["env", "Sum Sq"]
  ms_env <- a_s2["env", "Mean Sq"]

  df_trt <- as.integer(a_s2["trt", "Df"])
  ss_trt <- a_s2["trt", "Sum Sq"]
  ms_trt <- a_s2["trt", "Mean Sq"]

  df_ge <- as.integer(a_s2["Residuals", "Df"])
  ss_ge <- a_s2["Residuals", "Sum Sq"]
  ms_ge <- if (df_ge > 0L) a_s2["Residuals", "Mean Sq"] else NA_real_

  # Test GxE against pooled Stage-1 error using exact unnormalized inverse-variance Q_ge
  df_err_pooled <- sum(env_summary$df_err)
  q_ge <- sum(s2_df$weight * stats::residuals(fit_s2)^2)
  f_ge <- if (df_ge > 0L) q_ge / df_ge else NA_real_
  p_ge <- if (!is.na(f_ge) && df_err_pooled > 0L) {
    stats::pf(f_ge, df_ge, df_err_pooled, lower.tail = FALSE)
  } else {
    NA_real_
  }

  f_env <- if (df_ge > 0L && !is.na(ms_ge) && ms_ge > 0) ms_env / ms_ge else NA_real_
  p_env <- if (!is.na(f_env)) stats::pf(f_env, df_env, df_ge, lower.tail = FALSE) else NA_real_
  f_trt <- if (df_ge > 0L && !is.na(ms_ge) && ms_ge > 0) ms_trt / ms_ge else NA_real_
  p_trt <- if (!is.na(f_trt)) stats::pf(f_trt, df_trt, df_ge, lower.tail = FALSE) else NA_real_

  anova_combined <- data.frame(
    source = c("Environment", "Genotype (adj. for Env)", "GxE (Stage-2 Residual)"),
    df = c(df_env, df_trt, df_ge),
    sum_sq = c(ss_env, ss_trt, ss_ge),
    mean_sq = c(ms_env, ms_trt, ms_ge),
    f_value = c(f_env, f_trt, f_ge),
    p_value = c(p_env, p_trt, p_ge),
    stringsAsFactors = FALSE
  )

  # Across-environment marginal BLUEs + SEs from weighted fixed model
  e_lvls <- levels(s2_df$env)
  t_lvls <- levels(s2_df$trt)
  blue_res <- .marginal_means_lm(fit_s2, factor_var = "trt", over_var = "env", levels_f = t_lvls, levels_o = e_lvls)

  n_env_vec <- .named_tapply(s2_df$env, s2_df$trt, function(z) length(unique(z)), as.integer)
  chk_any <- .named_tapply(s2_df$type == "Check", s2_df$trt, any, as.logical)
  type_vec <- stats::setNames(ifelse(chk_any, "Check", "Test"), names(chk_any))

  # Stage-2 Random Effects (BLUPs, Variance Components, Generalized H2)
  use_lme4 <- (stage2_engine == "lme4") ||
    (stage2_engine == "auto" && requireNamespace("lme4", quietly = TRUE))

  re_res <- NULL
  method_used <- "two_stage_wls"

  if (use_lme4 && df_ge > 0L) {
    re_res <- tryCatch(
      .stage2_lme4(s2_df, e_lvls, t_lvls),
      error = function(e) NULL
    )
    if (!is.null(re_res)) {
      method_used <- "two_stage_lme4"
    }
  }

  if (is.null(re_res)) {
    re_res <- .stage2_wls_eb(
      t_lvls = t_lvls,
      blues = blue_res$mean,
      n_env_vec = n_env_vec[t_lvls],
      ms_trt = ms_trt,
      ms_ge = ms_ge
    )
    method_used <- "two_stage_wls"
  }

  means_df <- data.frame(
    trt = t_lvls,
    type = as.character(type_vec[t_lvls]),
    n_env = as.integer(n_env_vec[t_lvls]),
    blue = as.numeric(blue_res$mean[t_lvls]),
    se_blue = as.numeric(blue_res$se[t_lvls]),
    blup = as.numeric(re_res$blup[t_lvls]),
    stringsAsFactors = FALSE
  )
  means_df <- means_df[order(means_df$blup, decreasing = TRUE), , drop = FALSE]
  means_df$rank <- seq_len(nrow(means_df))
  rownames(means_df) <- NULL

  list(
    trait = trait,
    method_used = method_used,
    envs_used = envs,
    stage1 = stage1_fits,
    env_summary = env_summary,
    env_means = env_means,
    heterogeneity = hetero,
    anova_combined = anova_combined,
    var_components = re_res$var_components,
    heritability = re_res$heritability,
    means = means_df
  )
}

# Exact Stage-1 BLUEs and prediction variances via contrast matrix L V L'
.calc_stage1_blues <- function(env_df, trait) {
  sub <- env_df[!is.na(env_df[[trait]]), c("block", "trt", "is_check", trait), drop = FALSE]
  names(sub)[4L] <- "y"
  sub$block <- droplevels(sub$block)
  sub$trt <- droplevels(sub$trt)

  fit_ta <- stats::lm(y ~ block + trt, data = sub)
  b_lvls <- levels(sub$block)
  t_lvls <- levels(sub$trt)
  mm <- .marginal_means_lm(fit_ta, factor_var = "trt", over_var = "block", levels_f = t_lvls, levels_o = b_lvls)

  n_vec <- .named_tapply(sub$y, sub$trt, length, as.integer)
  chk_flag <- .named_tapply(sub$is_check, sub$trt, any, as.logical)
  var_blue <- pmax(mm$se^2, .Machine$double.eps)

  data.frame(
    trt = t_lvls,
    type = ifelse(chk_flag[t_lvls], "Check", "Test"),
    n = as.integer(n_vec[t_lvls]),
    adj_mean = as.numeric(mm$mean[t_lvls]),
    se_blue = as.numeric(mm$se[t_lvls]),
    var_blue = as.numeric(var_blue[t_lvls]),
    weight = as.numeric(1 / var_blue[t_lvls]),
    stringsAsFactors = FALSE
  )
}

.marginal_means_lm <- function(fit, factor_var, over_var, levels_f, levels_o) {
  grid_args <- list()
  grid_args[[over_var]] <- factor(levels_o, levels = levels_o)
  grid_args[[factor_var]] <- factor(levels_f, levels = levels_f)
  grid <- do.call(expand.grid, grid_args)

  coefs <- stats::coef(fit)
  ok <- !is.na(coefs)
  X <- stats::model.matrix(stats::delete.response(stats::terms(fit)), data = grid)
  X <- X[, ok, drop = FALSE]
  beta <- coefs[ok]

  V <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  has_v <- !is.null(V) && all(is.finite(V)) && fit$df.residual > 0L

  m_vec <- stats::setNames(numeric(length(levels_f)), levels_f)
  se_vec <- stats::setNames(rep(NA_real_, length(levels_f)), levels_f)

  for (lv in levels_f) {
    idx <- which(grid[[factor_var]] == lv)
    l_vec <- colMeans(X[idx, , drop = FALSE])
    m_vec[lv] <- sum(l_vec * beta)
    if (has_v) {
      v_val <- as.numeric(crossprod(l_vec, V %*% l_vec))
      se_vec[lv] <- sqrt(max(0, v_val))
    }
  }
  list(mean = m_vec, se = se_vec)
}

.bartlett_mse <- function(mse_vec, df_vec, alpha = 0.05) {
  valid <- is.finite(mse_vec) & mse_vec > 0 & is.finite(df_vec) & df_vec > 0
  mse_v <- mse_vec[valid]
  df_v <- df_vec[valid]

  if (length(mse_v) < 2L) {
    return(list(
      statistic = NA_real_,
      df = NA_integer_,
      p_value = NA_real_,
      mse_ratio = NA_real_,
      heterogeneous = NA
    ))
  }

  k_e <- length(mse_v)
  df_tot <- sum(df_v)
  sp2 <- sum(df_v * mse_v) / df_tot
  num <- df_tot * log(sp2) - sum(df_v * log(mse_v))
  corr <- 1 + (sum(1 / df_v) - 1 / df_tot) / (3 * (k_e - 1))
  stat <- max(0, num / corr)
  pval <- stats::pchisq(stat, df = k_e - 1L, lower.tail = FALSE)
  ratio <- max(mse_v) / min(mse_v)

  list(
    statistic = stat,
    df = as.integer(k_e - 1L),
    p_value = pval,
    mse_ratio = ratio,
    heterogeneous = (pval < alpha) || (ratio > 3)
  )
}

.stage2_lme4 <- function(s2_df, e_lvls, t_lvls) {
  w_vec <- s2_df$w_norm
  m_re <- suppressMessages(suppressWarnings(
    lme4::lmer(adj_mean ~ env + (1 | trt), data = s2_df, weights = w_vec, REML = TRUE)
  ))

  vc <- as.data.frame(lme4::VarCorr(m_re))
  var_g <- vc$vcov[vc$grp == "trt"][1L]
  var_res <- vc$vcov[vc$grp == "Residual"][1L]

  # Marginal fixed mean averaged over environments
  fe <- lme4::fixef(m_re)
  env_grid <- data.frame(env = factor(e_lvls, levels = e_lvls))
  X_env <- stats::model.matrix(~ env, data = env_grid)
  mu_env <- mean(as.numeric(X_env %*% fe))

  re_obj <- lme4::ranef(m_re, condVar = TRUE)$trt
  re_vals <- stats::setNames(re_obj[, 1L], rownames(re_obj))
  post_var <- as.numeric(attr(re_obj, "postVar"))
  mean_pev <- mean(post_var, na.rm = TRUE)

  h2_cullis <- if (!is.na(var_g) && var_g > 0) {
    max(0, min(1, 1 - mean_pev / var_g))
  } else {
    0
  }

  blup_vec <- stats::setNames(mu_env + re_vals[t_lvls], t_lvls)

  var_df <- data.frame(
    component = c("Genotype (G)", "GxE + Stage-1 Error (Residual)"),
    variance = c(var_g, var_res),
    pct_total = round(100 * c(var_g, var_res) / max(var_g + var_res, .Machine$double.eps), 2),
    stringsAsFactors = FALSE
  )

  list(
    blup = blup_vec,
    var_components = var_df,
    heritability = list(
      h2_generalized = h2_cullis,
      type = "Cullis (REML)",
      mean_pev = mean_pev
    )
  )
}

.stage2_wls_eb <- function(t_lvls, blues, n_env_vec, ms_trt, ms_ge) {
  n_tot <- sum(n_env_vec, na.rm = TRUE)
  g <- length(t_lvls)
  n0 <- if (g > 1L && !is.na(n_tot) && n_tot > 0) {
    (n_tot - sum(n_env_vec^2, na.rm = TRUE) / n_tot) / (g - 1)
  } else {
    mean(n_env_vec, na.rm = TRUE)
  }

  var_res <- if (!is.na(ms_ge) && ms_ge > 0) ms_ge else NA_real_
  var_g <- if (!is.na(ms_trt) && !is.na(var_res) && !is.na(n0) && n0 > 0) {
    max(0, (ms_trt - var_res) / n0)
  } else {
    0
  }

  mu_hat <- mean(blues, na.rm = TRUE)
  if (!is.na(var_res) && !is.na(var_g) && var_g > 0) {
    shrink <- var_g / (var_g + var_res / n_env_vec)
    blup_vec <- mu_hat + shrink * (blues - mu_hat)
    h2_entry <- var_g / (var_g + var_res / n0)
  } else {
    blup_vec <- stats::setNames(rep(mu_hat, length(t_lvls)), t_lvls)
    h2_entry <- 0
  }

  var_df <- data.frame(
    component = c("Genotype (G)", "GxE + Stage-1 Error (Residual)"),
    variance = c(var_g, var_res),
    pct_total = if (!is.na(var_res) && (var_g + var_res) > 0) {
      round(100 * c(var_g, var_res) / (var_g + var_res), 2)
    } else {
      c(NA_real_, NA_real_)
    },
    stringsAsFactors = FALSE
  )

  list(
    blup = stats::setNames(as.numeric(blup_vec), t_lvls),
    var_components = var_df,
    heritability = list(
      h2_generalized = h2_entry,
      type = "Entry-mean (WLS MoM)",
      mean_pev = NA_real_
    )
  )
}

.fit_single_stage_lme4 <- function(df, trait, envs, stage1_fits, env_means, env_summary, hetero) {
  sub <- df[!is.na(df[[trait]]), c("env", "block", "trt", "is_check", trait), drop = FALSE]
  names(sub)[5L] <- "y"
  sub$env <- factor(as.character(sub$env), levels = envs)
  sub$block <- droplevels(sub$block)
  sub$trt <- droplevels(sub$trt)
  sub$env_blk <- factor(paste(sub$env, sub$block, sep = "::"))
  sub$trt_env <- factor(paste(sub$trt, sub$env, sep = "::"))

  # Random-genotype plot-level mixed model
  has_ge_rep <- any(table(sub$trt, sub$env) > 1L) || sum(rowSums(table(sub$trt, sub$env) > 0L) > 1L) >= 2L
  if (has_ge_rep && length(unique(sub$trt_env)) < nrow(sub)) {
    m_re <- suppressMessages(suppressWarnings(
      lme4::lmer(y ~ env + (1 | env_blk) + (1 | trt) + (1 | trt_env), data = sub, REML = TRUE)
    ))
  } else {
    m_re <- suppressMessages(suppressWarnings(
      lme4::lmer(y ~ env + (1 | env_blk) + (1 | trt), data = sub, REML = TRUE)
    ))
  }

  vc <- as.data.frame(lme4::VarCorr(m_re))
  get_v <- function(nm) {
    hit <- vc$vcov[vc$grp == nm]
    if (length(hit) > 0L) hit[1L] else 0
  }
  var_g <- get_v("trt")
  var_ge <- get_v("trt_env")
  var_blk <- get_v("env_blk")
  var_e <- get_v("Residual")
  v_tot <- max(var_g + var_ge + var_blk + var_e, .Machine$double.eps)

  var_df <- data.frame(
    component = c("Genotype (G)", "GxE Interaction", "Block(Env)", "Residual"),
    variance = c(var_g, var_ge, var_blk, var_e),
    pct_total = round(100 * c(var_g, var_ge, var_blk, var_e) / v_tot, 2),
    stringsAsFactors = FALSE
  )

  # Marginal fixed mean + BLUPs + Cullis H2
  fe <- lme4::fixef(m_re)
  env_grid <- data.frame(env = factor(envs, levels = envs))
  mu_env <- mean(as.numeric(stats::model.matrix(~ env, data = env_grid) %*% fe))

  re_obj <- lme4::ranef(m_re, condVar = TRUE)$trt
  re_vals <- stats::setNames(re_obj[, 1L], rownames(re_obj))
  mean_pev <- mean(as.numeric(attr(re_obj, "postVar")), na.rm = TRUE)
  h2_cullis <- if (var_g > 0) max(0, min(1, 1 - mean_pev / var_g)) else 0

  # Companion fixed-genotype BLUEs (env_blk absorbs env without rank deficiency)
  t_lvls <- levels(sub$trt)
  fit_fe <- stats::lm(y ~ env_blk + trt, data = sub)
  b_lvls <- levels(sub$env_blk)
  mm_fe <- .marginal_means_lm(fit_fe, factor_var = "trt", over_var = "env_blk", levels_f = t_lvls, levels_o = b_lvls)

  n_env_vec <- .named_tapply(sub$env, sub$trt, function(z) length(unique(z)), as.integer)
  chk_any <- .named_tapply(sub$is_check, sub$trt, any, as.logical)
  type_vec <- stats::setNames(ifelse(chk_any, "Check", "Test"), names(chk_any))

  means_df <- data.frame(
    trt = t_lvls,
    type = as.character(type_vec[t_lvls]),
    n_env = as.integer(n_env_vec[t_lvls]),
    blue = as.numeric(mm_fe$mean[t_lvls]),
    se_blue = as.numeric(mm_fe$se[t_lvls]),
    blup = as.numeric(mu_env + re_vals[t_lvls]),
    stringsAsFactors = FALSE
  )
  means_df <- means_df[order(means_df$blup, decreasing = TRUE), , drop = FALSE]
  means_df$rank <- seq_len(nrow(means_df))
  rownames(means_df) <- NULL

  list(
    trait = trait,
    method_used = "single_stage_lme4",
    envs_used = envs,
    stage1 = stage1_fits,
    env_summary = env_summary,
    env_means = env_means,
    heterogeneity = hetero,
    anova_combined = NULL,
    var_components = var_df,
    heritability = list(
      h2_generalized = h2_cullis,
      type = "Cullis (Single-Stage REML)",
      mean_pev = mean_pev
    ),
    means = means_df
  )
}

.to_wide_means <- function(long_df, val_col) {
  trts <- unique(long_df$trt)
  types <- stats::setNames(long_df$type[!duplicated(long_df$trt)], trts)
  traits <- unique(long_df$trait)

  out <- data.frame(
    trt = trts,
    type = as.character(types[trts]),
    stringsAsFactors = FALSE
  )
  for (tr in traits) {
    sub <- long_df[long_df$trait == tr, , drop = FALSE]
    m <- stats::setNames(sub[[val_col]], sub$trt)
    out[[tr]] <- as.numeric(m[trts])
  }
  rownames(out) <- NULL
  out
}
