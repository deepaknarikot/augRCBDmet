#' Auto-Draft Manuscript Materials & Methods and Results Text
#'
#' Generates publication-ready narrative paragraphs describing the experimental
#' design, statistical equations, software versions, heritability, and top-ranked
#' entries directly from a fitted [fit_aug_single()] or [fit_aug_met()] object.
#'
#' @param fit An `"aug_single"` or `"aug_met"` object.
#'
#' @return A character scalar containing formatted Materials & Methods and
#'   Results paragraphs.
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Block = rep(1:3, each = 4),
#'   Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'   Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
#' )
#' fit <- fit_aug_single(df)
#' cat(write_methods(fit))
write_methods <- function(fit) {
  r_ver <- paste0(R.version$major, ".", R.version$minor)
  pkg_ver <- tryCatch(
    as.character(utils::packageVersion("augRCBDmet")),
    error = function(e) "0.0.0.9000"
  )

  if (inherits(fit, "aug_single")) {
    r1 <- fit$results[[1L]]
    d1 <- r1$descriptives
    tr_str <- paste(fit$traits, collapse = ", ")

    methods_txt <- sprintf(
      paste0(
        "Materials & Methods\n",
        "The field trial in environment %s was evaluated in an augmented randomized complete ",
        "block design (Federer, 1956) across %d blocks with %d replicated check entries and ",
        "%d unreplicated test accessions for %d trait(s) (%s). ",
        "Treatment-adjusted and block-adjusted analyses of variance, adjusted genotype means, ",
        "four-way critical differences (alpha = %.2f), and genetic variability parameters ",
        "(GCV, PCV, broad-sense heritability, and genetic advance at k = %.3f using %s test mean squares) ",
        "were computed in R %s using the 'augRCBDmet' package (v%s)."
      ),
      fit$env, d1$n_blocks, d1$n_checks, d1$n_tests,
      length(fit$traits), tr_str, fit$meta$alpha, fit$meta$k,
      fit$meta$gva_source, r_ver, pkg_ver
    )

    res_lines <- vapply(fit$traits, function(tr) {
      rt <- fit$results[[tr]]
      top1 <- rt$means$trt[1L]
      top1_v <- rt$means$adj_mean[1L]
      p_trt <- rt$anova_trt_adj$p_value[2L]
      sig_lbl <- if (!is.na(p_trt) && p_trt < fit$meta$alpha) "significant" else "non-significant"
      sprintf(
        "- %s: mean = %.2f (CV = %.2f%%), treatment effect was %s (p = %s), h2_BS = %.1f%%, GAM = %.1f%%; top entry was %s (adjusted mean = %.2f).",
        tr, rt$descriptives$mean, rt$descriptives$cv_pct, sig_lbl,
        signif(p_trt, 3), rt$gva$h2_bs_pct, rt$gva$gam_pct, top1, top1_v
      )
    }, character(1L))

    return(paste0(methods_txt, "\n\nResults Summary\n", paste(res_lines, collapse = "\n"), "\n"))
  }

  if (inherits(fit, "aug_met")) {
    tr_str <- paste(fit$traits, collapse = ", ")
    env_str <- paste(fit$envs, collapse = ", ")
    n_geno <- nrow(fit$results[[1L]]$means)

    methods_txt <- sprintf(
      paste0(
        "Materials & Methods\n",
        "Multi-environment augmented RCBD trials spanning %d environments (%s) and %d total ",
        "genotypes were analyzed across %d trait(s) (%s) using the %s framework in R %s ",
        "via the 'augRCBDmet' package (v%s). Within-environment Stage-1 adjusted BLUEs and ",
        "exact prediction variances were computed first, error variance homogeneity across ",
        "environments was audited via Bartlett's test (alpha = %.2f), and across-environment ",
        "BLUEs, BLUPs, variance components, and generalized heritability were estimated."
      ),
      length(fit$envs), env_str, n_geno, length(fit$traits), tr_str,
      fit$meta$method, r_ver, pkg_ver, fit$meta$alpha
    )

    res_lines <- vapply(fit$traits, function(tr) {
      rt <- fit$results[[tr]]
      top1 <- rt$means$trt[1L]
      top1_blup <- rt$means$blup[1L]
      h_txt <- if (isTRUE(rt$heterogeneity$heterogeneous)) {
        sprintf("heterogeneous error variances (MSE ratio = %.2f, Bartlett p = %s)", rt$heterogeneity$mse_ratio, signif(rt$heterogeneity$p_value, 3))
      } else {
        sprintf("homogeneous error variances (MSE ratio = %.2f, Bartlett p = %s)", rt$heterogeneity$mse_ratio, signif(rt$heterogeneity$p_value, 3))
      }
      sprintf(
        "- %s (%s): %s; generalized H2 = %.1f%% (%s); top-ranked genotype was %s (BLUP = %.2f).",
        tr, rt$method_used, h_txt, 100 * rt$heritability$h2_generalized,
        rt$heritability$type, top1, top1_blup
      )
    }, character(1L))

    return(paste0(methods_txt, "\n\nResults Summary\n", paste(res_lines, collapse = "\n"), "\n"))
  }

  cli::cli_abort("{.arg fit} must be an {.cls aug_single} or {.cls aug_met} object.")
}

#' Export a Complete Subfolder Report Bundle (CSV, Excel, Word, and Plots)
#'
#' Writes a self-contained results subfolder containing clean CSV matrices,
#' auto-drafted manuscript text (`methods_and_results.txt`), and—when optional
#' packages are installed—a formatted multi-sheet Excel workbook (`'openxlsx2'`),
#' a publication-grade Word document (`'officer'` and optional `'flextable'`)
#' embedding all summary tables, figures, and a warnings log, plus high-DPI PNG
#' or LZW-compressed TIFF figures (`'ggplot2'` and optional `'ggrepel'`).
#'
#' @param fit An `"aug_single"` or `"aug_met"` object.
#' @param out_dir Character path to a dedicated output subfolder (created if it
#'   does not exist).
#' @param formats Character vector of outputs to build: any subset of
#'   `c("csv", "xlsx", "docx", "plots")`.
#' @param plot_ext Image format for saved plots: `"png"` (default) or `"tiff"`.
#' @param dpi Resolution in dots per inch for saved plots (default `300`; use
#'   `600` for journal TIFF submission).
#' @param overwrite Logical; if `FALSE` (default) and `out_dir` already exists
#'   and is non-empty, aborts to prevent accidental overwrites.
#' @param grouping Pairwise mean-comparison grouping letters for single-environment
#'   adjusted means: `"auto"` (LSD letters in single-trait mode), `"lsd"`,
#'   `"tukey"`, or `"none"`.
#' @param round_digits Integer decimal places for general table rounding
#'   (default `getOption("augRCBDmet.round.digits", 2L)`). F-values, t-ratios,
#'   and p-values are retained to at least 3 decimal places.
#'
#' @return Invisibly returns a list containing `$out_dir`, `$files` (vector of
#'   created file paths), `$skipped` (any optional formats skipped due to
#'   missing suggested packages), and `$warnings` (character vector of warnings
#'   logged during report generation).
#' @export
#'
#' @examples
#' df <- data.frame(
#'   Block = rep(1:3, each = 4),
#'   Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'   Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
#' )
#' fit <- fit_aug_single(df)
#' tmp_dir <- tempfile("aug_report_")
#' res <- export_report(fit, out_dir = tmp_dir, formats = "csv")
#' basename(res$files)
#' unlink(tmp_dir, recursive = TRUE)
export_report <- function(fit,
                          out_dir,
                          formats = c("csv", "xlsx", "docx", "plots"),
                          plot_ext = c("png", "tiff"),
                          dpi = 300,
                          overwrite = FALSE,
                          grouping = c("auto", "lsd", "tukey", "none"),
                          round_digits = getOption("augRCBDmet.round.digits", 2L)) {
  if (!inherits(fit, c("aug_single", "aug_met"))) {
    cli::cli_abort("{.arg fit} must be an {.cls aug_single} or {.cls aug_met} object.")
  }
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(out_dir)) {
    cli::cli_abort("{.arg out_dir} must be a single non-empty directory path.")
  }

  plot_ext <- match.arg(plot_ext)
  grouping <- match.arg(grouping)
  formats <- unique(match.arg(formats, c("csv", "xlsx", "docx", "plots"), several.ok = TRUE))

  if (dir.exists(out_dir) && length(list.files(out_dir)) > 0L && !isTRUE(overwrite)) {
    cli::cli_abort(
      "Output directory {.path {out_dir}} already exists and is non-empty. Set {.code overwrite = TRUE} or choose a new subfolder."
    )
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  created_files <- character(0)
  skipped <- character(0)
  warn_log <- .collect_fit_warnings(fit)

  methods_txt <- write_methods(fit)
  f_methods <- file.path(out_dir, "methods_and_results.txt")
  writeLines(methods_txt, f_methods)
  created_files <- c(created_files, f_methods)

  is_met <- inherits(fit, "aug_met")
  tables <- list()
  tables$Trial_Details <- .build_trial_details(fit)
  tables$Overview <- fit$overview

  if (!is_met) {
    tables$ANOVA_TrtAdj_Summary <- .build_multitrait_anova(fit, "anova_trt_adj", digits = round_digits)
    tables$ANOVA_BlkAdj_Summary <- .build_multitrait_anova(fit, "anova_blk_adj", digits = round_digits)
    tables$Mean_CV_SED_CD <- .build_mean_cv_sed_cd(fit, digits = round_digits)
  } else {
    tables$Stage1_Mean_CV_CD <- .build_mean_cv_sed_cd(fit, digits = round_digits)
  }

  chk_tbl <- .build_check_stats_table(fit)
  if (!is.null(chk_tbl)) tables$Check_Statistics <- chk_tbl
  tables$Descriptive_Statistics <- .build_descriptives_table(fit)
  gva_tbl <- .build_gva_table(fit)
  tables$Genetic_Variability <- gva_tbl

  # Adjusted means (with optional LSD / Tukey grouping in single-env mode)
  use_grp <- if (!is_met && grouping == "auto" && length(fit$traits) == 1L) {
    "lsd"
  } else if (!is_met && grouping %in% c("lsd", "tukey")) {
    grouping
  } else {
    "none"
  }

  if (!is_met && length(fit$traits) == 1L && use_grp != "none") {
    r1 <- fit$results[[1L]]
    df_err <- r1$anova_trt_adj$df[nrow(r1$anova_trt_adj)]
    m_grp <- r1$means
    m_grp[[paste0("Group_", toupper(use_grp))]] <- .assign_cld(
      m_grp, r1$sed_cd, df_err, alpha = fit$meta$alpha, method = use_grp
    )
    tables$Means_Wide_BLUE <- m_grp
  } else {
    w_blue <- get_means(fit, what = "blue", wide = TRUE)
    if (!is_met && use_grp != "none") {
      for (tr in fit$traits) {
        rt <- fit$results[[tr]]
        df_err <- rt$anova_trt_adj$df[nrow(rt$anova_trt_adj)]
        clds <- .assign_cld(rt$means, rt$sed_cd, df_err, alpha = fit$meta$alpha, method = use_grp)
        w_blue[[paste0(tr, "_", toupper(use_grp))]] <- clds[match(w_blue$trt, rt$means$trt)]
      }
    }
    tables$Means_Wide_BLUE <- w_blue
  }
  tables$Means_Long <- get_means(fit, what = "blue", wide = FALSE)

  if (is_met) {
    tables$Means_Wide_BLUP <- get_means(fit, what = "blup", wide = TRUE)
    tables$Stage1_Env_BLUEs <- get_means(fit, what = "env_blue")
  }

  for (tr in fit$traits) {
    r <- fit$results[[tr]]
    if (is_met) {
      tables[[paste0(tr, "_EnvSummary")]] <- r$env_summary
      if (!is.null(r$anova_combined)) tables[[paste0(tr, "_CombinedANOVA")]] <- r$anova_combined
      tables[[paste0(tr, "_VarComp")]] <- r$var_components
      if (length(r$envs_used) >= 2L && nrow(r$means) >= 3L) {
        st_obj <- tryCatch(analyze_stability(fit, trait = tr), error = function(e) NULL)
        if (!is.null(st_obj) && is.data.frame(st_obj$stability)) {
          tables[[paste0(tr, "_Stability")]] <- st_obj$stability
        }
      }
    } else {
      tables[[paste0(tr, "_ANOVA_TrtAdj")]] <- r$anova_trt_adj
      tables[[paste0(tr, "_ANOVA_BlkAdj")]] <- r$anova_blk_adj
      tables[[paste0(tr, "_SED_CD")]] <- r$sed_cd
    }
  }

  # 1. CSV exports (complete, including long raw tables)
  if ("csv" %in% formats) {
    csv_dir <- file.path(out_dir, "csv")
    dir.create(csv_dir, showWarnings = FALSE)
    for (nm in names(tables)) {
      fp <- file.path(csv_dir, paste0(.safe_slug(nm), ".csv"))
      utils::write.csv(tables[[nm]], fp, row.names = FALSE)
      created_files <- c(created_files, fp)
    }
  }

  # 2. Multi-sheet Excel workbook (optional openxlsx2)
  if ("xlsx" %in% formats) {
    if (requireNamespace("openxlsx2", quietly = TRUE)) {
      wb <- openxlsx2::wb_workbook()
      used_names <- character(0)
      for (nm in names(tables)) {
        sh <- .unique_sheet_name(nm, used_names)
        used_names <- c(used_names, sh)
        wb$add_worksheet(sheet = sh)
        wb$add_data(sheet = sh, x = .smart_round_df(tables[[nm]], digits = round_digits))
      }
      f_xlsx <- file.path(out_dir, "augRCBDmet_report.xlsx")
      wb$save(file = f_xlsx)
      created_files <- c(created_files, f_xlsx)
    } else {
      skipped <- c(skipped, "xlsx (install 'openxlsx2' to enable)")
    }
  }

  # 3. High-DPI Figures (GVA 3 plots + Frequency Distributions + GGE / Means)
  want_plots <- "plots" %in% formats
  want_docx  <- "docx" %in% formats
  doc_figures <- list()
  tmp_pngs <- character(0)
  on.exit(if (length(tmp_pngs) > 0L) unlink(tmp_pngs), add = TRUE)

  if (want_plots || want_docx) {
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      plot_dir <- file.path(out_dir, "plots")
      if (want_plots) dir.create(plot_dir, showWarnings = FALSE)
      docx_dpi <- min(as.numeric(dpi), 300)
      plot_specs <- list()

      # 3A. Three GVA summary plots (PCV/GCV, Heritability, GAM)
      p_cv  <- .plot_gva_cv(gva_tbl)
      p_h2  <- .plot_gva_single_bar(
        gva_tbl, "h2_BS_pct", "h2_Cat",
        "Broad-Sense Heritability (h2_BS)", "Heritability (%)", c(30, 60),
        "Dashed reference lines: Low (<30%), Medium (30-60%), High (>60%)"
      )
      p_gam <- .plot_gva_single_bar(
        gva_tbl, "GAM_pct", "GAM_Cat",
        "Genetic Advance as Percentage of Mean (GAM)", "GAM (%)", c(10, 20),
        "Dashed reference lines: Low (<10%), Medium (10-20%), High (>20%)"
      )
      if (!is.null(p_cv))  plot_specs[[length(plot_specs) + 1L]] <- list(plot = p_cv,  slug = "GVA_PCV_GCV", title = "Figure: Genetic Variability - PCV and GCV", caption = "Phenotypic and genotypic coefficients of variation across analyzed traits.")
      if (!is.null(p_h2))  plot_specs[[length(plot_specs) + 1L]] <- list(plot = p_h2,  slug = "GVA_Heritability", title = "Figure: Broad-Sense Heritability (h2_BS)", caption = "Broad-sense heritability estimates categorized as Low (<30%), Medium (30-60%), or High (>60%).")
      if (!is.null(p_gam)) plot_specs[[length(plot_specs) + 1L]] <- list(plot = p_gam, slug = "GVA_GAM", title = "Figure: Genetic Advance as Percentage of Mean (GAM)", caption = "Expected genetic advance as percentage of mean categorized as Low (<10%), Medium (10-20%), or High (>20%).")

      # 3B. Per-trait Frequency Distributions + GGE / Adjusted Means
      for (tr in fit$traits) {
        r <- fit$results[[tr]]
        val_col <- if (is_met) "blup" else "adj_mean"
        sub_txt <- if (is_met) {
          sprintf("Across-environment BLUPs (%d environments) with replicated check cultivars marked.", length(r$envs_used))
        } else {
          sprintf("Environment %s adjusted means with replicated check cultivars marked.", fit$env)
        }
        p_frq <- .plot_freq_dist(r$means, tr, value_col = val_col, subtitle_str = sub_txt)
        if (!is.null(p_frq)) {
          plot_specs[[length(plot_specs) + 1L]] <- list(
            plot = p_frq,
            slug = paste0(.safe_slug(tr), "_frequency_distribution"),
            title = sprintf("Figure: Frequency Distribution (%s)", tr),
            caption = sub_txt
          )
        }
        if (is_met) {
          if (length(r$envs_used) >= 2L && nrow(r$means) >= 3L) {
            plot_specs[[length(plot_specs) + 1L]] <- list(
              plot = plot_gge(fit, type = "mean_stability", trait = tr, label_top = if (nrow(r$means) > 40L) 20L else NULL),
              slug = paste0(.safe_slug(tr), "_GGE_mean_stability"),
              title = sprintf("Figure: Mean vs. Stability GGE Biplot (%s)", tr),
              caption = sprintf("Mean performance and stability biplot for %s across %d environments.", tr, length(r$envs_used))
            )
            plot_specs[[length(plot_specs) + 1L]] <- list(
              plot = plot_gge(fit, type = "which_won_where", trait = tr, label_top = if (nrow(r$means) > 40L) 20L else NULL),
              slug = paste0(.safe_slug(tr), "_GGE_which_won_where"),
              title = sprintf("Figure: Which-Won-Where GGE Biplot (%s)", tr),
              caption = sprintf("Polygon which-won-where GGE biplot for %s across %d environments.", tr, length(r$envs_used))
            )
          }
        } else {
          plot_specs[[length(plot_specs) + 1L]] <- list(
            plot = .plot_single_means(r),
            slug = paste0(.safe_slug(tr), "_adjusted_means"),
            title = sprintf("Figure: Top Adjusted Means (%s)", tr),
            caption = sprintf("Top adjusted entry means for %s in environment %s.", tr, fit$env)
          )
        }
      }

      for (sp in plot_specs) {
        disk_path <- NULL
        p_warns <- character(0)
        withCallingHandlers({
          if (want_plots) {
            disk_path <- file.path(plot_dir, paste0(sp$slug, ".", plot_ext))
            .save_gg(sp$plot, disk_path, plot_ext, dpi)
            created_files <- c(created_files, disk_path)
          }
          if (want_docx) {
            if (!is.null(disk_path) && tolower(plot_ext) == "png") {
              img_path <- disk_path
            } else {
              img_path <- tempfile(pattern = paste0(sp$slug, "_"), fileext = ".png")
              .save_gg(sp$plot, img_path, "png", docx_dpi)
              tmp_pngs <- c(tmp_pngs, img_path)
            }
            doc_figures[[length(doc_figures) + 1L]] <- list(
              title = sp$title, caption = sp$caption, path = img_path
            )
          }
        }, warning = function(w) {
          p_warns <- c(p_warns, paste0("[Plot ", sp$slug, "] ", conditionMessage(w)))
          invokeRestart("muffleWarning")
        })
        if (length(p_warns) > 0L) warn_log <- unique(c(warn_log, p_warns))
      }
    } else if (want_plots) {
      skipped <- c(skipped, "plots (install 'ggplot2' to enable)")
    }
  }

  # 4. Complete Publication Word report (styled flextables + embedded figures + warnings)
  if (want_docx) {
    if (requireNamespace("officer", quietly = TRUE)) {
      doc <- officer::read_docx()
      title_str <- if (is_met) {
        "Multi-Environment Augmented RCBD Report (augRCBDmet)"
      } else {
        sprintf("Single-Environment Augmented RCBD Report: %s (augRCBDmet)", fit$env)
      }
      doc <- officer::body_add_par(doc, title_str, style = "heading 1")

      for (ln in strsplit(methods_txt, "\n", fixed = TRUE)[[1L]]) {
        if (!nzchar(ln)) next
        st_ln <- if (ln %in% c("Materials & Methods", "Results Summary")) "heading 2" else "Normal"
        doc <- officer::body_add_par(doc, ln, style = st_ln)
      }

      # Omit bulky long-format raw dumps from Word (still saved in CSV & Excel)
      word_skip <- c("Means_Long", "Stage1_Env_BLUEs")
      if (!is_met && length(fit$traits) > 1L) {
        word_skip <- c(word_skip, paste0(fit$traits, "_ANOVA_TrtAdj"),
                       paste0(fit$traits, "_ANOVA_BlkAdj"), paste0(fit$traits, "_SED_CD"))
      }

      doc <- officer::body_add_par(doc, "Result Tables", style = "heading 1")
      for (nm in setdiff(names(tables), word_skip)) {
        doc <- officer::body_add_par(doc, gsub("_", " ", nm), style = "heading 2")
        doc <- .add_word_table(doc, tables[[nm]], digits = round_digits)
        if (grepl("ANOVA_.*Summary", nm)) {
          doc <- officer::body_add_par(
            doc,
            "Significance codes: *** p < 0.001; ** p < 0.01; * p < 0.05; ns: non-significant. Values show Mean Square (p-value).",
            style = "Normal"
          )
        }
      }

      if (length(doc_figures) > 0L) {
        doc <- officer::body_add_par(doc, "Figures", style = "heading 1")
        for (fg in doc_figures) {
          doc <- officer::body_add_par(doc, fg$title, style = "heading 2")
          doc <- officer::body_add_img(doc, src = fg$path, width = 6.3, height = 4.95)
          doc <- officer::body_add_par(doc, fg$caption, style = "Normal")
        }
      }

      doc <- officer::body_add_par(doc, "Warnings and Diagnostic Log", style = "heading 1")
      if (length(warn_log) == 0L) {
        doc <- officer::body_add_par(
          doc,
          "No warnings were generated during model fitting, genetic variability analysis, or plotting.",
          style = "Normal"
        )
      } else {
        for (wl in warn_log) doc <- officer::body_add_par(doc, paste0("- ", wl), style = "Normal")
      }

      f_docx <- file.path(out_dir, "augRCBDmet_report.docx")
      print(doc, target = f_docx)
      created_files <- c(created_files, f_docx)
    } else {
      skipped <- c(skipped, "docx (install 'officer' to enable)")
    }
  }

  invisible(list(
    out_dir = out_dir,
    files = created_files,
    skipped = skipped,
    warnings = warn_log
  ))
}

# ---- Internal report helpers ------------------------------------------------

.safe_slug <- function(x) {
  gsub("[^A-Za-z0-9_-]+", "_", x)
}

.unique_sheet_name <- function(nm, used) {
  clean <- substr(gsub("[\\[\\]:\\*\\?/\\\\]", "_", nm), 1L, 31L)
  cand <- clean
  idx <- 1L
  while (cand %in% used) {
    suffix <- paste0("_", idx)
    cand <- paste0(substr(clean, 1L, 31L - nchar(suffix)), suffix)
    idx <- idx + 1L
  }
  cand
}

.round_df <- function(df, digits = 3L) {
  .smart_round_df(df, digits = digits)
}

.save_gg <- function(p, filename, plot_ext, dpi) {
  if (plot_ext == "tiff") {
    ggplot2::ggsave(filename = filename, plot = p, width = 7.5, height = 5.9,
                    dpi = dpi, compression = "lzw", bg = "white")
  } else {
    ggplot2::ggsave(filename = filename, plot = p, width = 7.5, height = 5.9,
                    dpi = dpi, bg = "white")
  }
}

.plot_single_means <- function(r) {
  m <- utils::head(r$means, 25L)
  m$trt <- factor(m$trt, levels = rev(m$trt))
  ggplot2::ggplot(m, ggplot2::aes(x = .data$adj_mean, y = .data$trt, color = .data$type)) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_color_manual(values = c(Check = "#D84315", Test = "#1565C0")) +
    ggplot2::labs(title = sprintf("Top Adjusted Means: %s", r$trait),
                  x = "Adjusted Mean", y = "Entry", color = "Type") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8.5),
                   plot.background = ggplot2::element_rect(fill = "white", color = NA),
                   legend.position = "bottom")
}
