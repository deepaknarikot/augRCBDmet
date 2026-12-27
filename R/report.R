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
#' auto-drafted manuscript text (`methods_and_results.txt`), a Markdown summary,
#' and—when optional packages are installed—a formatted multi-sheet Excel
#' workbook (`'openxlsx2'`), a Word document (`'officer'`), and publication-grade
#' PNG or 600 DPI LZW-compressed TIFF figures (`'ggplot2'`).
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
#'
#' @return Invisibly returns a list containing `$out_dir`, `$files` (vector of
#'   created file paths), and `$skipped` (any optional formats skipped due to
#'   missing suggested packages).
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
                          overwrite = FALSE) {
  if (!inherits(fit, c("aug_single", "aug_met"))) {
    cli::cli_abort("{.arg fit} must be an {.cls aug_single} or {.cls aug_met} object.")
  }
  if (!is.character(out_dir) || length(out_dir) != 1L || !nzchar(out_dir)) {
    cli::cli_abort("{.arg out_dir} must be a single non-empty directory path.")
  }

  plot_ext <- match.arg(plot_ext)
  formats <- unique(match.arg(formats, c("csv", "xlsx", "docx", "plots"), several.ok = TRUE))

  if (dir.exists(out_dir) && length(list.files(out_dir)) > 0L && !isTRUE(overwrite)) {
    cli::cli_abort(
      "Output directory {.path {out_dir}} already exists and is non-empty. Set {.code overwrite = TRUE} or choose a new subfolder."
    )
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  created_files <- character(0)
  skipped <- character(0)

  # Always write manuscript text & Markdown summary
  methods_txt <- write_methods(fit)
  f_methods <- file.path(out_dir, "methods_and_results.txt")
  writeLines(methods_txt, f_methods)
  created_files <- c(created_files, f_methods)

  # Collect standard tables for CSV / Excel / Word
  is_met <- inherits(fit, "aug_met")
  tables <- list(
    Overview = fit$overview,
    Means_Wide_BLUE = get_means(fit, what = "blue", wide = TRUE),
    Means_Long = get_means(fit, what = "blue", wide = FALSE)
  )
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

  # 1. CSV exports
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
        wb$add_data(sheet = sh, x = .round_df(tables[[nm]]))
      }
      f_xlsx <- file.path(out_dir, "augRCBDmet_report.xlsx")
      wb$save(file = f_xlsx)
      created_files <- c(created_files, f_xlsx)
    } else {
      skipped <- c(skipped, "xlsx (install 'openxlsx2' to enable)")
    }
  }

  # 3. High-DPI Figures (built before Word so docx embeds them)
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

      for (tr in fit$traits) {
        if (is_met) {
          r <- fit$results[[tr]]
          if (length(r$envs_used) >= 2L && nrow(r$means) >= 3L) {
            plot_specs[[length(plot_specs) + 1L]] <- list(
              plot = plot_gge(fit, type = "mean_stability", trait = tr),
              slug = paste0(.safe_slug(tr), "_GGE_mean_stability"),
              title = sprintf("Figure: Mean vs. Stability GGE Biplot (%s)", tr),
              caption = sprintf("Mean performance and stability biplot for %s across %d environments.", tr, length(r$envs_used))
            )
            plot_specs[[length(plot_specs) + 1L]] <- list(
              plot = plot_gge(fit, type = "which_won_where", trait = tr),
              slug = paste0(.safe_slug(tr), "_GGE_which_won_where"),
              title = sprintf("Figure: Which-Won-Where GGE Biplot (%s)", tr),
              caption = sprintf("Polygon which-won-where GGE biplot for %s across %d environments.", tr, length(r$envs_used))
            )
          }
        } else {
          plot_specs[[length(plot_specs) + 1L]] <- list(
            plot = .plot_single_means(fit$results[[tr]]),
            slug = paste0(.safe_slug(tr), "_adjusted_means"),
            title = sprintf("Figure: Top Adjusted Means (%s)", tr),
            caption = sprintf("Top adjusted entry means for %s in environment %s.", tr, fit$env)
          )
        }
      }

      for (sp in plot_specs) {
        disk_path <- NULL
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
      }
    } else if (want_plots) {
      skipped <- c(skipped, "plots (install 'ggplot2' to enable)")
    }
  }

  # 4. Complete Publication Word report (tables + embedded figures)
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
        if (nzchar(ln)) doc <- officer::body_add_par(doc, ln, style = "Normal")
      }
      doc <- officer::body_add_par(doc, "Result Tables", style = "heading 1")
      for (nm in names(tables)) {
        doc <- officer::body_add_par(doc, gsub("_", " ", nm), style = "heading 2")
        tbl_out <- .round_df(tables[[nm]])
        if (nrow(tbl_out) > 200L) {
          tbl_out <- utils::head(tbl_out, 200L)
          doc <- officer::body_add_par(doc, "Note: Preview truncated to first 200 rows; see CSV/Excel for complete table.", style = "Normal")
        }
        doc <- officer::body_add_table(doc, value = tbl_out)
      }
      if (length(doc_figures) > 0L) {
        doc <- officer::body_add_par(doc, "Figures", style = "heading 1")
        for (fg in doc_figures) {
          doc <- officer::body_add_par(doc, fg$title, style = "heading 2")
          doc <- officer::body_add_img(doc, src = fg$path, width = 6.3, height = 4.95)
          doc <- officer::body_add_par(doc, fg$caption, style = "Normal")
        }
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
    skipped = skipped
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
  out <- as.data.frame(df, stringsAsFactors = FALSE)
  for (nm in names(out)) {
    if (is.numeric(out[[nm]]) && !is.integer(out[[nm]])) {
      out[[nm]] <- round(out[[nm]], digits)
    }
  }
  out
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
