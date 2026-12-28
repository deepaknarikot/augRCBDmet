# Internal helpers for publication-grade tables, GVA/frequency plots,
# LSD/Tukey grouping letters, flextable styling, and warnings logging.

.sig_stars <- function(p) {
  vapply(p, function(val) {
    if (is.na(val)) "" else if (val < 0.001) "***" else if (val < 0.01) "**" else if (val < 0.05) "*" else "ns"
  }, character(1L))
}

.fmt_num <- function(x, digits = 2L) {
  ifelse(is.na(x), "", formatC(round(x, digits), format = "f", digits = digits))
}

.fmt_pval <- function(p, min_digits = 3L) {
  vapply(p, function(val) {
    if (is.na(val)) return("")
    if (val < 10^(-min_digits)) formatC(val, format = "e", digits = 2L)
    else formatC(round(val, min_digits), format = "f", digits = min_digits)
  }, character(1L))
}

.smart_round_df <- function(df, digits = getOption("augRCBDmet.round.digits", 2L)) {
  digits <- as.integer(digits)
  if (is.na(digits) || digits < 0L) digits <- 2L
  stat_digits <- max(digits, 3L)
  out <- as.data.frame(df, stringsAsFactors = FALSE)
  for (nm in names(out)) {
    if (is.numeric(out[[nm]]) && !is.integer(out[[nm]])) {
      is_p <- grepl("(^p$|p_value|bartlett_p|shapiro|_p$|prob)", nm, ignore.case = TRUE)
      is_ft <- grepl("(f_value|f_val|t_value|t_ratio|t_stat)", nm, ignore.case = TRUE)
      if (is_p) {
        out[[nm]] <- .fmt_pval(out[[nm]], min_digits = stat_digits)
      } else if (is_ft) {
        out[[nm]] <- round(out[[nm]], stat_digits)
      } else {
        out[[nm]] <- round(out[[nm]], digits)
      }
    }
  }
  out
}

.build_trial_details <- function(fit) {
  if (inherits(fit, "aug_single")) {
    d1 <- fit$results[[1L]]$descriptives
    chks <- fit$results[[1L]]$check_stats$check
    methods_used <- paste(unique(vapply(fit$results, function(r) r$method, character(1L))), collapse = ", ")
    data.frame(
      Parameter = c(
        "Analysis Type", "Environment", "Number of Blocks", "Number of Checks",
        "Check Genotypes", "Number of Test Entries", "Total Plots",
        "Traits Analyzed", "Estimation Method", "Significance Level (alpha)",
        "Selection Intensity (k)", "GVA Test MS Source"
      ),
      Value = c(
        "Single-Environment Augmented RCBD", as.character(fit$env),
        as.character(d1$n_blocks), as.character(d1$n_checks),
        paste(chks, collapse = ", "), as.character(d1$n_tests),
        as.character(d1$n), paste(fit$traits, collapse = ", "),
        methods_used, as.character(fit$meta$alpha),
        as.character(fit$meta$k), as.character(fit$meta$gva_source)
      ),
      stringsAsFactors = FALSE
    )
  } else {
    r1 <- fit$results[[1L]]
    m1 <- r1$means
    chks <- sort(unique(m1$trt[m1$type == "Check"]))
    n_tst <- sum(m1$type != "Check")
    st1 <- r1$stage1[[1L]]
    n_blk_txt <- if (!is.null(st1$descriptives$n_blocks)) as.character(st1$descriptives$n_blocks) else "NA"
    data.frame(
      Parameter = c(
        "Analysis Type", "Number of Environments", "Environments",
        "Blocks per Environment (Env 1)", "Number of Checks", "Check Genotypes",
        "Number of Test Entries", "Total Genotypes", "Traits Analyzed",
        "MET Framework", "Significance Level (alpha)"
      ),
      Value = c(
        "Multi-Environment Augmented RCBD", as.character(length(fit$envs)),
        paste(fit$envs, collapse = ", "), n_blk_txt,
        as.character(length(chks)), paste(chks, collapse = ", "),
        as.character(n_tst), as.character(nrow(m1)),
        paste(fit$traits, collapse = ", "), as.character(fit$meta$method),
        as.character(fit$meta$alpha)
      ),
      stringsAsFactors = FALSE
    )
  }
}

.build_multitrait_anova <- function(fit, slot = "anova_trt_adj", digits = 2L) {
  ref_tbl <- fit$results[[1L]][[slot]]
  if (is.null(ref_tbl)) return(NULL)
  out <- data.frame(
    Source = as.character(ref_tbl$source),
    df = ref_tbl$df,
    stringsAsFactors = FALSE
  )
  for (tr in fit$traits) {
    at <- fit$results[[tr]][[slot]]
    if (is.null(at)) {
      out[[tr]] <- NA_character_
    } else {
      idx <- match(out$Source, as.character(at$source))
      ms <- at$mean_sq[idx]
      pv <- at$p_value[idx]
      st <- .sig_stars(pv)
      p_txt <- .fmt_pval(pv, min_digits = max(as.integer(digits), 3L))
      out[[tr]] <- ifelse(
        is.na(ms), "",
        ifelse(nzchar(st),
               paste0(.fmt_num(ms, digits), st, " (p=", p_txt, ")"),
               .fmt_num(ms, digits))
      )
    }
  }
  out
}

.build_mean_cv_sed_cd <- function(fit, digits = 2L) {
  if (inherits(fit, "aug_single")) {
    comp <- as.character(fit$results[[1L]]$sed_cd$comparison)
    rows <- c("Overall Adjusted Mean", "CV (%)", paste("SED:", comp), paste("CD:", comp))
    out <- data.frame(Statistic = rows, stringsAsFactors = FALSE)
    for (tr in fit$traits) {
      r <- fit$results[[tr]]
      vals <- c(r$descriptives$mean, r$descriptives$cv_pct, r$sed_cd$sed, r$sed_cd$cd)
      out[[tr]] <- round(vals, digits)
    }
    return(out)
  }
  # Multi-environment: Stage-1 per-environment Mean, CV, and 4-way CDs
  recs <- list()
  for (tr in fit$traits) {
    st1 <- fit$results[[tr]]$stage1
    for (ev in names(st1)) {
      r <- st1[[ev]]
      cd <- r$sed_cd$cd
      recs[[length(recs) + 1L]] <- data.frame(
        Trait = tr, Env = ev,
        Mean = r$descriptives$mean, CV_pct = r$descriptives$cv_pct,
        CD_Checks = cd[1L], CD_Test_SameBlk = cd[2L],
        CD_Test_DiffBlk = cd[3L], CD_Test_vs_Check = cd[4L],
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, recs)
}

.build_check_stats_table <- function(fit) {
  recs <- list()
  if (inherits(fit, "aug_single")) {
    for (tr in fit$traits) {
      cs <- fit$results[[tr]]$check_stats
      if (!is.null(cs)) {
        recs[[length(recs) + 1L]] <- cbind(
          data.frame(Trait = tr, stringsAsFactors = FALSE), cs
        )
      }
    }
  } else {
    for (tr in fit$traits) {
      st1 <- fit$results[[tr]]$stage1
      for (ev in names(st1)) {
        cs <- st1[[ev]]$check_stats
        if (!is.null(cs)) {
          recs[[length(recs) + 1L]] <- cbind(
            data.frame(Trait = tr, Env = ev, stringsAsFactors = FALSE), cs
          )
        }
      }
    }
  }
  if (length(recs) == 0L) return(NULL)
  out <- do.call(rbind, recs)
  names(out)[names(out) == "check"] <- "Check"
  names(out)[names(out) == "mean"] <- "Mean"
  names(out)[names(out) == "se"] <- "SE"
  names(out)[names(out) == "min"] <- "Min"
  names(out)[names(out) == "max"] <- "Max"
  rownames(out) <- NULL
  out
}

.build_descriptives_table <- function(fit) {
  mk_row <- function(tr, ev, d) {
    data.frame(
      Trait = tr, Env = ev, N = d$n, Mean = d$mean, SE = d$se, SD = d$sd,
      Min = d$min, Max = d$max, Skewness = d$skewness, Kurtosis = d$kurtosis,
      CV_pct = d$cv_pct, Shapiro_p = d$shapiro_resid_p,
      stringsAsFactors = FALSE
    )
  }
  recs <- list()
  if (inherits(fit, "aug_single")) {
    for (tr in fit$traits) recs[[length(recs) + 1L]] <- mk_row(tr, fit$env, fit$results[[tr]]$descriptives)
  } else {
    for (tr in fit$traits) {
      st1 <- fit$results[[tr]]$stage1
      for (ev in names(st1)) recs[[length(recs) + 1L]] <- mk_row(tr, ev, st1[[ev]]$descriptives)
    }
  }
  out <- do.call(rbind, recs)
  if (inherits(fit, "aug_single")) out$Env <- NULL
  rownames(out) <- NULL
  out
}

.build_gva_table <- function(fit) {
  mk_gva <- function(tr, ev, g) {
    data.frame(
      Trait = tr, Env = ev, PV = g$pv, GV = g$gv, EV = g$ev,
      GCV_pct = g$gcv, GCV_Cat = g$gcv_cat,
      PCV_pct = g$pcv, PCV_Cat = g$pcv_cat,
      ECV_pct = g$ecv, h2_BS_pct = g$h2_bs_pct, h2_Cat = g$h2_cat,
      GA = g$ga, GAM_pct = g$gam_pct, GAM_Cat = g$gam_cat,
      stringsAsFactors = FALSE
    )
  }
  recs <- list()
  if (inherits(fit, "aug_single")) {
    for (tr in fit$traits) recs[[length(recs) + 1L]] <- mk_gva(tr, fit$env, fit$results[[tr]]$gva)
  } else {
    for (tr in fit$traits) {
      st1 <- fit$results[[tr]]$stage1
      for (ev in names(st1)) recs[[length(recs) + 1L]] <- mk_gva(tr, ev, st1[[ev]]$gva)
    }
  }
  out <- do.call(rbind, recs)
  if (inherits(fit, "aug_single")) out$Env <- NULL
  rownames(out) <- NULL
  out
}

.assign_cld <- function(means_df, sed_cd, df_err, alpha = 0.05, method = c("lsd", "tukey")) {
  method <- match.arg(method)
  n <- nrow(means_df)
  if (n < 2L || is.na(df_err) || df_err < 1) return(rep("", n))
  ord <- order(means_df$adj_mean, decreasing = TRUE)
  m <- means_df[ord, , drop = FALSE]

  crit <- if (method == "lsd") {
    stats::qt(1 - alpha / 2, df = df_err)
  } else {
    stats::qtukey(1 - alpha, nmeans = n, df = df_err) / sqrt(2)
  }

  # Pairwise non-significance matrix using exact 4-way augmented SEDs
  ns_mat <- matrix(TRUE, nrow = n, ncol = n)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      ti <- m$type[i] == "Check"
      tj <- m$type[j] == "Check"
      sed <- if (ti && tj) {
        sed_cd$sed[1L]
      } else if (!ti && !tj && identical(as.character(m$block[i]), as.character(m$block[j]))) {
        sed_cd$sed[2L]
      } else if (!ti && !tj) {
        sed_cd$sed[3L]
      } else {
        sed_cd$sed[4L]
      }
      is_ns <- is.na(sed) || (abs(m$adj_mean[i] - m$adj_mean[j]) <= sed * crit)
      ns_mat[i, j] <- is_ns
      ns_mat[j, i] <- is_ns
    }
  }

  # Maximal non-significant groups (greedy sweep + subset absorption)
  groups <- list()
  for (i in seq_len(n)) {
    cand <- i
    if (i < n) {
      for (j in (i + 1L):n) {
        if (all(ns_mat[cand, j])) cand <- c(cand, j)
      }
    }
    is_sub <- any(vapply(groups, function(g) all(cand %in% g), logical(1L)))
    if (!is_sub) groups[[length(groups) + 1L]] <- cand
  }

  abc <- c(letters, LETTERS, paste0("a", letters), paste0("b", letters))
  grp_str <- rep("", n)
  for (k in seq_along(groups)) {
    ltr <- if (k <= length(abc)) abc[k] else paste0("g", k)
    grp_str[groups[[k]]] <- paste0(grp_str[groups[[k]]], ltr)
  }
  out <- character(n)
  out[ord] <- grp_str
  out
}

.collect_fit_warnings <- function(fit) {
  logs <- character(0)
  if (inherits(fit, "aug_single")) {
    for (tr in fit$traits) {
      r <- fit$results[[tr]]
      if (!identical(r$method, "federer_exact")) {
        logs <- c(logs, sprintf("[%s] Used '%s' fallback instead of exact Federer ANOVA.", tr, r$method))
      }
      if (!is.null(r$gva$note) && nzchar(r$gva$note)) {
        logs <- c(logs, sprintf("[%s GVA] %s", tr, r$gva$note))
      }
      if (!is.na(r$descriptives$shapiro_resid_p) && r$descriptives$shapiro_resid_p < fit$meta$alpha) {
        logs <- c(logs, sprintf("[%s Normality] Check residuals deviated from normality (Shapiro-Wilk p = %s).",
                                tr, .fmt_pval(r$descriptives$shapiro_resid_p, 3L)))
      }
    }
  } else {
    for (tr in fit$traits) {
      r <- fit$results[[tr]]
      if (isTRUE(r$heterogeneity$heterogeneous)) {
        logs <- c(logs, sprintf("[%s Heterogeneity] Heterogeneous error variances across environments (MSE ratio = %.2f, Bartlett p = %s).",
                                tr, r$heterogeneity$mse_ratio, .fmt_pval(r$heterogeneity$p_value, 3L)))
      }
      if (grepl("wls", r$method_used, ignore.case = TRUE)) {
        logs <- c(logs, sprintf("[%s Engine] Stage-2 ran via WLS fallback (%s).", tr, r$method_used))
      }
      for (ev in names(r$stage1)) {
        sr <- r$stage1[[ev]]
        if (!identical(sr$method, "federer_exact")) {
          logs <- c(logs, sprintf("[%s | %s] Stage-1 used '%s' fallback.", tr, ev, sr$method))
        }
        if (!is.null(sr$gva$note) && nzchar(sr$gva$note)) {
          logs <- c(logs, sprintf("[%s | %s GVA] %s", tr, ev, sr$gva$note))
        }
      }
    }
  }
  unique(logs)
}

.plot_gva_cv <- function(gva_df) {
  d <- gva_df
  d$Label <- if ("Env" %in% names(d)) paste0(d$Trait, " (", d$Env, ")") else d$Trait
  d <- d[!is.na(d$PCV_pct) | !is.na(d$GCV_pct), , drop = FALSE]
  if (nrow(d) == 0L) return(NULL)
  long <- rbind(
    data.frame(Label = d$Label, Metric = "PCV (%)", Value = d$PCV_pct, stringsAsFactors = FALSE),
    data.frame(Label = d$Label, Metric = "GCV (%)", Value = d$GCV_pct, stringsAsFactors = FALSE)
  )
  long <- long[!is.na(long$Value), , drop = FALSE]
  long$Label <- factor(long$Label, levels = unique(d$Label))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$Label, y = .data$Value, fill = .data$Metric)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.65) +
    ggplot2::geom_hline(yintercept = c(10, 20), linetype = "dashed", color = "grey45", linewidth = 0.45) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f", .data$Value)),
      position = ggplot2::position_dodge(width = 0.72),
      vjust = -0.35, size = 2.6
    ) +
    ggplot2::scale_fill_manual(values = c("PCV (%)" = "#1565C0", "GCV (%)" = "#2E7D32")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::labs(
      title = "Phenotypic (PCV) and Genotypic (GCV) Coefficients of Variation",
      subtitle = "Dashed reference lines: Low (<10%), Medium (10-20%), High (>20%)",
      x = NULL, y = "Coefficient of Variation (%)", fill = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 8.5),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.position = "bottom"
    )
}

.plot_gva_single_bar <- function(gva_df, col_val, col_cat, title_str, ylab_str, cuts, sub_str) {
  d <- gva_df[!is.na(gva_df[[col_val]]), , drop = FALSE]
  if (nrow(d) == 0L) return(NULL)
  d$Label <- if ("Env" %in% names(d)) paste0(d$Trait, " (", d$Env, ")") else d$Trait
  d$Label <- factor(d$Label, levels = unique(d$Label))
  d$Val <- d[[col_val]]
  d$Cat <- factor(d[[col_cat]], levels = c("Low", "Medium", "High"))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$Label, y = .data$Val, fill = .data$Cat)) +
    ggplot2::geom_col(width = 0.62) +
    ggplot2::geom_hline(yintercept = cuts, linetype = "dashed", color = "grey45", linewidth = 0.45) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", .data$Val)), vjust = -0.35, size = 2.8) +
    ggplot2::scale_fill_manual(
      values = c(Low = "#C62828", Medium = "#EF6C00", High = "#2E7D32"), drop = FALSE
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::labs(title = title_str, subtitle = sub_str, x = NULL, y = ylab_str, fill = "Category") +
    ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 8.5),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.position = "bottom"
    )
}

.plot_freq_dist <- function(means_df, trait, value_col = "adj_mean", subtitle_str = NULL) {
  d <- means_df[!is.na(means_df[[value_col]]), , drop = FALSE]
  if (nrow(d) < 3L) return(NULL)
  d$val <- as.numeric(d[[value_col]])
  chks <- d[d$type == "Check", c("trt", "val"), drop = FALSE]
  chks <- chks[order(chks$val), , drop = FALSE]

  n_bins <- max(8L, min(25L, grDevices::nclass.Sturges(d$val) + 2L))
  h <- graphics::hist(d$val, breaks = n_bins, plot = FALSE)
  ymax <- max(h$counts, 1)

  pal <- c("#D84315", "#1565C0", "#6A1B9A", "#00838F", "#C62828", "#EF6C00", "#283593", "#AD1457")
  chk_cols <- stats::setNames(rep_len(pal, nrow(chks)), chks$trt)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$val)) +
    ggplot2::geom_histogram(bins = n_bins, fill = "#90CAF9", color = "#1E3A5F", alpha = 0.8)

  if (nrow(chks) > 0L) {
    chks$y_top <- ymax * 1.06
    p <- p + ggplot2::geom_vline(
      data = chks,
      ggplot2::aes(xintercept = .data$val, color = .data$trt),
      linetype = "dashed", linewidth = 0.75
    )
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_label_repel(
        data = chks,
        ggplot2::aes(x = .data$val, y = .data$y_top, label = .data$trt, color = .data$trt),
        direction = "x", nudge_y = ymax * 0.08,
        fill = grDevices::adjustcolor("white", alpha.f = 0.9),
        size = 2.9, fontface = "bold", box.padding = 0.25,
        min.segment.length = 0, max.overlaps = Inf, seed = 42L, show.legend = FALSE
      )
    } else {
      chks$y_stagger <- ymax * (1.04 + 0.09 * ((seq_len(nrow(chks)) - 1L) %% 3L))
      p <- p + ggplot2::geom_text(
        data = chks,
        ggplot2::aes(x = .data$val, y = .data$y_stagger, label = .data$trt, color = .data$trt),
        size = 2.9, fontface = "bold", show.legend = FALSE
      )
    }
    p <- p + ggplot2::scale_color_manual(values = chk_cols)
  }

  p +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.24))) +
    ggplot2::labs(
      title = sprintf("Frequency Distribution: %s", trait),
      subtitle = subtitle_str,
      x = if (value_col == "blup") "Across-Environment BLUP" else "Adjusted Mean",
      y = "Number of Genotypes",
      color = "Check Cultivar"
    ) +
    ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.position = "bottom"
    )
}

.add_word_table <- function(doc, df, digits = 2L) {
  tbl_out <- .smart_round_df(df, digits = digits)
  if (nrow(tbl_out) > 200L) {
    tbl_out <- utils::head(tbl_out, 200L)
    doc <- officer::body_add_par(
      doc,
      "Note: Preview truncated to first 200 rows; see CSV/Excel for complete table.",
      style = "Normal"
    )
  }
  if (requireNamespace("flextable", quietly = TRUE) && nrow(tbl_out) <= 40L) {
    nc <- ncol(tbl_out)
    use_land <- nc >= 9L
    max_w <- if (use_land) 9.4 else 6.5
    fsize <- if (nc >= 10L) 7.5 else if (nc >= 7L) 8.2 else 9.0

    col_chars <- vapply(seq_len(nc), function(j) {
      vals <- as.character(tbl_out[[j]])
      vals[is.na(vals)] <- ""
      max_len <- max(c(nchar(names(tbl_out)[j]), nchar(vals)), na.rm = TRUE)
      min(max(max_len, 4), 38)
    }, numeric(1L))
    col_w <- max_w * (col_chars + 2) / sum(col_chars + 2)

    ft <- flextable::flextable(tbl_out)
    ft <- flextable::theme_booktabs(ft)
    ft <- flextable::fontsize(ft, size = fsize, part = "all")
    ft <- flextable::bold(ft, part = "header")
    ft <- flextable::bg(ft, bg = "#F2F4F7", part = "header")
    ft <- flextable::padding(ft, padding.top = 2, padding.bottom = 2, padding.left = 3, padding.right = 3, part = "all")
    num_cols <- which(vapply(df, is.numeric, logical(1L)))
    if (length(num_cols) > 0L) ft <- flextable::align(ft, j = num_cols, align = "right", part = "all")
    ft <- flextable::set_table_properties(ft, layout = "fixed")
    ft <- flextable::width(ft, j = seq_len(nc), width = col_w, unit = "in")

    if (use_land) doc <- officer::body_end_section_portrait(doc)
    doc <- flextable::body_add_flextable(doc, value = ft)
    if (use_land) doc <- officer::body_end_section_landscape(doc)
  } else {
    doc <- officer::body_add_table(doc, value = tbl_out)
  }
  doc
}
