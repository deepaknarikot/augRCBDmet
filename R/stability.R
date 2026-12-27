#' Stability Statistics and GGE / HA-GGE Decomposition for Augmented METs
#'
#' Computes multi-environment stability metrics (Finlay-Wilkinson regression
#' slope, Eberhart-Russell deviation from regression, Wricke's ecovalence, and
#' across-environment CV) alongside GGE or Heritability-Adjusted GGE (HA-GGE)
#' singular value decomposition from a [fit_aug_met()] object.
#'
#' @param fit An `"aug_met"` object from [fit_aug_met()].
#' @param trait Optional character scalar naming the trait to analyze. Defaults
#'   to the first trait in `fit`.
#' @param scaling Column scaling applied to the environment-centered GxE matrix
#'   before SVD: `"none"` (standard GGE), `"sd"` (unit-variance GGE), or
#'   `"ha_gge"` (heritability-adjusted GGE scaling each environment by
#'   `sqrt(H2) / SD`).
#' @param svp Singular value partitioning: `"symmetrical"` (default, `f = 0.5`),
#'   `"genotype"` (`f = 1`, best for Mean vs. Stability), or `"environment"`
#'   (`f = 0`, best for environment relationships).
#'
#' @return An S3 object of class `"aug_stability"` containing `$stability`
#'   (genotype stability table), `$gge_geno` and `$gge_env` (PC coordinates),
#'   `$var_explained` (percent variance per PC), `$matrix` (GxE BLUE matrix),
#'   and `$meta`.
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' set.seed(42)
#' mk_env <- function(ev, shift) {
#'   data.frame(
#'     Env = ev,
#'     Block = rep(1:3, each = 4),
#'     Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'     Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22) + shift + stats::rnorm(12, 0, 0.5)
#'   )
#' }
#' df_met <- rbind(mk_env("E1", 0), mk_env("E2", 3), mk_env("E3", -1.5))
#' fit <- fit_aug_met(df_met, stage2_engine = "wls")
#' st <- analyze_stability(fit, trait = "Yield")
#' st
analyze_stability <- function(fit,
                              trait = NULL,
                              scaling = c("none", "sd", "ha_gge"),
                              svp = c("symmetrical", "genotype", "environment")) {
  scaling <- match.arg(scaling)
  svp <- match.arg(svp)

  if (!inherits(fit, "aug_met")) {
    cli::cli_abort("{.arg fit} must be an {.cls aug_met} object from {.fn fit_aug_met}.")
  }

  tr <- if (is.null(trait)) fit$traits[1L] else trait
  if (!tr %in% fit$traits) {
    cli::cli_abort("Trait {.val {tr}} not found in {.arg fit}.")
  }

  r <- fit$results[[tr]]
  em <- r$env_means
  envs <- r$envs_used
  trts <- r$means$trt
  type_map <- stats::setNames(r$means$type, r$means$trt)

  if (length(envs) < 2L || length(trts) < 3L) {
    cli::cli_abort(
      "Stability and GGE analysis requires at least 2 environments and 3 genotypes."
    )
  }

  # Build genotype-by-environment matrix of Stage-1 BLUEs
  mat <- matrix(
    NA_real_,
    nrow = length(trts),
    ncol = length(envs),
    dimnames = list(trts, envs)
  )
  for (i in seq_len(nrow(em))) {
    mat[as.character(em$trt[i]), as.character(em$env[i])] <- em$adj_mean[i]
  }

  # Stability metrics on observed cells
  env_means_col <- colMeans(mat, na.rm = TRUE)
  grand_mean <- mean(env_means_col, na.rm = TRUE)
  env_idx <- env_means_col - grand_mean

  stab_rows <- lapply(trts, function(g) {
    y <- mat[g, ]
    obs <- !is.na(y)
    n_e <- sum(obs)
    y_obs <- y[obs]
    idx_obs <- env_idx[obs]
    g_mean <- mean(y_obs)
    g_sd <- if (n_e >= 2L) stats::sd(y_obs) else NA_real_
    g_cv <- if (!is.na(g_sd) && g_mean != 0) 100 * g_sd / abs(g_mean) else NA_real_

    b_fw <- NA_real_
    s2_d <- NA_real_
    if (n_e >= 2L && stats::var(idx_obs) > 0) {
      fw <- stats::lm(y_obs ~ idx_obs)
      b_fw <- unname(stats::coef(fw)[2L])
      if (n_e >= 3L) {
        s2_d <- sum(stats::residuals(fw)^2) / (n_e - 2L)
      }
    }

    ecov <- sum((y_obs - g_mean - env_means_col[obs] + grand_mean)^2)

    data.frame(
      trt = g,
      type = unname(type_map[g]),
      n_env = as.integer(n_e),
      mean = g_mean,
      cv_pct = g_cv,
      b_fw = b_fw,
      s2_d = s2_d,
      ecovalence = ecov,
      stringsAsFactors = FALSE
    )
  })

  stab_df <- do.call(rbind, stab_rows)
  stab_df <- stab_df[order(stab_df$mean, decreasing = TRUE), , drop = FALSE]
  stab_df$rank_mean <- seq_len(nrow(stab_df))
  rownames(stab_df) <- NULL

  # Impute any missing GxE cells via additive expectation for complete SVD
  n_imputed <- sum(is.na(mat))
  mat_full <- mat
  if (n_imputed > 0L) {
    g_blue <- stats::setNames(r$means$blue, r$means$trt)
    for (i in seq_len(nrow(mat_full))) {
      for (j in seq_len(ncol(mat_full))) {
        if (is.na(mat_full[i, j])) {
          mat_full[i, j] <- g_blue[trts[i]] + env_idx[j]
        }
      }
    }
  }

  # Environment-center (G + GE) and apply scaling
  Z <- sweep(mat_full, 2L, colMeans(mat_full), "-")
  col_sd <- apply(Z, 2L, stats::sd)
  col_sd[is.na(col_sd) | col_sd == 0] <- 1

  scaling_used <- scaling
  if (scaling == "sd") {
    Z <- sweep(Z, 2L, col_sd, "/")
  } else if (scaling == "ha_gge") {
    h2_env <- stats::setNames(r$env_summary$h2_bs_pct / 100, r$env_summary$env)[envs]
    if (any(is.na(h2_env)) || any(h2_env <= 0)) {
      scaling_used <- "sd"
      Z <- sweep(Z, 2L, col_sd, "/")
    } else {
      w_ha <- sqrt(pmin(pmax(h2_env, 0.01), 1)) / col_sd
      Z <- sweep(Z, 2L, w_ha, "*")
    }
  }

  # SVD and singular value partitioning
  sv <- svd(Z)
  d_sq <- sv$d^2
  var_exp <- if (sum(d_sq) > 0) 100 * d_sq / sum(d_sq) else rep(0, length(d_sq))

  f_pow <- switch(svp, symmetrical = 0.5, genotype = 1, environment = 0)
  k_pc <- min(2L, length(sv$d))
  d_g <- sv$d[seq_len(k_pc)]^f_pow
  d_e <- sv$d[seq_len(k_pc)]^(1 - f_pow)

  g_coords <- sweep(sv$u[, seq_len(k_pc), drop = FALSE], 2L, d_g, "*")
  e_coords <- sweep(sv$v[, seq_len(k_pc), drop = FALSE], 2L, d_e, "*")

  # Orient PC1 so average environment points right (positive PC1)
  if (mean(e_coords[, 1L]) < 0) {
    g_coords[, 1L] <- -g_coords[, 1L]
    e_coords[, 1L] <- -e_coords[, 1L]
  }

  pc2_g <- if (k_pc >= 2L) g_coords[, 2L] else rep(0, nrow(g_coords))
  pc2_e <- if (k_pc >= 2L) e_coords[, 2L] else rep(0, nrow(e_coords))

  gge_geno <- data.frame(
    trt = trts,
    type = unname(type_map[trts]),
    PC1 = g_coords[, 1L],
    PC2 = pc2_g,
    stringsAsFactors = FALSE
  )
  gge_env <- data.frame(
    env = envs,
    PC1 = e_coords[, 1L],
    PC2 = pc2_e,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      trait = tr,
      stability = stab_df,
      gge_geno = gge_geno,
      gge_env = gge_env,
      var_explained = var_exp,
      matrix = mat,
      meta = list(
        scaling = scaling_used,
        svp = svp,
        n_env = length(envs),
        n_geno = length(trts),
        n_imputed = n_imputed
      )
    ),
    class = "aug_stability"
  )
}

#' @export
print.aug_stability <- function(x, ...) {
  pc1 <- round(x$var_explained[1L], 2)
  pc2 <- if (length(x$var_explained) >= 2L) round(x$var_explained[2L], 2) else 0
  cli::cli_h3("Stability & GGE Summary: {x$trait}")
  cli::cli_ul(c(
    "Environments: {x$meta$n_env} | Genotypes: {x$meta$n_geno} | Scaling: {x$meta$scaling} | SVP: {x$meta$svp}",
    "GGE variance explained: PC1 = {pc1}%, PC2 = {pc2}% (Total = {round(pc1 + pc2, 2)}%)"
  ))
  if (x$meta$n_imputed > 0L) {
    cli::cli_alert_info("{x$meta$n_imputed} missing GxE cell(s) imputed via additive Stage-2 expectation for SVD.")
  }
  cat("\n")
  print(utils::head(x$stability, 10L), row.names = FALSE)
  invisible(x)
}

#' Plot a Publication-Ready GGE / HA-GGE Biplot
#'
#' Creates a `"mean_stability"` (Average Environment Coordination) or
#' `"which_won_where"` (polygon mega-environment) GGE biplot using `'ggplot2'`.
#'
#' @param x An `"aug_stability"` object from [analyze_stability()], or an
#'   `"aug_met"` object from [fit_aug_met()].
#' @param type Biplot view: `"mean_stability"` (default) or `"which_won_where"`.
#' @param trait Trait name (only used when `x` is an `"aug_met"` object).
#' @param label_top Optional integer limiting text labels to checks plus the
#'   top `label_top` genotypes (keeps dense 100+ entry biplots readable).
#' @param title Optional plot title override.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(42)
#'   mk_env <- function(ev, shift) {
#'     data.frame(
#'       Env = ev,
#'       Block = rep(1:3, each = 4),
#'       Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
#'       Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22) + shift + stats::rnorm(12, 0, 0.5)
#'     )
#'   }
#'   df_met <- rbind(mk_env("E1", 0), mk_env("E2", 3), mk_env("E3", -1.5))
#'   fit <- fit_aug_met(df_met, stage2_engine = "wls")
#'   p <- plot_gge(fit, type = "mean_stability", trait = "Yield")
#'   p
#' }
plot_gge <- function(x,
                     type = c("mean_stability", "which_won_where"),
                     trait = NULL,
                     label_top = NULL,
                     title = NULL) {
  type <- match.arg(type)
  rlang::check_installed("ggplot2", reason = "to render publication-grade GGE biplots.")

  if (inherits(x, "aug_met")) {
    svp_use <- if (type == "mean_stability") "genotype" else "symmetrical"
    x <- analyze_stability(x, trait = trait, svp = svp_use)
  }
  if (!inherits(x, "aug_stability")) {
    cli::cli_abort("{.arg x} must be an {.cls aug_stability} or {.cls aug_met} object.")
  }

  g_df <- x$gge_geno
  e_df <- x$gge_env
  pc1_pct <- round(x$var_explained[1L], 2)
  pc2_pct <- if (length(x$var_explained) >= 2L) round(x$var_explained[2L], 2) else 0

  # Select genotypes to label cleanly when germplasm panels are large
  if (is.null(label_top)) {
    g_df$label <- g_df$trt
  } else {
    top_ids <- utils::head(x$stability$trt, as.integer(label_top))
    keep_lbl <- (g_df$type == "Check") | (g_df$trt %in% top_ids)
    g_df$label <- ifelse(keep_lbl, g_df$trt, "")
  }

  plot_title <- if (!is.null(title)) {
    title
  } else if (type == "mean_stability") {
    sprintf("Mean vs. Stability GGE Biplot: %s", x$trait)
  } else {
    sprintf("Which-Won-Where GGE Biplot: %s", x$trait)
  }

  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "grey65", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "grey65", linewidth = 0.4)

  if (type == "mean_stability") {
    # Average Environment Axis (AEA) & perpendicular stability drop-lines
    ae_x <- mean(e_df$PC1)
    ae_y <- mean(e_df$PC2)
    ae_norm <- sqrt(ae_x^2 + ae_y^2)
    if (ae_norm > 1e-10) {
      ux <- ae_x / ae_norm
      uy <- ae_y / ae_norm
      span <- max(abs(c(g_df$PC1, g_df$PC2, e_df$PC1, e_df$PC2)), 1) * 1.15

      # Project each genotype onto AEA for stability drop-lines
      proj <- g_df$PC1 * ux + g_df$PC2 * uy
      g_df$proj_x <- proj * ux
      g_df$proj_y <- proj * uy

      aea_df <- data.frame(
        x = -span * ux, y = -span * uy,
        xend = span * ux, yend = span * uy
      )
      perp_df <- data.frame(
        x = -span * (-uy), y = -span * ux,
        xend = span * (-uy), yend = span * ux
      )
      ae_pt <- data.frame(x = ae_x, y = ae_y)

      p <- p +
        ggplot2::geom_segment(
          data = g_df,
          ggplot2::aes(x = .data$PC1, y = .data$PC2, xend = .data$proj_x, yend = .data$proj_y),
          linetype = "dashed", color = "grey60", linewidth = 0.35
        ) +
        ggplot2::geom_segment(
          data = aea_df,
          ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
          color = "#1B5E20", linewidth = 0.75
        ) +
        ggplot2::geom_segment(
          data = perp_df,
          ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
          color = "#1B5E20", linewidth = 0.55
        ) +
        ggplot2::geom_point(
          data = ae_pt,
          ggplot2::aes(x = .data$x, y = .data$y),
          shape = 1, size = 4.2, stroke = 1.1, color = "#1565C0"
        )
    }
  } else {
    # Convex hull polygon + perpendicular sector rays from origin
    if (nrow(g_df) >= 3L) {
      hull_idx <- grDevices::chull(g_df$PC1, g_df$PC2)
      hull_df <- g_df[hull_idx, c("PC1", "PC2"), drop = FALSE]
      n_h <- nrow(hull_df)
      span <- max(abs(c(g_df$PC1, g_df$PC2, e_df$PC1, e_df$PC2)), 1) * 1.2

      ray_rows <- list()
      for (i in seq_len(n_h)) {
        j <- if (i == n_h) 1L else i + 1L
        dx <- hull_df$PC1[j] - hull_df$PC1[i]
        dy <- hull_df$PC2[j] - hull_df$PC2[i]
        elen <- sqrt(dx^2 + dy^2)
        if (elen > 1e-10) {
          # Outward normal from polygon edge
          nx <- dy / elen
          ny <- -dx / elen
          mid_x <- 0.5 * (hull_df$PC1[i] + hull_df$PC1[j])
          mid_y <- 0.5 * (hull_df$PC2[i] + hull_df$PC2[j])
          if ((nx * mid_x + ny * mid_y) < 0) {
            nx <- -nx
            ny <- -ny
          }
          ray_rows[[length(ray_rows) + 1L]] <- data.frame(
            x = 0, y = 0, xend = span * nx, yend = span * ny
          )
        }
      }
      p <- p +
        ggplot2::geom_polygon(
          data = hull_df,
          ggplot2::aes(x = .data$PC1, y = .data$PC2),
          fill = NA, color = "#2E7D32", linewidth = 0.65
        )
      if (length(ray_rows) > 0L) {
        rays_df <- do.call(rbind, ray_rows)
        p <- p + ggplot2::geom_segment(
          data = rays_df,
          ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
          color = "#C62828", linetype = "dashed", linewidth = 0.5
        )
      }
    }
  }

  # Environments and Genotypes layers
  e_seg <- data.frame(x = 0, y = 0, xend = e_df$PC1, yend = e_df$PC2, env = e_df$env)
  g_lbl_df <- g_df[nzchar(g_df$label), , drop = FALSE]

  p <- p +
    ggplot2::geom_segment(
      data = e_seg,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      color = "#1565C0", alpha = 0.6, linewidth = 0.55
    ) +
    ggplot2::geom_point(
      data = g_df,
      ggplot2::aes(x = .data$PC1, y = .data$PC2, color = .data$type, shape = .data$type),
      size = 2.4
    )

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    if (nrow(g_lbl_df) > 0L) {
      p <- p + ggrepel::geom_text_repel(
        data = g_lbl_df,
        ggplot2::aes(x = .data$PC1, y = .data$PC2, label = .data$label, color = .data$type),
        size = 2.9, box.padding = 0.25, point.padding = 0.2,
        segment.color = "grey70", min.segment.length = 0.15,
        max.overlaps = Inf, seed = 42L, show.legend = FALSE
      )
    }
    p <- p + ggrepel::geom_label_repel(
      data = e_df,
      ggplot2::aes(x = .data$PC1, y = .data$PC2, label = .data$env),
      color = "#0D47A1",
      fill = grDevices::adjustcolor("white", alpha.f = 0.88),
      fontface = "bold", size = 3.3, box.padding = 0.35, point.padding = 0.25,
      segment.color = "#1565C0", max.overlaps = Inf, seed = 42L, show.legend = FALSE
    )
  } else {
    e_norm <- sqrt(e_df$PC1^2 + e_df$PC2^2)
    e_span <- max(abs(c(g_df$PC1, g_df$PC2, e_df$PC1, e_df$PC2)), 1)
    e_lbl <- e_df
    e_lbl$lx <- e_df$PC1 + ifelse(e_norm > 1e-10, (e_df$PC1 / e_norm) * 0.06 * e_span, 0)
    e_lbl$ly <- e_df$PC2 + ifelse(e_norm > 1e-10, (e_df$PC2 / e_norm) * 0.06 * e_span, 0.06 * e_span)
    if (nrow(g_lbl_df) > 0L) {
      p <- p + ggplot2::geom_text(
        data = g_lbl_df,
        ggplot2::aes(x = .data$PC1, y = .data$PC2, label = .data$label, color = .data$type),
        vjust = -0.7, size = 2.9, check_overlap = TRUE, show.legend = FALSE
      )
    }
    p <- p + ggplot2::geom_text(
      data = e_lbl,
      ggplot2::aes(x = .data$lx, y = .data$ly, label = .data$env),
      color = "#0D47A1", fontface = "bold", size = 3.4, show.legend = FALSE
    )
  }

  p +
    ggplot2::scale_color_manual(values = c(Check = "#D84315", Test = "#2E7D32")) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.14)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = plot_title,
      subtitle = sprintf("Scaling: %s | SVP: %s", x$meta$scaling, x$meta$svp),
      x = sprintf("PC1 (%.2f%%)", pc1_pct),
      y = sprintf("PC2 (%.2f%%)", pc2_pct),
      color = "Entry Type",
      shape = "Entry Type"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.position = "bottom"
    )
}
