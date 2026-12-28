make_stab_met <- function() {
  set.seed(101)
  gen_eff <- c(C1 = 0, C2 = 4, T1 = -2, T2 = 5, T3 = -1, T4 = 7, T5 = 2, T6 = 9)
  envs <- c("E1", "E2", "E3", "E4")
  env_eff <- c(E1 = 10, E2 = 15, E3 = 12, E4 = 18)

  rows <- lapply(envs, function(ev) {
    blk <- rep(1:3, each = 4)
    trt <- c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6")
    blk_eff <- c(0, 1.2, 2.4)[blk]
    y <- env_eff[ev] + blk_eff + gen_eff[trt] + stats::rnorm(12, 0, 0.4)
    data.frame(Env = ev, Block = blk, Trt = trt, Yield = y, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

test_that("analyze_stability computes FW, ER, ecovalence, and GGE/HA-GGE SVD", {
  fit <- fit_aug_met(make_stab_met(), stage2_engine = "wls")

  st_none <- analyze_stability(fit, trait = "Yield", scaling = "none")
  expect_s3_class(st_none, "aug_stability")
  expect_equal(nrow(st_none$stability), 8L)
  expect_equal(sum(st_none$var_explained), 100, tolerance = 1e-8)
  expect_true(all(is.finite(st_none$stability$b_fw)))
  expect_true(all(is.finite(st_none$stability$s2_d)))
  expect_true(all(st_none$stability$ecovalence >= 0))
  expect_invisible(print(st_none))

  st_ha <- analyze_stability(fit, trait = "Yield", scaling = "ha_gge", svp = "genotype")
  expect_equal(st_ha$meta$svp, "genotype")
  expect_equal(sum(st_ha$var_explained), 100, tolerance = 1e-8)
})

test_that("plot_gge builds Mean vs. Stability and Which-Won-Where ggplots", {
  skip_if_not_installed("ggplot2")
  fit <- fit_aug_met(make_stab_met(), stage2_engine = "wls")

  p1 <- plot_gge(fit, type = "mean_stability", trait = "Yield")
  p2 <- plot_gge(fit, type = "which_won_where", trait = "Yield", label_top = 4L)
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
})

test_that("write_methods and export_report generate clean subfolder artifacts", {
  fit_m <- fit_aug_met(make_stab_met(), stage2_engine = "wls")
  txt <- write_methods(fit_m)
  expect_true(grepl("Materials & Methods", txt, fixed = TRUE))
  expect_true(grepl("Bartlett", txt, fixed = TRUE))

  tmp_dir <- tempfile("aug_rep_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  res <- export_report(fit_m, out_dir = tmp_dir, formats = c("csv", "xlsx", "docx", "plots"))
  expect_true(file.exists(file.path(tmp_dir, "methods_and_results.txt")))
  expect_true(file.exists(file.path(tmp_dir, "csv", "Overview.csv")))
  expect_true(file.exists(file.path(tmp_dir, "csv", "Means_Wide_BLUE.csv")))

  if (requireNamespace("openxlsx2", quietly = TRUE)) {
    expect_true(file.exists(file.path(tmp_dir, "augRCBDmet_report.xlsx")))
  }
  if (requireNamespace("officer", quietly = TRUE)) {
    f_docx <- file.path(tmp_dir, "augRCBDmet_report.docx")
    expect_true(file.exists(f_docx))
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      doc_files <- utils::unzip(f_docx, list = TRUE)$Name
      expect_true(any(grepl("^word/media/.*\\.png$", doc_files)))
    }
  }
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_true(file.exists(file.path(tmp_dir, "plots", "Yield_GGE_mean_stability.png")))
  }
})

test_that("export_report includes trial details, check stats, GVA, frequency plots, and CLD grouping", {
  df <- make_stab_met()
  fit_s <- fit_aug_single(df[df$Env == "E1", ], traits = "Yield")
  tmp_dir <- tempfile("aug_rep_single_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  res <- export_report(fit_s, out_dir = tmp_dir, formats = c("csv", "docx", "plots"), grouping = "lsd")
  expect_true(file.exists(file.path(tmp_dir, "csv", "Trial_Details.csv")))
  expect_true(file.exists(file.path(tmp_dir, "csv", "Check_Statistics.csv")))
  expect_true(file.exists(file.path(tmp_dir, "csv", "Descriptive_Statistics.csv")))
  expect_true(file.exists(file.path(tmp_dir, "csv", "Genetic_Variability.csv")))
  m_csv <- utils::read.csv(file.path(tmp_dir, "csv", "Means_Wide_BLUE.csv"))
  expect_true("Group_LSD" %in% names(m_csv))

  if (requireNamespace("officer", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)) {
    doc_files <- utils::unzip(file.path(tmp_dir, "augRCBDmet_report.docx"), list = TRUE)$Name
    expect_true(length(grep("^word/media/.*\\.png$", doc_files)) >= 4L)
  }
})
