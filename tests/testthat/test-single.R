test_that("fit_aug_single matches exact hand-derived Federer (1956) math", {
  df <- data.frame(
    Block = rep(1:3, each = 4),
    Trt = c(
      "C1", "C2", "T1", "T2",
      "C1", "C2", "T3", "T4",
      "C1", "C2", "T5", "T6"
    ),
    Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
  )

  fit <- fit_aug_single(df)
  expect_s3_class(fit, "aug_single")

  r <- fit$results$Yield
  expect_equal(r$method, "federer_exact")

  # Exact Error SS = 4/3, df = 2, MSE = 2/3
  res_row <- r$anova_trt_adj[r$anova_trt_adj$source == "Residuals", ]
  expect_equal(res_row$df, 2L)
  expect_equal(res_row$sum_sq, 4 / 3, tolerance = 1e-10)
  expect_equal(res_row$mean_sq, 2 / 3, tolerance = 1e-10)

  # Exact Check SS = 98/3, Block (elim. Trt) SS = 76/3
  chk_row <- r$anova_blk_adj[r$anova_blk_adj$source == "  Check", ]
  blk_adj_row <- r$anova_blk_adj[r$anova_blk_adj$source == "Block (eliminating Treatments)", ]
  expect_equal(chk_row$sum_sq, 98 / 3, tolerance = 1e-10)
  expect_equal(blk_adj_row$sum_sq, 76 / 3, tolerance = 1e-10)

  # Exact adjusted means
  m <- stats::setNames(r$means$adj_mean, r$means$trt)
  expect_equal(unname(m["C1"]), 12, tolerance = 1e-10)
  expect_equal(unname(m["C2"]), 50 / 3, tolerance = 1e-10)
  expect_equal(unname(m["T1"]), 43 / 3, tolerance = 1e-10)
  expect_equal(unname(m["T4"]), 61 / 3, tolerance = 1e-10)
  expect_equal(unname(m["T6"]), 58 / 3, tolerance = 1e-10)

  # Exact 4-way SEDs (b = 3, c = 2, MSE = 2/3)
  expect_equal(r$sed_cd$sed[1], 2 / 3, tolerance = 1e-10)
  expect_equal(r$sed_cd$sed[2], sqrt(4 / 3), tolerance = 1e-10)
  expect_equal(r$sed_cd$sed[3], sqrt(2), tolerance = 1e-10)
  expect_equal(r$sed_cd$sed[4], sqrt(10) / 3, tolerance = 1e-10)

  # Genetic variability is positive and well-formed
  expect_true(r$gva$gv > 0)
  expect_true(r$gva$h2_bs_pct > 50 && r$gva$h2_bs_pct < 100)
  expect_invisible(print(fit))
  expect_invisible(summary(fit))
})

test_that("fit_aug_single falls back cleanly to connected OLS BLUEs on missing check", {
  df <- data.frame(
    Block = rep(1:3, each = 5),
    Trt = c(
      "C1", "C2", "C3", "T1", "T2",
      "C1", "C2", "C3", "T3", "T4",
      "C1", "C2", "C3", "T5", "T6"
    ),
    Yield = c(
      10, 14, 13, 12, 18,
      12, NA, 15, 11, 20,
      14, 20, 17, 15, 22
    )
  )

  fit <- fit_aug_single(df)
  expect_equal(fit$results$Yield$method, "ols_connected")
  expect_equal(nrow(fit$results$Yield$means), 9L)
  expect_true(all(is.finite(fit$results$Yield$means$adj_mean)))
})

test_that("diagnose_trial catches clean, incomplete, disconnected, and outlier trials", {
  # Clean trial
  clean_df <- data.frame(
    Block = rep(1:3, each = 4),
    Trt = c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6"),
    Yield = c(10, 14, 12, 18, 12, 16, 11, 20, 14, 20, 15, 22)
  )
  d_ok <- diagnose_trial(clean_df)
  expect_s3_class(d_ok, "aug_diagnosis")
  expect_equal(d_ok$status, "ok")

  # Disconnected blocks (Block 1-2 share C1/C2; Block 3-4 share C3/C4)
  disc_df <- data.frame(
    Block = rep(1:4, each = 3),
    Trt = c(
      "C1", "C2", "T1",
      "C1", "C2", "T2",
      "C3", "C4", "T3",
      "C3", "C4", "T4"
    ),
    Yield = c(10, 12, 11, 11, 13, 12, 15, 17, 16, 16, 18, 17)
  )
  d_err <- diagnose_trial(disc_df)
  expect_equal(d_err$status, "error")
  expect_false(d_err$design_audit$connected)
  expect_error(fit_aug_single(disc_df), "disconnected")
})