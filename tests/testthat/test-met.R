make_met_trial <- function(hetero = FALSE) {
  set.seed(2026)
  gen_eff <- c(C1 = 0, C2 = 4, T1 = -2, T2 = 5, T3 = -1, T4 = 7, T5 = 2, T6 = 9)
  envs <- c("E1", "E2", "E3")
  env_eff <- c(E1 = 10, E2 = 15, E3 = 12)
  sds <- if (hetero) c(E1 = 0.25, E2 = 0.30, E3 = 2.8) else c(E1 = 0.4, E2 = 0.4, E3 = 0.4)

  rows <- lapply(envs, function(ev) {
    blk <- rep(1:3, each = 4)
    trt <- c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4", "C1", "C2", "T5", "T6")
    blk_eff <- c(0, 1.5, 3.0)[blk]
    y1 <- env_eff[ev] + blk_eff + gen_eff[trt] + stats::rnorm(12, 0, sds[ev])
    y2 <- 40 + 0.5 * y1 + stats::rnorm(12, 0, 0.5)
    data.frame(Env = ev, Block = blk, Trt = trt, EY = y1, FPF = y2, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

test_that("fit_aug_met two-stage WLS produces exact Stage-1 SEs, BLUEs, BLUPs, and H2", {
  df <- make_met_trial(hetero = FALSE)
  fit <- fit_aug_met(df, method = "two_stage", stage2_engine = "wls")

  expect_s3_class(fit, "aug_met")
  expect_equal(fit$envs, c("E1", "E2", "E3"))
  expect_equal(fit$traits, c("EY", "FPF"))

  r <- fit$results$EY
  expect_equal(r$method_used, "two_stage_wls")
  expect_equal(nrow(r$env_summary), 3L)
  expect_equal(nrow(r$means), 8L)
  expect_true(all(is.finite(r$means$blue)))
  expect_true(all(is.finite(r$means$blup)))

  # Top-ranked entry should be T6 (true genetic effect +9)
  expect_equal(r$means$trt[1L], "T6")
  expect_true(r$heritability$h2_generalized > 0.7 && r$heritability$h2_generalized <= 1)

  # Stage-1 exact SE check: for complete b=3, c=2, Var(test)/Var(check) = 4
  e1 <- r$env_means[r$env_means$env == "E1", ]
  chk_v <- e1$var_blue[e1$type == "Check"][1L]
  tst_v <- e1$var_blue[e1$type == "Test"][1L]
  expect_equal(tst_v / chk_v, 4, tolerance = 1e-10)

  # get_means works in both long and wide formats
  wide_blue <- get_means(fit, what = "blue", wide = TRUE)
  expect_equal(nrow(wide_blue), 8L)
  expect_equal(names(wide_blue), c("trt", "type", "EY", "FPF"))

  expect_invisible(print(fit))
  expect_invisible(summary(fit))
})

test_that("fit_aug_met detects heterogeneous error variances via Bartlett test", {
  df_het <- make_met_trial(hetero = TRUE)
  fit_het <- fit_aug_met(df_het, traits = "EY", stage2_engine = "wls")
  h <- fit_het$results$EY$heterogeneity

  expect_true(h$mse_ratio > 3)
  expect_true(isTRUE(h$heterogeneous))
})

test_that("fit_aug_met supports single-stage and two-stage lme4 when installed", {
  skip_if_not_installed("lme4")
  df <- make_met_trial(hetero = FALSE)

  fit_re2 <- fit_aug_met(df, traits = "EY", method = "two_stage", stage2_engine = "lme4")
  expect_equal(fit_re2$results$EY$method_used, "two_stage_lme4")
  expect_true(fit_re2$results$EY$heritability$h2_generalized > 0.7)

  fit_ss <- fit_aug_met(df, traits = "EY", method = "single_stage")
  expect_equal(fit_ss$results$EY$method_used, "single_stage_lme4")
  expect_equal(fit_ss$results$EY$means$trt[1L], "T6")
  expect_true(all(is.finite(fit_ss$results$EY$means$blup)))
})

test_that("fit_aug_met rejects single-environment data cleanly", {
  df1 <- make_met_trial()[1:12, ]
  expect_error(fit_aug_met(df1), "at least 2 environments")
})