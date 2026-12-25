set.seed(2026)

envs <- c("Env1", "Env2", "Env3")
checks <- paste0("CHK", 1:4)
tests <- sprintf("G%02d", 1:32)
all_g <- c(checks, tests)

g_ey <- stats::setNames(c(185, 205, 195, 215, stats::rnorm(32, 192, 24)), all_g)
g_by <- stats::setNames(g_ey * 2.35 + stats::rnorm(36, 40, 28), all_g)
g_fpf <- stats::setNames(c(48, 52, 50, 47, stats::rnorm(32, 50, 3.2)), all_g)
g_dm <- stats::setNames(g_fpf + 34 + stats::rnorm(36, 0, 2.5), all_g)
g_ppp <- stats::setNames(pmax(12, 28 + 0.08 * (g_ey - 190) + stats::rnorm(36, 0, 4.5)), all_g)
g_hsw <- stats::setNames(pmax(2.2, 4.1 + stats::rnorm(36, 0, 0.55)), all_g)

env_shift <- c(Env1 = 0, Env2 = 22, Env3 = -18)
err_scale <- c(Env1 = 1.0, Env2 = 1.15, Env3 = 2.4)

rows <- lapply(envs, function(ev) {
  t_ord <- sample(tests)
  ge_ey <- stats::setNames(stats::rnorm(36, 0, 10), all_g)
  blk_rows <- lapply(1:4, function(b) {
    t_blk <- t_ord[((b - 1L) * 8L + 1L):(b * 8L)]
    entries <- sample(c(checks, t_blk))
    b_eff <- (b - 2.5) * 7
    sc <- err_scale[ev]
    data.frame(
      Env = ev,
      Block = paste0("B", b),
      Genotype = entries,
      FPF = round(g_fpf[entries] + ifelse(ev == "Env3", -2.5, 0) + 0.3 * (b - 2.5) + stats::rnorm(12, 0, 0.9 * sc), 1),
      DM  = round(g_dm[entries]  + ifelse(ev == "Env3", -3.5, 0) + 0.4 * (b - 2.5) + stats::rnorm(12, 0, 1.1 * sc), 1),
      PPP = round(pmax(8, g_ppp[entries] + 0.12 * env_shift[ev] + 0.5 * (b - 2.5) + stats::rnorm(12, 0, 1.8 * sc)), 1),
      HSW = round(pmax(1.8, g_hsw[entries] + ifelse(ev == "Env2", 0.25, 0) + stats::rnorm(12, 0, 0.12 * sc)), 2),
      EY  = round(pmax(40, g_ey[entries] + env_shift[ev] + b_eff + ge_ey[entries] + stats::rnorm(12, 0, 5.5 * sc)), 1),
      BY  = round(pmax(120, g_by[entries] + 2.1 * env_shift[ev] + 2.0 * b_eff + 1.8 * ge_ey[entries] + stats::rnorm(12, 0, 13 * sc)), 1),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, blk_rows)
})

pulse_met <- do.call(rbind, rows)
rownames(pulse_met) <- NULL

usethis::proj_set(".")
usethis::use_data(pulse_met, overwrite = TRUE)
cat("Generated data/pulse_met.rda with", nrow(pulse_met), "rows and", ncol(pulse_met), "columns\n")
