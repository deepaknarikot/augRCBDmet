test_that("as_aug_data maps fuzzy headers and auto-detects checks", {
  df <- data.frame(
    Blk = rep(1:3, each = 4),
    Accessions = c(
      "C1", "C2", "T1", "T2",
      "C1", "C2", "T3", "T4",
      "C1", "C2", "T5", "T6"
    ),
    FPF = c(45, 48, 42, 50, 46, 47, 44, 51, 45, 49, 43, 46),
    EY = c(12.1, 14.3, 11.0, 15.2, 12.5, 13.9, 10.8, 16.1, 11.9, 14.0, 13.4, 12.8)
  )

  aug <- as_aug_data(df)
  expect_s3_class(aug, "aug_data")
  expect_equal(aug$meta$design_type, "single")
  expect_equal(aug$meta$checks, c("C1", "C2"))
  expect_equal(aug$meta$n_tests, 6L)
  expect_equal(aug$meta$traits, c("FPF", "EY"))
})

test_that("as_aug_data scrubs dirty tokens, text numbers, and summary rows", {
  df <- data.frame(
    Block = c("B1", "B1", "B1", "B2", "B2", "B2", "Mean", NA),
    Genotype = c(" C1 ", "C2", "T1", "C1", "C2", "T2", "Grand Mean", "Footnote"),
    Yield = c("10.5", "11.2", "-", "10.8", "missing", "12.4", "11.0", NA),
    stringsAsFactors = FALSE
  )

  aug <- as_aug_data(df)
  expect_equal(aug$meta$n_rows, 6L)
  expect_equal(aug$meta$checks, c("C1", "C2"))
  expect_true(is.numeric(aug$data$Yield))
  expect_equal(sum(is.na(aug$data$Yield)), 2L)
  expect_true(length(aug$warnings) >= 2L)
})

test_that("as_aug_data handles multi-environment trials", {
  df <- data.frame(
    Year = rep(c("2020", "2021"), each = 8),
    Block = rep(rep(1:2, each = 4), 2),
    Entry = rep(c("C1", "C2", "T1", "T2", "C1", "C2", "T3", "T4"), 2),
    EY = seq(10, 25, length.out = 16)
  )

  aug <- as_aug_data(df)
  expect_equal(aug$meta$design_type, "multi")
  expect_equal(aug$meta$n_env, 2L)
  expect_equal(aug$meta$envs, c("2020", "2021"))
})

test_that("read_aug imports CSV files and prints cleanly", {
  tmp <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)

  df <- data.frame(
    Rep = rep(1:2, each = 4),
    Line = c("C1", "C2", "L1", "L2", "C1", "C2", "L3", "L4"),
    HSW = c(3.2, 3.8, 3.1, 4.0, 3.3, 3.7, 3.9, 3.5)
  )
  utils::write.csv(df, tmp, row.names = FALSE)

  aug <- read_aug(tmp)
  expect_s3_class(aug, "aug_data")
  expect_equal(aug$meta$n_rows, 8L)
  expect_invisible(print(aug))
})