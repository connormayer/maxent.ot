test_that("Basic monte_carlo_weights call returns data frame and uses predicted probabilities", {
  data_file <- system.file(
    "extdata", "sample_data_frame.csv", package = "maxent.ot"
  )
  tableaux_df <- read.csv(data_file)
  model <- optimize_weights(tableaux_df)
  pred_obj <- predict_probabilities(tableaux_df, model$weights)

  set.seed(42)
  mc_df <- monte_carlo_weights(pred_obj$predictions, 5)
  expect_true(is.data.frame(mc_df))
  expect_equal(nrow(mc_df), 5)
  expect_equal(colnames(mc_df), c("Constraint1", "Constraint2"))

  # Input2 has P(Output2-1) ~ 1 and P(Output2-2) ~ 0, so Constraint2 should
  # consistently receive a positive weight rather than dropping to 0 under
  # uniform sampling.
  expect_true(all(mc_df$Constraint2 > 1))

  # Also works when Harmony and MaxEnt columns are present
  pred_extra <- predict_probabilities(
    tableaux_df, model$weights, include_harmony = TRUE, include_maxent = TRUE
  )
  set.seed(42)
  mc_extra <- monte_carlo_weights(pred_extra$predictions, 3)
  expect_equal(colnames(mc_extra), c("Constraint1", "Constraint2"))
})

test_that("monte_carlo_weights applies mu and sigma arguments", {
  data_file <- system.file(
    "extdata", "sample_data_frame.csv", package = "maxent.ot"
  )
  tableaux_df <- read.csv(data_file)
  model <- optimize_weights(tableaux_df)
  pred_obj <- predict_probabilities(
    tableaux_df, model$weights, temperature = 2
  )

  set.seed(1)
  mc_scalar <- monte_carlo_weights(
    pred_obj$predictions, 3, mu = 5, sigma = 0.01
  )
  expect_true(all(abs(mc_scalar$Constraint1 - 5) < 0.05))
  expect_true(all(abs(mc_scalar$Constraint2 - 5) < 0.05))

  set.seed(1)
  mc_vector <- monte_carlo_weights(
    pred_obj$predictions, 3, mu = c(2, 7), sigma = c(0.01, 0.01)
  )
  expect_true(all(abs(mc_vector$Constraint1 - 2) < 0.05))
  expect_true(all(abs(mc_vector$Constraint2 - 7) < 0.05))

  expect_error(
    monte_carlo_weights(pred_obj$predictions, 2, mu = 1),
    "You must specify both constraint mus and sigmas, or neither."
  )
})

test_that("monte_carlo_weights applies bias_file argument", {
  data_file <- system.file(
    "extdata", "sample_data_frame.csv", package = "maxent.ot"
  )
  bias_csv <- system.file(
    "extdata", "sample_bias_data_frame.csv", package = "maxent.ot"
  )
  bias_otsoft <- system.file(
    "extdata", "sample_bias_file_otsoft.txt", package = "maxent.ot"
  )

  tableaux_df <- read.csv(data_file)
  bias_df <- read.csv(bias_csv)
  model <- optimize_weights(tableaux_df)
  pred_obj <- predict_probabilities(
    tableaux_df, model$weights, temperature = 2
  )

  set.seed(1)
  mc_unbiased <- monte_carlo_weights(pred_obj$predictions, 3)

  set.seed(1)
  mc_bias_df <- monte_carlo_weights(
    pred_obj$predictions, 3, bias_file = bias_df
  )

  set.seed(1)
  mc_bias_otsoft <- monte_carlo_weights(
    pred_obj$predictions, 3, bias_file = bias_otsoft
  )

  expect_equal(mc_bias_df, mc_bias_otsoft, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(mc_unbiased, mc_bias_df)))
  expect_true(all(mc_bias_df$Constraint1 < 10))
  expect_true(all(mc_bias_df$Constraint2 < 10))

  expect_warning(
    monte_carlo_weights(
      pred_obj$predictions, 1, bias_file = bias_df, mu = 5, sigma = 0.01
    ),
    "Both a bias file and bias arguments were provided"
  )
})

test_that("monte_carlo_weights forwards upper_bound, control_params, allow_negative_weights, and writes output_path", {
  data_file <- system.file(
    "extdata", "sample_data_frame.csv", package = "maxent.ot"
  )
  tableaux_df <- read.csv(data_file)
  model <- optimize_weights(tableaux_df)
  pred_obj <- predict_probabilities(
    tableaux_df, model$weights, temperature = 2
  )

  set.seed(1)
  mc_ub <- monte_carlo_weights(pred_obj$predictions, 3, upper_bound = 1)
  expect_true(all(mc_ub <= 1))

  set.seed(1)
  mc_neg <- monte_carlo_weights(
    pred_obj$predictions, 2,
    mu = -2, sigma = 0.01,
    allow_negative_weights = TRUE
  )
  expect_true(all(mc_neg < 0))

  set.seed(1)
  mc_default_ctrl <- monte_carlo_weights(pred_obj$predictions, 2)
  set.seed(1)
  mc_maxit1 <- monte_carlo_weights(
    pred_obj$predictions, 2, control_params = list(maxit = 1)
  )
  expect_false(isTRUE(all.equal(mc_default_ctrl, mc_maxit1)))

  tmp_out <- tempfile(fileext = ".csv")
  on.exit(unlink(tmp_out), add = TRUE)
  set.seed(1)
  mc_written <- monte_carlo_weights(
    pred_obj$predictions, 2, output_path = tmp_out
  )
  expect_true(file.exists(tmp_out))
  read_back <- read.csv(tmp_out)
  expect_equal(read_back, mc_written, tolerance = 1e-6)
})
