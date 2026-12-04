check_note2_results <- function(rds_path, csv_path, table10_path) {
  object <- readRDS(rds_path)
  result <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
  reference <- utils::read.csv(table10_path, stringsAsFactors = FALSE)
  levels <- c("0", "1-2", "3-4")
  scenarios <- c("Intermittent missingness", "Full-cohort extrapolative analysis")
  reference_columns <- c("Odds_Ratio", "OR_Exact_CI_Low", "OR_Exact_CI_High", "P_Value")
  interval_columns <- c("Odds_ratio", "CI_95_lower", "CI_95_upper", "P_value_unadjusted")
  numeric_row <- function(table, columns) as.numeric(unlist(table[columns], use.names = FALSE))
  same_numbers <- function(actual, expected) {
    all(is.finite(actual)) && all(abs(actual - expected) <= 1e-10 + 1e-8 * abs(expected))
  }
  stopifnot(
    identical(names(object$models), c("scenario_1", "scenario_2")),
    object$m == 50L, object$maxit == 20L, object$seed == 2504L,
    identical(object$icans_levels, levels),
    identical(result$Analysis, c("Original complete-case Supplementary Table 10", scenarios)),
    identical(result$Extrapolative, c(FALSE, FALSE, TRUE)),
    all(result$Multiplicity_adjustment == "None"),
    same_numbers(numeric_row(result[1, ], interval_columns),
                 numeric_row(reference, reference_columns)),
    identical(result$CI_method[1], reference$CI_Method),
    identical(as.character(result$Exact2x2_version[1]), as.character(reference$Exact2x2_Version)),
    all(result$CI_method[-1] == "Approximate Rubin pooled t interval with Barnard-Rubin degrees of freedom"),
    all(result$P_value_method[-1] == "Two-sided pooled Wald t test")
  )

  for (i in seq_along(object$models)) {
    model <- object$models[[i]]
    mids <- model$imputation
    patients <- model$patient_data
    outcome <- "ICANS_Grade_Range"
    original <- patients[[outcome]]
    observed <- !is.na(original)
    predictors <- c("IAC_presence", "Age_Group", "Sex", "CoStim",
                    if (i == 1L) "Study_Group")
    stopifnot(
      inherits(mids, "mids"), identical(model$predictors, predictors),
      identical(names(mids$data), c(outcome, predictors)),
      nrow(patients) == c(59L, 88L)[i],
      sum(observed) == 45L, sum(!observed) == c(14L, 43L)[i],
      !anyDuplicated(patients$Norm_Patient_Name),
      sum(patients$Study == "Haradvala_et_al") == c(0L, 29L)[i],
      all(is.na(original[patients$Study == "Haradvala_et_al"])),
      mids$m == 50L, mids$iteration == 20L, mids$seed == 2504L,
      identical(mids$method[[outcome]], "polr"),
      all(mids$method[predictors] == ""),
      all(mids$predictorMatrix[outcome, predictors] == 1L),
      identical(unname(mids$where), unname(is.na(mids$data))),
      !anyNA(mids$data[predictors])
    )
    fits <- lapply(seq_len(object$m), function(k) {
      completed <- mice::complete(mids, k)
      grade <- completed[[outcome]]
      stopifnot(
        nrow(completed) == nrow(patients), !anyNA(grade),
        identical(base::levels(grade), levels), is.ordered(grade),
        identical(as.character(grade[observed]), as.character(original[observed])),
        all(vapply(predictors, function(p) identical(completed[[p]], patients[[p]]), logical(1)))
      )
      use <- grade %in% c("1-2", "3-4")
      data <- data.frame(severe = grade[use] == "3-4",
                         exposure = factor(completed$IAC_presence[use], levels = c("No", "Yes")))
      fit <- stats::glm(severe ~ exposure, data = data, family = stats::binomial())
      stopifnot(fit$converged, stats::nobs(fit) == sum(grade != "0"), all(is.finite(stats::coef(fit))))
      c(n = stats::nobs(fit), df = stats::df.residual(fit),
        log_or = unname(stats::coef(fit)[["exposureYes"]]),
        variance = stats::vcov(fit)["exposureYes", "exposureYes"])
    })
    fits <- do.call(rbind, fits)
    row <- result[i + 1L, ]
    dfcom <- min(fits[, "df"])
    log_or <- mean(fits[, "log_or"])
    between <- (1 + 1 / object$m) * stats::var(fits[, "log_or"])
    total <- mean(fits[, "variance"]) + between
    fraction <- between / total
    df_obs <- (1 - fraction) * (dfcom + 1) * dfcom / (dfcom + 3)
    df <- 1 / (fraction^2 / (object$m - 1) + 1 / df_obs)
    se <- sqrt(total)
    bounds <- exp(log_or + c(-1, 1) * stats::qt(0.975, df) * se)
    p <- 2 * stats::pt(abs(log_or / se), df, lower.tail = FALSE)
    stopifnot(
      row$N_imputations == object$m, row$Dfcom == dfcom,
      row$Regression_N_min == min(fits[, "n"]), row$Regression_N_max == max(fits[, "n"]),
      same_numbers(numeric_row(row, c(interval_columns, "Pooled_df", "Pooled_log_OR_SE")),
                   c(exp(log_or), bounds, p, df, se))
    )
    events <- mids$loggedEvents
    fallback <- if (is.null(events)) 0L else sum(grepl("multinom", events$out, fixed = TRUE))
    cat(sprintf("PASS Note 2 %s: n=%d observed=%d missing=%d m=%d iterations=%d seed=%d dfcom=%d warnings=%d events=%d polr_fallbacks=%d\n",
                scenarios[i], nrow(patients), sum(observed), sum(!observed), object$m,
                mids$iteration, object$seed, dfcom, length(model$warnings),
                if (is.null(events)) 0L else nrow(events), fallback))
  }
  invisible(result)
}

run_note2_example <- function(repo_dir, output_dir) {
  work <- tempfile("note-2-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)

  # Create synthetic patient metadata with 45 observed outcomes and 43 missing.
  set.seed(351L)
  n <- 88L
  balanced <- function(x) sample(rep(x, length.out = n))
  study <- c(rep("Li_X_Cancer_Cell_letter_et_al", 29L), rep("Deng_et_al", 30L),
             rep("Haradvala_et_al", 29L))
  idx <- sample(seq_len(59L), 45L)
  grade <- rep(NA_character_, n)
  grade[idx] <- rep(c("3-4", "1-2", "0", "3-4", "1-2", "0"), c(13L, 3L, 8L, 5L, 7L, 9L))
  exposure <- balanced(c("No", "Yes"))
  exposure[idx] <- rep(c("Yes", "No"), c(24L, 21L))
  fixture <- data.frame(
    Norm_Patient_Name = sprintf("synthetic-%03d", seq_len(n)),
    ICANS_Grade_Range = grade, IAC_presence = exposure, Study = study,
    Age_Group = balanced(c("<40", "40-60", ">60")),
    Sex = balanced(c("F", "M")), CoStim = balanced(c("CD28", "4-1BB"))
  )
  utils::write.csv(fixture, file.path(work, "IAC_ICANS_data_for_multiple_imputation.csv"),
                   row.names = FALSE, na = "")
  reference <- file.path(output_dir, "table-10-exact-ci.csv")
  scripts <- file.path(repo_dir, "Article/3_Plotting/3.6_Supplementary/3.6.11_Supplementary_Notes/3.6.11.2_Supplementary_Note_2")
  run_script <- function(script, arguments) {
    log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
      c("--vanilla", shQuote(file.path(scripts, script)), "--project-dir", shQuote(work),
        "--output-dir", shQuote(work), arguments), stdout = TRUE, stderr = TRUE))
    cat(paste(log, collapse = "\n"), "\n")
    if (!is.null(attr(log, "status"))) stop("Note 2 script failed: ", script, call. = FALSE)
  }
  run_script("02_Impute_ICANS.R", character())
  run_script("03_Analyse_ICANS_Imputations.R", c("--table10-ci", shQuote(reference)))
  csv <- file.path(work, "Supplementary_Note_2_ICANS_Sensitivity_Results.csv")
  check_note2_results(file.path(work, "MI_imputation_models.RDS"), csv, reference)
  if (!file.copy(csv, file.path(output_dir, "note-2-icans.csv"), overwrite = TRUE)) {
    stop("Could not save the validated Note 2 smoke output", call. = FALSE)
  }
}
