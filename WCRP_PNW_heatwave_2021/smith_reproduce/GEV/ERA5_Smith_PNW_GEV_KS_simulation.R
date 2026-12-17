# Assess the false rejection rate of the fitted location-GMST PIT-KS test.
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
saved_fit_path <- file.path(project_root,
  "Results/ERA5_Smith_PNW_GEV_MLE/smith_pnw_gev_mle.rds")
helper_path <- file.path(project_root, "Code/smith_reproduce/helpers/smith_pnw_gev.R")
output_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_KS_simulation")
user_library <- "C:/Users/siyan/AppData/Local/R/win-library/4.5"
fit_case <- "exclude_2021"
outer_replicates <- 100L
bootstrap_replicates <- 99L
alpha <- 0.05
seed <- 20261202L

# Load the existing nonstationary fit and retain its annual GMST design.
if (dir.exists(user_library)) .libPaths(c(user_library, .libPaths()))
stopifnot(requireNamespace("ismev", quietly = TRUE))
source(helper_path)
saved <- readRDS(saved_fit_path)
generating_fit <- saved$fits[[fit_case]]
annual_data <- generating_fit$data
stopifnot(identical(as.integer(annual_data$year), 1950:2020))

simulate_annual_maxima <- function(model) {
  coefficients <- model$coef
  mu <- coefficients[1] + coefficients[2] * (model$data$gmst - model$g0)
  xi <- coefficients[4]
  gumbel <- -log(-log(runif(nrow(model$data))))
  standardized <- if (abs(xi) < 1e-7) gumbel else expm1(xi * gumbel) / xi
  sample_data <- model$data
  sample_data$txx <- mu + coefficients[3] * standardized
  sample_data
}

refit_location_gev <- function(sample_data) {
  withCallingHandlers(
    smith_gev_fit(sample_data, saved$settings$initial_shapes,
                  saved$settings$optimizer_maxit),
    warning = function(w) {
      # The existing Hessian warning does not affect the PIT or KS calculation.
      if (startsWith(conditionMessage(w), "Nonregular shape:")) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

ks_statistic <- function(model) smith_gev_gof(model, fit_case)$statistics$KS

fit_and_measure_ks <- function(sample_data) {
  tryCatch({
    model <- refit_location_gev(sample_data)
    statistic <- ks_statistic(model)
    stopifnot(is.finite(statistic))
    list(model = model, KS = statistic, error = "")
  }, error = function(e) list(model = NULL, KS = NA_real_, error = conditionMessage(e)))
}

# Outer samples measure test size. Inner samples calibrate each outer KS statistic.
set.seed(seed)
simulation <- data.frame(replicate = seq_len(outer_replicates),
                         KS = NA_real_, p_lower = 0, p_upper = 1,
                         failed_bootstraps = NA_integer_, fit_error = "")
for (i in simulation$replicate) {
  fitted <- fit_and_measure_ks(simulate_annual_maxima(generating_fit))
  simulation$fit_error[i] <- fitted$error
  if (is.null(fitted$model)) next

  bootstrap_ks <- replicate(bootstrap_replicates,
    fit_and_measure_ks(simulate_annual_maxima(fitted$model))$KS)
  failed <- sum(is.na(bootstrap_ks))
  exceed <- sum(bootstrap_ks >= fitted$KS, na.rm = TRUE)
  simulation$KS[i] <- fitted$KS
  simulation$failed_bootstraps[i] <- failed
  # Bound the p-value by counting failed fits first as zero and then as exceedances.
  simulation$p_lower[i] <- (1 + exceed) / (bootstrap_replicates + 1)
  simulation$p_upper[i] <- (1 + exceed + failed) / (bootstrap_replicates + 1)
}

# Bound the rejection rate without discarding fits that fail the likelihood check.
definite_rejections <- sum(simulation$p_upper <= alpha)
possible_rejections <- sum(simulation$p_lower <= alpha)
summary_table <- data.frame(
  fit_case, first_year = min(annual_data$year), last_year = max(annual_data$year),
  outer_replicates, bootstrap_replicates, seed, alpha,
  failed_outer_fits = sum(is.na(simulation$KS)),
  failed_bootstraps = sum(simulation$failed_bootstraps, na.rm = TRUE),
  definite_rejections, possible_rejections,
  rate_lower = definite_rejections / outer_replicates,
  rate_upper = possible_rejections / outer_replicates,
  mc_lower_95 = binom.test(definite_rejections, outer_replicates)$conf.int[1],
  mc_upper_95 = binom.test(possible_rejections, outer_replicates)$conf.int[2]
)
print(generating_fit$coef)
print(summary_table)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(simulation, file.path(output_dir, "simulation_p_values.csv"), row.names = FALSE)
write.csv(summary_table, file.path(output_dir, "simulation_summary.csv"), row.names = FALSE)
