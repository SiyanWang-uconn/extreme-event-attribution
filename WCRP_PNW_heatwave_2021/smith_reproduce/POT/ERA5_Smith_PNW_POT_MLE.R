# Smith Section 0.6.2 PNW heatwave: MLE method reproduction with existing ERA5 data.
# Run numbered sections in RStudio. This file is not executed by its creation.
# New helper and output names keep all earlier project code and results separate.
# This stage implements MLE, not the paper's later Bayesian Table 0.2 analysis.

# ============================================================================
# 1. Paths, packages, and explicit reconstruction choices
# ============================================================================
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
source(file.path(project_root, "Code", "smith_reproduce", "helpers", "smith_pnw_pot.R"))
daily_file <- file.path(project_root, "outputs/pnw_heatwave", "ERA5_reference_daily_tmax.nc")
gmst_file <- file.path(project_root, "data/processed/gmst_smoothed.csv")
output_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_POT_MLE")
fit_start_year <- 1950L
fit_end_year <- 2020L
prediction_year <- 2021L
counterfactual_cooling_C <- 1.2
quantile_tau <- 0.90
threshold_harmonic_order <- 2L
# Run sections 1, 2 and 9 for the threshold study without writing results.
tau_grid <- c(0.85, 0.8625, 0.875, 0.8875, 0.90,
              0.9125, 0.925, 0.9375, 0.95, 0.975)
tau_gof_bootstrap_reps <- 9999L
tau_gof_seed <- 1204L
tau_n_cores <- 5L  # Five workers for ten thresholds. Set to 1L for serial runs.
tau_forward_stop_alpha <- 0.05


library(texmex)
# The paper's calendar description and numbered-day limits disagree.
# Default: reproduce its explicit PP limits, days 135-255 on a 365-day calendar
# (May 15-September 12). To use May 15-September 15 instead, choose "calendar".
window_mode <- "paper_doy"
season_first_day <- 135L
season_last_day <- 255L
season_first_date <- "05-15"
season_last_date <- "09-15"

# pp.fit parameterizes a full year using npy. Retain its 365-day convention and
# integrate predicted daily rates with 1/npy, including for the 2021 predictions.
# Do not replace the denominator by the number of peaks or multiply by EI again.
npy <- 365
optimizer_maxit <- 50000L
initial_shapes <- c(-0.2, -0.05, 0.1)
count_temperatures_C <- seq(30, 39, by = 0.5)
attribution_temperatures_C <- 34:39

smith_check_packages()
stopifnot(file.exists(daily_file), file.exists(gmst_file),
          fit_start_year < fit_end_year, fit_end_year < prediction_year,
          counterfactual_cooling_C > 0, npy > 0,
          length(initial_shapes) > 0, all(is.finite(initial_shapes)))

# ============================================================================
# 2. Read existing ERA5/GMST and audit the 1950-2020 fitting seasons
# ============================================================================
# Existing ERA5 and smoothed GMST are used as requested. They are not the exact
# KNMI regional series / historical GMST release used by Smith: numerical equality
# with the paper's endpoint estimates is not assumed or enforced.
daily <- smith_read_daily(daily_file)
gmst <- read.csv(gmst_file)
prepared <- smith_prepare(daily, gmst, fit_start_year, fit_end_year, window_mode,
                           season_first_day, season_last_day,
                           season_first_date, season_last_date)
fit_data <- prepared$data
coverage <- prepared$coverage
gmst_center <- prepared$gmst_center
coverage
#write.csv(coverage, file.path(output_dir, "fitting_season_coverage.csv"), row.names = FALSE)

# ============================================================================
# 3. Estimate the time-varying 0.90 threshold by quantile regression
# ============================================================================
# No 30 degC prefilter is used. The 30 degC levels are for count diagnostics.
# Threshold model: intercept + linear calendar-year trend + annual harmonics;
# the default also includes semiannual harmonics. These details are configurable
# because the paper does not publish the exact quantile-regression formula.
threshold_fit <- smith_threshold(fit_data, quantile_tau, threshold_harmonic_order)
fit_data$threshold_C <- threshold_fit$threshold
fit_data$exceeds <- fit_data$tx > fit_data$threshold_C
threshold_coefficients <- data.frame(
  term = names(stats::coef(threshold_fit$model)),
  estimate = unname(stats::coef(threshold_fit$model)))
threshold_coefficients

# ============================================================================
# 4. Ferro-Segers intervals declustering through texmex
# ============================================================================
# Pass daily thresholds directly to texmex and split clusters at year boundaries.
# Automatic intervals clustering replaces the earlier fixed three-day runs rule.
# Retain the highest actual TX in each cluster and discard nonpeak exceedances
# from the event term only. All observation days remain in the exposure integral.
declustered <- smith_decluster(fit_data, fit_data$threshold_C)
peaks <- declustered$peaks
extremal_index_summary <- declustered$summary
extremal_index_summary
peaks
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(peaks, file.path(output_dir, "declustered_peaks.csv"), row.names = FALSE)
write.csv(extremal_index_summary, file.path(output_dir, "extremal_index.csv"), row.names = FALSE)

# ============================================================================
# 5. Fit the paper's seasonal PP model using ismev::pp.fit
# ============================================================================
# mu = b0 + bG*(GMST-g0) + b1*sin1 + b2*cos1 + b3*sin2 + b4*cos2
# sigma = s0 + s1*sin1 + s2*cos1, with identity link and positive fitted values.
# xi is constant. All ten parameters are fitted jointly, not copied from old fits.
# The helper independently evaluates the same PP likelihood to check exposure.
model <- smith_fit_pp(fit_data, fit_data$threshold_C, peaks,
                       npy, optimizer_maxit, initial_shapes)
parameter_table <- data.frame(parameter = names(model$coef), estimate = unname(model$coef))
optimizer_audit <- model$audit
parameter_table
optimizer_audit

# ============================================================================
# 6. Compare observed and expected historical declustered exceedance counts
# ============================================================================
count_check <- smith_count_check(model, fit_data, fit_data$threshold_C,
                                 peaks, count_temperatures_C)
count_check
# Thresholds at which any fitted u(t)>x require below-threshold extrapolation
# and are flagged explicitly. Nested cumulative counts are correlated: the
# Pearson components are descriptive and are not assigned chi-square p-values.

# ============================================================================
# 7. Predict 2021 with observed GMST and with GMST reduced by 1.2 degC
# ============================================================================
projection <- smith_season(daily, window_mode, season_first_day, season_last_day,
                            season_first_date, season_last_date)
projection <- projection[projection$year == prediction_year, , drop = FALSE]
expected_days <- unique(coverage$expected_days)
stopifnot(length(expected_days) == 1L, nrow(projection) == expected_days,
          all(is.finite(projection$tx)))
g_factual <- gmst$gmst[gmst$year == prediction_year]
stopifnot(length(g_factual) == 1L, is.finite(g_factual))
factual <- projection
factual$gmst <- g_factual
factual <- smith_features(factual, gmst_center, fit_start_year)
counterfactual <- projection
counterfactual$gmst <- g_factual - counterfactual_cooling_C
counterfactual <- smith_features(counterfactual, gmst_center, fit_start_year)

# The 2021 data define an evaluation target only; they never enter fitting.
event_temperature_C <- max(projection$tx)
event_date <- projection$date[which.max(projection$tx)]
temperatures <- sort(unique(c(attribution_temperatures_C, event_temperature_C)))
results <- smith_attribution(model, factual, counterfactual, temperatures)
results$is_observed_2021_event <- abs(results$temperature_C - event_temperature_C) < 1e-8
results$gmst_factual <- g_factual
results$gmst_counterfactual <- g_factual - counterfactual_cooling_C
results$probability_basis <- "At least one cluster event above x in the selected season"
results

# Report daily and seasonal endpoints, not just an arbitrarily chosen summer day.
daily_parameters <- rbind(smith_daily_parameters(model, factual, "factual"),
                           smith_daily_parameters(model, counterfactual, "counterfactual"))
endpoint_summary <- aggregate(upper_endpoint_C ~ scenario, daily_parameters, max)
endpoint_summary
# Both probabilities may be zero above the fitted endpoints. Keep RR=NA in that
# case: do not replace 0/0 by an infinite RR or force the endpoint above 2021.
# Table 0.2 is Bayesian: these MLE outputs are not its posterior means/intervals.

# ============================================================================
# 8. Save only this stage's numerical results and inspectable intermediate data
# ============================================================================
settings <- list(
  daily_file = daily_file, gmst_file = gmst_file,
  source = "Smith Detection and Attribution, revised April 18 2025, Section 0.6.2",
  data_choice = "Existing regional ERA5 and existing smoothed GMST",
  fit_start_year = fit_start_year, fit_end_year = fit_end_year,
  prediction_year = prediction_year, counterfactual_cooling_C = counterfactual_cooling_C,
  window_mode = window_mode, season_first_day = season_first_day,
  season_last_day = season_last_day, season_first_date = season_first_date,
  season_last_date = season_last_date, quantile_tau = quantile_tau,
  threshold_harmonic_order = threshold_harmonic_order, npy = npy,
  gmst_center = gmst_center, optimizer_maxit = optimizer_maxit,
  initial_shapes = initial_shapes, event_temperature_C = event_temperature_C,
  event_date = event_date, inference = "MLE only; no bootstrap or MCMC")
write.csv(threshold_coefficients, file.path(output_dir, "threshold_coefficients.csv"), row.names = FALSE)
write.csv(fit_data, file.path(output_dir, "daily_thresholds_and_covariates.csv"), row.names = FALSE)
write.csv(parameter_table, file.path(output_dir, "pp_parameters.csv"), row.names = FALSE)
write.csv(optimizer_audit, file.path(output_dir, "optimizer_audit.csv"), row.names = FALSE)
write.csv(count_check, file.path(output_dir, "historical_count_check.csv"), row.names = FALSE)
write.csv(results, file.path(output_dir, "attribution_mle.csv"), row.names = FALSE)
write.csv(daily_parameters, file.path(output_dir, "prediction_daily_parameters.csv"), row.names = FALSE)
write.csv(endpoint_summary, file.path(output_dir, "prediction_endpoints.csv"), row.names = FALSE)
saveRDS(list(settings = settings, model = model, coverage = coverage,
             threshold_fit = threshold_fit, fit_data = fit_data, peaks = peaks,
             declustered = declustered, count_check = count_check,
             factual = factual, counterfactual = counterfactual, results = results,
             endpoint_summary = endpoint_summary),
        file.path(output_dir, "smith_pnw_pot_mle.rds"))

# ============================================================================
# 9. Compare conditional thresholds and assess the resulting peak processes
# ============================================================================
# Bhuyan et al. (2023), Section 3.1.1, DOI 10.1093/jrsssc/qlad080.
# Rearrange fitted quantiles on each observed day if the curves cross.
# Compare three combined GoF rules with magnitude-only ForwardStop in Section 9b.
# The bootstrap conditions on each threshold and simulates the fitted peak
# process. It does not regenerate daily temperatures or redo declustering.
stopifnot(length(tau_grid) > 1L, all(is.finite(tau_grid)),
          all(tau_grid > 0 & tau_grid < 1), all(diff(tau_grid) > 0),
          tau_gof_bootstrap_reps >= 1L)
tau_thresholds <- vapply(tau_grid, function(tau) {
  smith_threshold(fit_data, tau, threshold_harmonic_order)$threshold
}, numeric(nrow(fit_data)))
crossing_days <- apply(tau_thresholds, 1L, function(u) any(diff(u) < 0))
if (any(crossing_days)) {
  tau_thresholds[crossing_days, ] <-
    t(apply(tau_thresholds[crossing_days, , drop = FALSE], 1L, sort))
}
tau_crossing_days <- sum(crossing_days)
colnames(tau_thresholds) <- as.character(tau_grid)

fit_one_tau <- function(i, tau_streams) {
  # Assign streams by grid position so worker scheduling cannot change draws.
  assign(".Random.seed", tau_streams[[i]], envir = .GlobalEnv)
  message("Fitting and checking tau = ", tau_grid[i])
  u <- tau_thresholds[, i]
  tryCatch({
    clusters <- smith_decluster(fit_data, u)
    fit <- smith_fit_pp(fit_data, u, clusters$peaks, npy,
                        optimizer_maxit, initial_shapes)
    gof <- smith_pp_gof(fit, fit_data, u, clusters$peaks, tau_gof_bootstrap_reps)
    list(clusters = clusters, model = fit, gof = gof, error = NA_character_)
  }, error = function(e) list(error = conditionMessage(e)))
}

run_tau_grid <- function(workers) {
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L,
            workers == floor(workers))
  workers <- min(workers, length(tau_grid))
  message("Checking ", length(tau_grid), " thresholds with ", workers, " worker(s)")
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(tau_gof_seed, kind = "L'Ecuyer-CMRG")
  tau_streams <- vector("list", length(tau_grid))
  tau_streams[[1L]] <- .Random.seed
  for (i in seq_along(tau_grid)[-1L]) {
    tau_streams[[i]] <- parallel::nextRNGStream(tau_streams[[i - 1L]])
  }
  if (workers == 1L) {
    return(lapply(seq_along(tau_grid), fit_one_tau, tau_streams = tau_streams))
  }

  cl <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c(
    "project_root", "fit_data", "tau_grid", "tau_thresholds", "npy",
    "optimizer_maxit", "initial_shapes", "tau_gof_bootstrap_reps"
  ), envir = environment())
  parallel::clusterEvalQ(cl, {
    library(texmex)
    source(file.path(project_root, "Code", "smith_reproduce", "helpers",
                     "smith_pnw_pot.R"))
    NULL
  })
  parallel::parLapplyLB(cl, seq_along(tau_grid), fit_one_tau,
                        tau_streams = tau_streams, chunk.size = 1L)
}

tau_fits <- setNames(run_tau_grid(tau_n_cores), as.character(tau_grid))

tau_diagnostics <- do.call(rbind, lapply(seq_along(tau_grid), function(i) {
  z <- tau_fits[[i]]
  checks <- c("magnitude_AD", "annual_count", "daily_timing", "within_season_gap")
  data.frame(tau = tau_grid[i], check = checks,
             peaks = if (is.null(z$clusters)) NA_integer_ else nrow(z$clusters$peaks),
             xi = if (is.null(z$model)) NA_real_ else unname(z$model$coef["xi"]),
             gmst_slope = if (is.null(z$model)) NA_real_ else
               unname(z$model$coef["mu_gmst_centered"]),
             statistic = unname(z$gof$statistic[checks]) %||% NA_real_,
             p_lower = unname(z$gof$p_lower[checks]) %||% NA_real_,
             p_upper = unname(z$gof$p_upper[checks]) %||% NA_real_,
             failed_refits = z$gof$failed_refits %||% NA_integer_,
             error = z$error)
}))

# ============================================================================
# 9b. Compare ForwardStop selections without refitting
# ============================================================================
# To reuse a saved run, run Section 1, uncomment the load line, then run 9b and 10.
# load(file.path(output_dir, "tau_selection.RData"))
tau_selection <- forward_stop(tau_grid, tau_fits, tau_forward_stop_alpha)
tau_selected <- tau_selection$selected
tau_forward_stop <- tau_selection$details
tau_crossing_days
tau_diagnostics
tau_forward_stop
tau_selected

# ============================================================================
# 10. Save the completed threshold study from the current RStudio session
# ============================================================================
# Run after Section 9b. No models are refitted here.
tau_save_dir <- output_dir
tau_files <- c("tau_selection.RData", "tau_fits.rds", "tau_diagnostics.csv",
               "tau_selected.csv", "tau_forward_stop.csv")
if (any(file.exists(file.path(tau_save_dir, tau_files)))) {
  # Keep earlier runs intact and group the new files together.
  tau_save_dir <- file.path(output_dir, format(Sys.time(), "tau_%Y%m%d_%H%M%S"))
}
if (!dir.exists(tau_save_dir)) dir.create(tau_save_dir, recursive = TRUE)
stopifnot(dir.exists(tau_save_dir),
          !any(file.exists(file.path(tau_save_dir, tau_files))))

save(tau_fits, tau_diagnostics, tau_selected, tau_forward_stop, tau_thresholds, tau_grid,
     tau_crossing_days, tau_gof_bootstrap_reps, tau_gof_seed,
     tau_forward_stop_alpha,
     file = file.path(tau_save_dir, "tau_selection.RData"))
saveRDS(tau_fits, file.path(tau_save_dir, "tau_fits.rds"))
write.csv(tau_diagnostics, file.path(tau_save_dir, "tau_diagnostics.csv"),
          row.names = FALSE)
write.csv(tau_selected, file.path(tau_save_dir, "tau_selected.csv"),
          row.names = FALSE)
write.csv(tau_forward_stop, file.path(tau_save_dir, "tau_forward_stop.csv"),
          row.names = FALSE)
message("Saved tau selection results in: ", normalizePath(tau_save_dir))

