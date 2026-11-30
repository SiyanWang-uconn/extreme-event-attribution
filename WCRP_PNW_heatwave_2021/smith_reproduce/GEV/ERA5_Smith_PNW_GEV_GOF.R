# Parametric bootstrap for the two saved regional annual GEV fits.
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
result_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_MLE")
helper <- file.path(project_root, "Code/smith_reproduce/helpers/smith_pnw_gev.R")
B <- 999L
seed <- 20261129L
user_library <- "C:/Users/siyan/AppData/Local/R/win-library/4.5"
if (dir.exists(user_library)) .libPaths(c(user_library, .libPaths()))
stopifnot(requireNamespace("ismev", quietly = TRUE))
source(helper)
saved <- readRDS(file.path(result_dir, "smith_pnw_gev_mle.rds"))
reference <- read.csv(file.path(result_dir, "gof_statistics.csv"))
metrics <- c("KS", "Cramer_von_Mises", "Anderson_Darling")

# Fixed annual GMST design; simulate independent fitted GEV observations.
set.seed(seed)
results <- lapply(names(saved$fits), function(case) {
  model <- saved$fits[[case]]
  data <- model$data
  b <- model$coef
  mu <- b[1] + b[2] * (data$gmst - model$g0)
  observed <- unlist(smith_gev_gof(model, case)$statistics[metrics])
  original <- unlist(reference[reference$case == case, metrics])
  stopifnot(max(abs(observed - original)) < 1e-10)
  pit <- exp(-exp(smith_gev_log_hazard(data$txx, mu, b[3], b[4])))
  stopifnot(all(diff(data$year) == 1))
  lag1 <- cor(head(pit, -1), tail(pit, -1))
  simulated <- replicate(B, {
    gumbel <- -log(-log(runif(nrow(data))))
    z <- if (abs(b[4]) < 1e-7) gumbel else expm1(b[4] * gumbel) / b[4]
    data$txx <- mu + b[3] * z
    refit <- smith_gev_fit(data, saved$settings$initial_shapes,
                           saved$settings$optimizer_maxit)
    unlist(smith_gev_gof(refit, case)$statistics[metrics])
  })
  stopifnot(all(is.finite(simulated)))
  exceed <- rowSums(simulated >= observed)
  data.frame(case, years = length(pit), PIT_lag1 = lag1, statistic = metrics,
             observed = unname(observed), B, exceed, p = (1 + exceed) / (B + 1))
})
summary_table <- do.call(rbind, results)
print(summary_table)
write.csv(summary_table, file.path(result_dir, "gof_bootstrap.csv"), row.names = FALSE)
