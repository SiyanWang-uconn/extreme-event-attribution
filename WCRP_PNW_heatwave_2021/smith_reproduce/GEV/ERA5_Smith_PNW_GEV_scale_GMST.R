# Regional annual GEV: GMST in location and log scale.
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
baseline_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_MLE")
output_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_scale_GMST")
user_library <- "C:/Users/siyan/AppData/Local/R/win-library/4.5"
B <- 999L
seed <- 20261129L
if (dir.exists(user_library)) .libPaths(c(user_library, .libPaths()))
source(file.path(project_root, "Code/smith_reproduce/helpers/smith_pnw_gev.R"))
saved <- readRDS(file.path(baseline_dir, "smith_pnw_gev_mle.rds"))
settings <- saved$settings
metrics <- c("KS", "Cramer_von_Mises", "Anderson_Darling")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fit_scale <- function(y, g) {
  regression <- lm(y ~ g)
  scale0 <- sd(residuals(regression)) * sqrt(6) / pi
  location0 <- unname(coef(regression)) - c(0.5772157 * scale0, 0)
  starts <- lapply(settings$initial_shapes, function(shape) {
    tryCatch(ismev::gev.fit(y, ydat = matrix(g), mul = 1, sigl = 1,
      siglink = exp, muinit = location0, siginit = c(log(scale0), 0),
      shinit = shape, show = FALSE, maxit = settings$optimizer_maxit,
      reltol = 1e-10), error = function(e) NULL)
  })
  scores <- vapply(starts, function(f) {
    if (is.null(f) || f$conv != 0 || !is.finite(f$nllh) || f$nllh >= 1e6) return(Inf)
    f$nllh
  }, numeric(1))
  stopifnot(any(is.finite(scores)))
  starts[[which.min(scores)]]
}

pit_stats <- function(y, g, b) {
  mu <- b[1] + b[2] * g
  sigma <- exp(b[3] + b[4] * g)
  u <- exp(-exp(smith_gev_log_hazard(y, mu, sigma, b[5])))
  unlist(smith_gev_pit_gof(u, "")$statistics[metrics])
}

# Fit each saved training period and calibrate its own goodness-of-fit tests.
set.seed(seed)
results <- lapply(names(saved$fits), function(case) {
  base <- saved$fits[[case]]
  y <- base$data$txx
  g <- base$data$gmst - base$g0
  fit <- fit_scale(y, g)
  b <- fit$mle
  stopifnot(fit$nllh <= base$checked_nll + 1e-5)
  gf <- settings$g_factual - base$g0
  mu_f <- b[1] + b[2] * gf
  sigma_f <- exp(b[3] + b[4] * gf)
  endpoint <- if (b[5] < 0) mu_f - sigma_f / b[5] else Inf
  observed <- pit_stats(y, g, b)
  mu <- b[1] + b[2] * g
  sigma <- exp(b[3] + b[4] * g)
  simulated <- replicate(B, {
    z <- -log(-log(runif(length(y))))
    if (abs(b[5]) >= 1e-7) z <- expm1(b[5] * z) / b[5]
    sample_y <- mu + sigma * z
    pit_stats(sample_y, g, fit_scale(sample_y, g)$mle)
  })
  stopifnot(all(is.finite(simulated)))
  p <- (1 + rowSums(simulated >= observed)) / (1 + B)
  data.frame(case, n = length(y), baseline_nll = base$checked_nll, nll = fit$nllh,
    mu0 = b[1], mu_slope = b[2], log_scale0 = b[3], scale_slope = b[4],
    xi = b[5], endpoint, event = settings$observed_event_temperature_C,
    statistic = metrics, value = unname(observed), p = unname(p), B)
})
results <- do.call(rbind, results)
print(results)
write.csv(results, file.path(output_dir, "fit_and_gof.csv"), row.names = FALSE)
