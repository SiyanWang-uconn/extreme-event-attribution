# Regional annual GEV predictor diagnostics. Run sections in RStudio.
# No GEV is fitted. All calculations use base R.

# ---- 1. Paths and configuration ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
gmst_file <- file.path(project_root, "data/processed/gmst_smoothed.csv")
covariate_file <- file.path(project_root,
  "data/processed/pnw_covariates/pnw_covariates_annual_1950_2021.csv")
output_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_covariate_diagnostics")
first_year <- 1950L
last_historical_year <- 2020L

# ---- 2. Align annual predictors by year and hold out 2021 ----
years <- seq.int(first_year, last_historical_year)
gmst <- read.csv(gmst_file)
covariates <- read.csv(covariate_file)
stopifnot(!anyDuplicated(gmst$year), !anyDuplicated(covariates$year))
annual <- covariates[match(years, covariates$year), ]
inputs <- data.frame(year = years,
  GMST = gmst$gmst[match(years, gmst$year)],
  GHG = annual$wmghg_w_m2,
  ENSO = annual$nino34_anomaly_c_jja,
  scPDSI = annual$scpdsi_pnw_jja)
stopifnot(ncol(inputs) == 5L, all(is.finite(as.matrix(inputs))))
x <- as.matrix(inputs[, -1])

# ---- 3. Pearson correlations before and after removing linear time trends ----
# Detrending is descriptive only. Keep the original predictors for VIF and kappa.
cor_raw <- cor(x)
detrended <- residuals(lm(x ~ years))
cor_detrended <- cor(detrended)
print(round(cor_raw, 3))
print(round(cor_detrended, 3))

# ---- 4. Compare the full design with each single warming predictor ----
# Standardize columns and omit the intercept for the singular value ratio.
# Each VIF uses the other predictors in the same design, with an intercept.
designs <- list(full = colnames(x),
  without_GHG = c("GMST", "ENSO", "scPDSI"),
  without_GMST = c("GHG", "ENSO", "scPDSI"))
diagnose <- function(design) {
  z <- scale(x[, designs[[design]], drop = FALSE])
  singular <- svd(z, nu = 0, nv = 0)$d
  condition_number <- max(singular) / min(singular)
  r2 <- vapply(seq_len(ncol(z)), function(j) {
    others <- z[, -j, drop = FALSE]
    summary(lm(z[, j] ~ others))$r.squared
  }, numeric(1))
  data.frame(design, predictor = colnames(z), auxiliary_R2 = r2,
             VIF = 1 / (1 - r2), condition_number)
}
diagnostics <- do.call(rbind, lapply(names(designs), diagnose))
print(diagnostics, digits = 4, row.names = FALSE)

# ---- 5. Save the exact inputs and diagnostic tables ----
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(inputs, file.path(output_dir, "annual_inputs.csv"), row.names = FALSE)
write.csv(cor_raw, file.path(output_dir, "correlation.csv"))
write.csv(cor_detrended, file.path(output_dir, "correlation_detrended.csv"))
write.csv(diagnostics, file.path(output_dir, "vif_condition_number.csv"), row.names = FALSE)
