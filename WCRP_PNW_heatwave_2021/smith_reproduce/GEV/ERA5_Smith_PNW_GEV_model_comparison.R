# ---- 1. Settings: annual TXx, location covariates, constant scale and shape ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
baseline_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_MLE")
output_dir <- file.path(project_root, "Results/ERA5_Smith_PNW_GEV_model_comparison")
cov_file <- file.path(project_root,
  "data/processed/pnw_covariates/pnw_covariates_annual_1950_2021.csv")
helper <- file.path(project_root, "Code/smith_reproduce/helpers/smith_pnw_gev.R")
user_library <- "C:/Users/siyan/AppData/Local/R/win-library/4.5"
B <- 999L
seed <- 20261129L
workers <- 6L
models <- list(M0 = "GMST", M1 = "GHG", M3 = c("GMST", "ENSO", "scPDSI"),
               M4 = c("GHG", "ENSO", "scPDSI"))
.libPaths(c(user_library, .libPaths()))
source(helper)
stopifnot(requireNamespace("ismev", quietly = TRUE))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Match the original MLE training sample and held-out event ----
base <- readRDS(file.path(baseline_dir, "smith_pnw_gev_mle.rds"))
settings <- base$settings
annual <- read.csv(file.path(baseline_dir, "annual_txx_and_coverage.csv"))
covs <- read.csv(cov_file)
stopifnot(!anyDuplicated(covs$year), identical(annual$year, 1950:2021))
cc <- covs[match(annual$year, covs$year), ]
predictors <- data.frame(GMST = annual$gmst, GHG = cc$wmghg_w_m2,
                         ENSO = cc$nino34_anomaly_c_jja, scPDSI = cc$scpdsi_pnw_jja)
train <- annual$year < 2021
y <- annual$txx[train]
event <- annual$txx[!train]
stopifnot(all(is.finite(as.matrix(predictors))), is.finite(event),
          max(abs(y - base$fits$exclude_2021$data$txx)) < 1e-10)
metrics <- c("KS", "Cramer_von_Mises", "Anderson_Darling")

# ---- 3. Multi-start MLE on centered predictors and PIT diagnostics ----
fit_location <- function(y, x) {
  reg <- lm.fit(cbind(1, x), y)
  s <- max(sd(reg$residuals) * sqrt(6) / pi, 0.1)
  start <- unname(reg$coefficients)
  start[1] <- start[1] - 0.5772157 * s
  fits <- lapply(settings$initial_shapes, function(h) {
    tryCatch(ismev::gev.fit(y, ydat = x, mul = seq_len(ncol(x)),
      muinit = start, siginit = s, shinit = h, show = FALSE,
      method = "Nelder-Mead", maxit = settings$optimizer_maxit, reltol = 1e-10),
      error = function(e) NULL)
  })
  nll <- vapply(fits, function(f) {
    if (is.null(f) || f$conv != 0 || !is.finite(f$nllh) || f$nllh >= 1e6 ||
        !all(is.finite(f$mle))) return(Inf)
    f$nllh
  }, numeric(1))
  # If all negative starts fail, retry the same sample near the Gumbel limit.
  # Direct optimization avoids inverting a singular Hessian during refits.
  if (!any(is.finite(nll))) {
    X <- cbind(1, x)
    objective <- function(b) {
      sc <- b[length(b) - 1]
      h <- b[length(b)]
      if (sc <= 0) return(1e6)
      z <- (y - drop(X %*% head(b, -2))) / sc
      if (any(1 + h * z <= 0)) return(1e6)
      a <- if (abs(h) < 1e-7) -z else -log1p(h * z) / h
      sum(log(sc) - (1 + h) * a + exp(a))
    }
    alt <- optim(c(start, s, 0), objective, method = "Nelder-Mead",
                 control = list(maxit = settings$optimizer_maxit, reltol = 1e-10))
    if (alt$convergence != 0 || alt$value >= 1e6) return(NULL)
    fits[[length(fits) + 1]] <- list(mle = alt$par)
    nll <- c(nll, alt$value)
  }
  b <- unname(fits[[which.min(nll)]]$mle)
  beta <- head(b, -2)
  mu <- drop(cbind(1, x) %*% beta)
  sigma <- b[length(b) - 1]
  xi <- b[length(b)]
  a <- smith_gev_log_hazard(y, mu, sigma, xi)
  check <- sum(log(sigma) - (1 + xi) * a + exp(a))
  stopifnot(is.finite(check), abs(check - min(nll)) < 1e-4)
  pit <- exp(-exp(a))
  stats <- unlist(smith_gev_pit_gof(pit, "")$statistics[metrics])
  list(beta = beta, mu = mu, sigma = sigma, xi = xi, nll = nll, stats = stats)
}

# ---- 4. Conditional 2021 upper endpoints ----
fits <- lapply(models, function(cols) {
  raw <- as.matrix(predictors[, cols, drop = FALSE])
  center <- colMeans(raw[train, , drop = FALSE])
  design <- sweep(raw, 2, center)
  x <- design[train, , drop = FALSE]
  f <- fit_location(y, x)
  stopifnot(!is.null(f))
  f$x <- x
  f$center <- center
  f$mu_event <- sum(c(1, design[!train, ]) * f$beta)
  f$endpoint <- if (f$xi < 0) f$mu_event - f$sigma / f$xi else Inf
  f
})
reference <- subset(read.csv(file.path(baseline_dir, "gof_bootstrap.csv")),
                    case == "exclude_2021")
stopifnot(max(abs(fits$M0$stats - reference$observed)) < 1e-4,
          abs(fits$M0$endpoint - 34.729883535839) < 0.001)
print(sapply(fits, function(f) c(xi = f$xi, endpoint = f$endpoint)))

# ---- 5. Fixed-design parametric bootstrap with refitting ----
# Use the same random uniforms for all models, independent of worker count.
set.seed(seed)
gumbel <- matrix(-log(-log(runif(length(y) * B))), nrow = length(y))
refit_one <- function(i, model_fit, draws) {
  f <- model_fit
  g <- draws[, i]
  z <- if (abs(f$xi) < 1e-7) g else expm1(f$xi * g) / f$xi
  refit <- fit_location(f$mu + f$sigma * z, f$x)
  if (is.null(refit)) return(c(KS = NA, Cramer_von_Mises = NA,
                               Anderson_Darling = NA, fallback = 1))
  c(refit$stats, fallback = length(refit$nll) > length(settings$initial_shapes))
}
bootstrap <- function() {
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("user_library", "fit_location", "settings",
    "metrics", "smith_gev_log_hazard", "smith_gev_pit_gof"))
  parallel::clusterEvalQ(cl, .libPaths(c(user_library, .libPaths())))
  lapply(fits, function(f) {
    sims <- parallel::parLapply(cl, seq_len(B), refit_one, model_fit = f, draws = gumbel)
    do.call(cbind, sims)
  })
}
simulated <- bootstrap()

# ---- 6. Compare calibrated tests and signed endpoint gaps ----
comparison <- do.call(rbind, lapply(names(fits), function(id) {
  f <- fits[[id]]
  sim <- simulated[[id]]
  ok <- is.finite(sim["KS", ])
  stopifnot(ncol(sim) == B, all(is.finite(sim[, ok])), any(ok))
  # Report successful-refit p-values and bounds over all failed draws.
  exceed <- rowSums(sim[metrics, ok, drop = FALSE] >= f$stats)
  p <- (1 + exceed) / (sum(ok) + 1)
  lower <- (1 + exceed) / (B + 1)
  upper <- lower + sum(!ok) / (B + 1)
  data.frame(model = id, B, fallback = sum(sim["fallback", ]), failed = sum(!ok),
    KS_low = lower[1], KS_high = upper[1], CvM_low = lower[2], CvM_high = upper[2],
    AD_low = lower[3], AD_high = upper[3],
    KS = f$stats[1], KS_p = p[1],
    CvM = f$stats[2], CvM_p = p[2], AD = f$stats[3], AD_p = p[3],
    mu_2021 = f$mu_event, sigma = f$sigma, xi = f$xi,
    upper_endpoint_C = f$endpoint, event_C = event,
    endpoint_minus_event_C = f$endpoint - event, row.names = NULL)
}))
print(comparison, digits = 5, row.names = FALSE)
write.csv(comparison, file.path(output_dir, "comparison.csv"), row.names = FALSE)
saveRDS(list(fits = fits, simulated = simulated, comparison = comparison,
             seed = seed, annual = cbind(annual, predictors)),
        file.path(output_dir, "model_comparison.rds"))
