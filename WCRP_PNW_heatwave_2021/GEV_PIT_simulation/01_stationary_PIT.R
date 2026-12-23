# Q4, study A. Marginal PIT distributions for stationary GEV samples.
# Set project_root to your local repository path before running the sections in order in RStudio. Only base and recommended packages are used.

# ---- 1. Settings ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
output_dir <- file.path(project_root, "Results/GEV_PIT_simulation/stationary_A")
theta <- c(mu = 30, sigma = 1.7, xi = -0.45)
n <- 71L
R <- 10000L
seed <- 20261216L
workers <- 6L
grid <- (1:999) / 1000
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. GEV quantile, PIT and numerical likelihood ----
source(file.path(project_root, "Code/GEV_PIT_simulation/stationary_gev_helpers.R"))

# ---- 3. Independent outer samples, one independent bootstrap draw per fit ----
# This estimates the unconditional bootstrap marginal across generating fits.
# It does not estimate a conditional bootstrap CDF for one fixed data set.
set.seed(seed)
u <- matrix(runif(n * R), n, R)
v <- matrix(runif(n * R), n, R)
stopifnot(max(abs(pit(q_gev(u, theta), theta) - u)) < 1e-10)
one_pair <- function(i) {
  x <- q_gev(u[, i], theta)
  b <- fit_gev(x)
  if (anyNA(b)) return(rep(NA_real_, 6 + 2 * n))
  xb <- q_gev(v[, i], b)
  bb <- fit_gev(xb)
  pb <- if (anyNA(bb)) rep(NA_real_, n) else pit(xb, bb)
  c(b, bb, pit(x, b), pb)
}
run_pairs <- function() {
  if (workers == 1L) return(lapply(seq_len(R), one_pair))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("n", "theta", "u", "v", "fit_gev", "pit",
                                "nll", "log_t", "q_gev"))
  parallel::parLapply(cl, seq_len(R), one_pair)
}
raw <- do.call(rbind, run_pairs())
params <- raw[, 1:6]
colnames(params) <- c("mu", "sigma", "xi", "mu_star", "sigma_star", "xi_star")
samples <- list(True = t(u), Estimated = raw[, 6 + seq_len(n)],
                Refitted = raw[, 6 + n + seq_len(n)])
saveRDS(list(theta = theta, n = n, R = R, seed = seed, params = params,
             samples = samples), file.path(output_dir, "simulation.rds"))

# ---- 4. Marginal ECDF and Monte Carlo uncertainty ----
# Each independent replicate contributes a fraction, not 71 independent trials.
# Pointwise MCSE estimates use successful rows. Zero counts cannot resolve rare tails.
summarize_pit <- function(label) {
  x <- samples[[label]]
  x <- x[complete.cases(x), , drop = FALSE]
  stopifnot(all(x > 0 & x < 1))
  counts <- vapply(seq_len(nrow(x)), function(i)
    findInterval(grid, sort.int(x[i, ], method = "quick")), integer(length(grid)))
  cdf <- rowMeans(counts) / n
  se <- sqrt(pmax(0, rowMeans(counts^2) / n^2 - cdf^2) / (nrow(x) - 1))
  curve <- data.frame(method = label, u = grid, cdf, bias = cdf - grid, mcse = se)
  j <- which.max(abs(curve$bias))
  summary <- data.frame(method = label, successful = nrow(x), omitted = R - nrow(x),
    mean_PIT = mean(x), variance_PIT = var(c(x)),
    max_abs_grid_bias = abs(curve$bias[j]), at_u = grid[j],
    lower_01 = mean(x <= 0.01), upper_99 = mean(x > 0.99),
    upper_995 = mean(x > 0.995), upper_999 = mean(x > 0.999),
    variance_sum_neg_log = var(rowSums(-log(x))))
  list(summary = summary, curve = curve)
}
results <- lapply(names(samples), summarize_pit)
summary_table <- do.call(rbind, lapply(results, "[[", "summary"))
curves <- do.call(rbind, lapply(results, "[[", "curve"))
tails <- subset(curves, u %in% c(.001, .005, .01, .05, .95, .99, .995, .999))
tails$target <- round(pmin(tails$u, 1 - tails$u), 4)
tails$probability <- ifelse(tails$u < 0.5, tails$cdf, 1 - tails$cdf)
tails$ratio <- tails$probability / tails$target
print(summary_table, digits = 5)
print(subset(tails, u >= .99), digits = 5)
write.csv(summary_table, file.path(output_dir, "summary.csv"), row.names = FALSE)
write.csv(curves, file.path(output_dir, "cdf.csv"), row.names = FALSE)
write.csv(tails, file.path(output_dir, "tails.csv"), row.names = FALSE)

# ---- 5. Compare the marginal distribution and magnify upper-tail differences ----
plot_pit <- function() {
  cols <- c("#65758A", "#00756D", "#C04F1C")
  old <- par(mfrow = c(2, 2), mar = c(4.3, 4.6, 2.6, 1.2), oma = c(1, 0, 4, 0),
             las = 1, bty = "l", fg = "#26384A", col.main = "#183048")
  on.exit(par(old))
  for (panel in 1:4) {
    zoom <- panel == 4
    title <- c("A   Marginal CDF", "B   Uniform Q-Q plot",
               "C   CDF minus uniform (percentage points)",
               "D   Upper-tail probability relative to uniform")[panel]
    yr <- switch(panel, c(0, 1), c(0, 1), range(100 * curves$bias) * 1.2,
                 c(0, max(1.6, max(tails$ratio) * 1.1)))
    plot(NA, xlim = if (zoom) c(.95, .999) else c(0, 1), ylim = yr,
         xlab = if (panel == 2) "Uniform quantile" else "PIT threshold u",
         ylab = c("P(PIT <= u)", "PIT quantile", "Difference (pp)",
                  "P(PIT > u) / (1 - u)")[panel], main = title)
    grid(col = "#E6EBEF")
    if (panel <= 2) abline(0, 1, lty = 3) else abline(h = as.numeric(zoom), lty = 3)
    for (k in 1:3) {
      d <- results[[k]]$curve
      yy <- switch(panel, d$cdf, as.numeric(quantile(samples[[k]], grid, na.rm = TRUE)),
                   100 * d$bias, (1 - d$cdf) / (1 - grid))
      lines(grid, yy, col = cols[k], lwd = 2, lty = c(1, 1, 2)[k])
    }
    if (panel == 1) legend("topleft", names(samples), col = cols, lwd = 2,
                           lty = c(1, 1, 2), bty = "n", cex = .9)
  }
  mtext("Stationary GEV  |  Marginal PIT diagnostics", outer = TRUE,
        side = 3, line = 2, font = 2, cex = 1.3)
  mtext(sprintf("n = %d    |    %s samples    |    shape = %.2f    |    %d bootstrap fits omitted",
    n, format(R, big.mark = ","), theta[3], summary_table$omitted[3]),
    outer = TRUE, side = 3, line = .3, cex = .9)
}
png(file.path(output_dir, "PIT_diagnostics.png"), width = 1800, height = 1360, res = 150)
plot_pit()
dev.off()
if (interactive()) plot_pit()
