# Simulation I: dependence and within-sample two-sided KS statistics.
# Run in order in RStudio after 01_stationary_PIT.R. No new model fits.
# ---- 1. Configuration and input ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
study_dir <- file.path(project_root, "Results/GEV_PIT_simulation/stationary_A")
input_file <- file.path(study_dir, "simulation.rds")
output_dir <- file.path(study_dir, "dependence_KS")
probs <- c(.5, .9, .95, .99)
d_grid <- seq(.02, .25, .0005)
cols <- c(True = "#526883", Estimated = "#00756D", Refitted = "#C04F1C")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
a <- readRDS(input_file)
n <- a$n
R <- a$R
labels <- names(cols)
stopifnot(identical(names(a$samples), labels), all(vapply(a$samples,
  function(x) all(dim(x) == c(R, n)) && all(rowSums(is.na(x)) %in% c(0, n)) &&
    all(x > 0 & x < 1, na.rm = TRUE), logical(1))))
save_table <- function(x, name) write.csv(x, file.path(output_dir, name), row.names = FALSE)

# ---- 2. Pairwise dependence across independent simulation rows ----
# Keep the original observation order. Sorted columns would be order statistics.
# Under exchangeability, Var(sum) = n Var(X) [1 + (n-1) rho].
corr_summary <- function(x, id, variable) {
  cc <- cor(x)
  entries <- cc[upper.tri(cc)]
  write.csv(cc, file.path(output_dir, paste0(variable, "_", id, ".csv")))
  data.frame(method = id, variable, rows = nrow(x), pairs = length(entries),
    mean_r = mean(entries), sd_r = sd(entries), min_r = min(entries),
    max_r = max(entries), variance_sum = var(rowSums(x)),
    exchangeable_r = (var(rowSums(x)) / (n * var(c(x))) - 1) / (n - 1))
}
valid <- lapply(a$samples, function(x) x[complete.cases(x), , drop = FALSE])
dependence <- do.call(rbind, lapply(labels, function(id) {
  x <- valid[[id]]
  rbind(corr_summary(x, id, "PIT"), corr_summary(-log(x), id, "neg_log_PIT"))
}))
print(dependence, digits = 5, row.names = FALSE)
save_table(dependence, "dependence.csv")

# ---- 3. Exact empirical distances per replicate, including both jump limits ----
j <- seq_len(n)
ks_distance <- function(x) {
  z <- sort.int(x, method = "quick")
  max(j / n - z, z - (j - 1) / n)
}
distances <- sapply(a$samples, function(x) {
  ok <- complete.cases(x)
  ans <- rep(NA_real_, R)
  ans[ok] <- apply(x[ok, , drop = FALSE], 1, ks_distance)
  # Verify against the base R statistic on a subset. Its p-value is unused.
  for (i in head(which(ok), 10L)) {
    check <- ks.test(x[i, ], "punif", exact = FALSE)$statistic
    stopifnot(abs(ans[i] - check) < 1e-12)
  }
  ans
})
save_table(data.frame(replicate = seq_len(R), distances), "ks_by_sample.csv")
# Binomial order-statistic intervals describe Monte Carlo error in each quantile.
critical <- do.call(rbind, lapply(labels, function(id) {
  d <- sort(distances[, id], na.last = NA)
  m <- length(d)
  data.frame(method = id, rows = m, mean_D = mean(d), sd_D = sd(d),
    quantile = probs, critical = d[ceiling(probs * m)],
    mc_low = d[pmax(1, qbinom(.025, m, probs))],
    mc_high = d[pmin(m, 1 + qbinom(.975, m, probs))])
}))
print(critical, digits = 5, row.names = FALSE)
save_table(critical, "ks_quantiles.csv")

# ---- 4. Compare unconditional laws on the same retained outer samples ----
paired <- distances[complete.cases(distances), , drop = FALSE]
cdf <- sapply(labels, function(id) ecdf(paired[, id])(d_grid))
delta <- cdf[, "Refitted"] - cdf[, "Estimated"]
se <- vapply(d_grid, function(u) sd((paired[, "Refitted"] <= u) -
    (paired[, "Estimated"] <= u)) / sqrt(nrow(paired)), numeric(1))
save_table(data.frame(d = d_grid, cdf, difference = delta, paired_mcse = se),
           "ks_cdf_paired.csv")
knots <- sort(unique(c(paired[, c("Estimated", "Refitted")])))
gap <- max(abs(ecdf(paired[, "Estimated"])(knots) - ecdf(paired[, "Refitted"])(knots)))
# Classical cutoff uses the exact finite-n one-sample continuous KS null.
# For d >= 1/n this ordered vector has D_plus = d and D_minus <= 1/n.
# Avoid ties at zero by interpolating to the first positive order statistic.
null_tail <- function(d) {
  k <- floor(n * d) + 1L
  z <- j / n - d
  z[seq_len(k)] <- seq_len(k) * z[k] / k
  stopifnot(abs(ks_distance(z) - d) < 1e-10)
  ks.test(z, "punif", exact = TRUE)$p.value
}
classical <- uniroot(function(d) null_tail(d) - .05,
                     c(1 / n, .5), tol = 1e-10)$root
rates <- colMeans(distances > classical, na.rm = TRUE)
save_table(data.frame(method = labels, classical_95 = classical,
  share_above_classical = rates, paired_rows = nrow(paired),
  paired_est_ref_ecdf_gap = gap), "reference_check.csv")
print(c(classical = classical, rates, paired_gap = gap))

# ---- 5. Figures ----
plot_dependence <- function() {
  old <- par(mfrow = c(1, 3), mar = c(3.5, 3.5, 3.8, 1), oma = c(3, 0, 3, 0),
             las = 1, col.main = "#183048", fg = "#33485B")
  on.exit(par(old))
  palette_r <- colorRampPalette(c("#004F72", "#FAFAF8", "#BD4B19"))(121)
  for (id in labels) {
    cc <- cor(valid[[id]])
    diag(cc) <- NA_real_
    image(seq_len(n), seq_len(n), cc, col = palette_r, zlim = c(-.06, .06),
          xlab = "Observation index", ylab = "", asp = 1, useRaster = TRUE)
    title(main = id, line = 1.8)
    mtext(sprintf("Mean off-diagonal r = %+.5f", mean(cc, na.rm = TRUE)), line = .35)
  }
  mtext("PIT correlations across independent samples", side = 3, outer = TRUE,
        font = 2, cex = 1.25, line = 1)
  mtext("Blue: negative     |     White: zero     |     Orange: positive       (-0.06 to +0.06, diagonal omitted)",
        side = 1, outer = TRUE, line = .8)
}
plot_ks <- function() {
  old <- par(mfrow = c(1, 2), mar = c(4.5, 4.7, 3, 1), oma = c(2, 0, 3, 0),
             las = 1, col.main = "#183048", fg = "#33485B", bty = "l")
  on.exit(par(old))
  for (zoom in c(FALSE, TRUE)) {
    plot(NA, xlim = if (zoom) c(.078, .122) else c(.02, .225),
         ylim = if (zoom) c(.8, 1) else c(0, 1),
         xlab = "Within-sample KS distance D", ylab = "Cumulative probability",
         main = if (zoom) "B   Fitted distributions near 95%" else "A   Sampling distributions")
    grid(col = "#E6EBEF")
    abline(h = .95, col = "#64748B", lty = 3)
    if (!zoom) abline(v = classical, lty = 3, col = cols[1])
    for (k in if (zoom) 2:3 else 1:3) {
      lines(ecdf(na.omit(distances[, k])), verticals = TRUE, do.points = FALSE,
            lty = c(1, 1, 2)[k], col = cols[k], lwd = 2)
      q <- critical$critical[critical$method == labels[k] & critical$quantile == .95]
      points(q, .95, col = cols[k], pch = c(16, 16, 17)[k], cex = 1.2)
    }
    if (!zoom) legend("bottomright", labels, col = cols, lwd = 2,
                      lty = c(1, 1, 2), bty = "n")
    if (zoom) legend("bottomright", sprintf("%s  %.5f", labels[2:3],
      critical$critical[critical$quantile == .95][2:3]), col = cols[2:3],
      pch = c(16, 17), bty = "n")
  }
  mtext("Two-sided KS distances  |  Stationary GEV", outer = TRUE, side = 3,
        line = .8, font = 2, cex = 1.25)
  mtext("Markers show empirical 95th percentiles. The vertical line is the classical 5% cutoff.",
        side = 1, outer = TRUE, line = .3)
}
for (name in c("dependence", "ks")) {
  draw <- if (name == "ks") plot_ks else plot_dependence
  png(file.path(output_dir, paste0(name, ".png")), width = 1920,
      height = if (name == "ks") 900 else 850, res = 150)
  draw()
  dev.off()
  if (interactive()) draw()
}
