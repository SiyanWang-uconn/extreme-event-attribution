# Q4. Uniformity across fixed-estimate conditional bootstraps.
# ---- 1. Configuration ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
root <- file.path(project_root, "Results/GEV_PIT_simulation")
out <- file.path(root, "stationary_nested_100")
ids <- 1:100
B <- 10000L
u <- (1:999) / 1000
fine <- (1:100000) / 100000
workers <- 4L
a <- readRDS(file.path(root, "stationary_A/simulation.rds"))
n <- a$n
path <- file.path(out, "draws", sprintf("outer_%03d.rds", ids))
stopifnot(all(file.exists(path)))
write_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)

# ---- 2. Per-outer CDF, upper tails, dependence and supplementary KS ----
# Right-closed bins. The inverse CDF grid is accurate to 0.00001.
cdf_bins <- function(x) {
  k <- ceiling(x * 100000)
  cumsum(tabulate(k, nbins = length(fine))) / length(x)
}
one_summary <- function(i) {
  d <- readRDS(path[i])
  ok <- is.finite(d$D)
  X <- d$U[ok, , drop = FALSE]
  stopifnot(identical(d$id, ids[i]), nrow(d$U) == B, ncol(X) == n,
            all(X > 0 & X < 1), all(d$fixed == a$params[ids[i], 1:3]))
  G <- cdf_bins(X)
  g <- G[seq_along(u) * 100]
  direct <- c(mean(X <= .01), mean(X <= .99), mean(X <= .999))
  stopifnot(max(abs(g[c(10, 990, 999)] - direct)) < 1e-12)
  Q <- vapply(c(.95, .99, .995, .999), function(t) mean(X > t), numeric(1))
  cc <- cor(X)
  D_obs <- max(abs(sort(a$samples$Estimated[ids[i], ]) - (seq_len(n) - .5)/n)) + .5/n
  k <- sum(d$D[ok] >= D_obs)
  row <- data.frame(id = d$id, mu = d$fixed[[1]], sigma = d$fixed[[2]], xi = d$fixed[[3]],
      valid = sum(ok), failed = sum(!ok), mean_PIT = mean(X), variance = var(c(X)),
      mean_r = mean(cc[upper.tri(cc)]), max_grid_gap = max(abs(g - u)),
      lower01 = g[10], upper95 = Q[1], upper99 = Q[2], upper995 = Q[3], upper999 = Q[4],
      D_obs, D95 = unname(quantile(d$D[ok], .95, type = 1)),
      p = (k + 1)/(1 + sum(ok)), p_low = (k + 1)/(B + 1),
      p_high = (k + 1 + sum(!ok))/(B + 1))
  list(row = row, G = G)
}
collect <- function() {
  if (workers == 1L) return(lapply(seq_along(ids), one_summary))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("path", "ids", "u", "fine", "B", "n", "a", "cdf_bins"))
  parallel::parLapply(cl, seq_along(ids), one_summary)
}
res <- collect()
tab <- do.call(rbind, lapply(res, "[[", "row"))
write_table(tab, "outer_summary.csv")
all_cdf <- do.call(cbind, lapply(res, "[[", "G"))
by_id <- all_cdf[seq_along(u) * 100, ]
colnames(by_id) <- paste0("outer_", ids)
write_table(data.frame(u, by_id), "cdf_by_outer.csv")
stopifnot(max(abs(by_id[, 1] - read.csv(file.path(root,
  "stationary_conditional/conditional_cdf.csv"))$G)) < 1e-10)
print(c(valid = sum(tab$valid), failed = sum(tab$failed), groups_with_failures = sum(tab$failed > 0),
        smallest_valid = min(tab$valid), zero_above999 = sum(tab$upper999 == 0)))
print(sapply(tab[, c("xi","mean_r","max_grid_gap","upper99","upper999","D95")],
             function(x) c(mean = mean(x), quantile(x, c(.05, .5, .95)))))

# ---- 3. Equal weight for each outer fit, including those with failed refits ----
# Retain the original 10,000-sample benchmark for the main figure, and provide
# an alternative showing exactly the first 100 samples as the two references.
Gbar <- rowMeans(all_cdf)
G <- rowMeans(by_id)
qbar <- fine[findInterval(u, Gbar, left.open = TRUE) + 1L]
bounds <- t(apply(by_id, 1, quantile, probs = c(.05, .95)))
conditional <- data.frame(u, G, lower = bounds[, 1], upper = bounds[, 2],
                          mcse = apply(by_id, 1, sd)/sqrt(length(ids)))
write_table(conditional, "conditional_average.csv")
make_curves <- function(rows) {
  true <- a$samples$True[rows, ]
  est <- a$samples$Estimated[rows, ]
  cdfs <- cbind(True = ecdf(true)(u), Estimated = ecdf(est)(u), Refitted = G)
  qq <- cbind(True = quantile(true, u, names = FALSE),
              Estimated = quantile(est, u, names = FALSE), Refitted = qbar)
  list(cdfs = cdfs, qq = qq, refs = length(rows))
}
main <- make_curves(seq_len(a$R))
matched <- make_curves(ids)
print(main$cdfs[c(10, 950, 990, 995, 999), ])
print(apply(abs(main$cdfs - u), 2, max))
metrics <- function(curves) {
  g <- curves$cdfs
  data.frame(reference_samples = curves$refs, method = colnames(g),
    maximum_grid_gap = apply(abs(g - u), 2, max),
    lower01 = g[10, ], upper95 = 1 - g[950, ], upper99 = 1 - g[990, ],
    upper995 = 1 - g[995, ], upper999 = 1 - g[999, ])
}
write_table(rbind(metrics(main), metrics(matched)), "uniformity_comparison.csv")
write_table(data.frame(u, main$cdfs, lo_ratio = (1 - bounds[, 2])/(1 - u),
                      hi_ratio = (1 - bounds[, 1])/(1 - u)), "plot_data.csv")

# ---- 4. Four panels with a shared legend and conditional spread ----
plot_four <- function(curves, band = TRUE, subtitle = NULL) {
  colors <- c("#526883", "#00756D", "#C04F1C")
  styles <- c(1, 1, 2)
  shade <- "#F9DDCB"
  ink <- "#173852"
  old <- par(mfrow = c(2, 2), mar = c(4, 4.7, 2.6, 1.6),
             oma = c(1.2, .4, 7, .4), las = 1, bty = "l",
             col.main = ink, fg = ink, col.axis = ink, col.lab = ink)
  on.exit(par(old))
  for (panel in 1:4) {
    ii <- if (panel == 4) which(u >= .95) else seq_along(u)
    x <- u[ii]
    yy <- switch(panel, curves$cdfs, curves$qq, 100 * (curves$cdfs - u),
                 (1 - curves$cdfs) / (1 - u))[ii, ]
    ribbon <- band && panel >= 3
    if (ribbon) {
      bb <- if (panel == 3) 100 * (bounds - u) else (1 - bounds)/(1 - u)
      bb <- bb[ii, ]
    }
    yr <- if (panel < 3) c(0, 1) else range(0, yy, if (ribbon) bb)
    if (panel == 4) yr <- range(yr, 1)
    plot(NA, xlim = range(x), ylim = yr, xlab = if (panel == 2)
      "Uniform quantile" else "PIT threshold u",
      ylab = c("P(PIT <= u)", "PIT quantile", "Difference (pp)",
               "P(PIT > u) / (1 - u)")[panel],
      main = c("A   Marginal CDF", "B   Uniform Q-Q plot",
               "C   CDF minus uniform (percentage points)",
               "D   Upper-tail probability relative to uniform")[panel])
    grid(col = "#E3E9EE")
    if (ribbon) polygon(c(x, rev(x)), c(bb[, 1], rev(bb[, 2])), col = shade, border = NA)
    if (panel <= 2) abline(0, 1, lty = 3) else abline(h = as.numeric(panel == 4), lty = 3)
    for (k in 1:3) lines(x, yy[, k], col = colors[k], lty = styles[k], lwd = 2.5)
  }
  mtext("Stationary GEV  |  PIT uniformity", outer = TRUE, side = 3,
        line = 5.2, font = 2, cex = 1.35, col = ink)
  if (is.null(subtitle)) subtitle <- sprintf(
    "n = %d   |   %s original reference samples   |   %d outer fits x %s bootstrap samples",
    n, format(curves$refs, big.mark = ","), length(ids), format(B, big.mark = ","))
  mtext(subtitle, outer = TRUE, side = 3, line = 3.65, cex = .91, col = ink)
  mtext(if (band) "Peach band in C and D: 5th to 95th percentiles across outer fits. Each fit gets equal weight."
        else "The fitted reference uses the original simulation. The bootstrap generator is held fixed.",
        outer = TRUE, side = 1, line = .05, cex = .86, col = ink)
  par(oma = rep(0, 4), mar = rep(0, 4), fig = c(0, 1, .877, .926), new = TRUE)
  plot.new()
  legend("center", c("True PIT", "Estimated PIT",
       if (band) "Refitted PIT (mean)" else "Refitted PIT", "Uniform reference"),
       col = c(colors, "#2F3541"), lty = c(styles, 3), lwd = c(3, 3, 3, 1.5),
       bty = "n", horiz = TRUE, cex = 1.2, text.col = ink)
}
save_figure <- function(name, curves, ...) {
  png(file.path(out, paste0(name, ".png")), width = 1920, height = 1460, res = 150)
  on.exit(dev.off())
  plot_four(curves, ...)
}
save_figure("PIT_nested", main)
save_figure("PIT_matched100", matched)
first <- main
first$cdfs[, 3] <- by_id[, 1]
first$qq[, 3] <- fine[findInterval(u, all_cdf[, 1], left.open = TRUE) + 1L]
save_figure("PIT_outer001", first, band = FALSE, subtitle = sprintf(
  "Original benchmark: 10,000 samples   |   Outer fit 1: fixed shape %.4f, %s refits",
  tab$xi[1], format(B, big.mark = ",")))
if (interactive()) plot_four(main)
