# Q4 primary question: marginal uniformity and dependence for a fixed generating MLE.
# ---- 1. Settings and saved conditional refits ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
out <- file.path(project_root, "Results/GEV_PIT_simulation/stationary_conditional")
input <- file.path(out, "conditional_PIT.rds")
thresholds <- (1:999) / 1000
a <- readRDS(input)
u <- a$U_star[complete.cases(a$U_star), , drop = FALSE]
B <- nrow(u)
n <- ncol(u)
stopifnot(all(u > 0 & u < 1), B == a$result$successful)

# ---- 2. Use independent sample fractions for pointwise Monte Carlo errors ----
fraction <- vapply(seq_len(B), function(b)
  findInterval(thresholds, sort(u[b, ])) / n, numeric(length(thresholds)))
G <- rowMeans(fraction)
se <- sqrt(pmax(0, rowMeans(fraction^2) - G^2) / (B - 1))
cdf <- data.frame(u = thresholds, G, difference = G - thresholds, mcse = se)
write.csv(cdf, file.path(out, "conditional_cdf.csv"), row.names = FALSE)
selected <- c(.001, .01, .05, .5, .95, .99, .995, .999)
checks <- subset(cdf, u %in% selected)
checks$probability <- ifelse(checks$u > .5, 1 - checks$G, checks$G)
checks$target <- pmin(checks$u, 1 - checks$u)
checks$count <- round(checks$probability * B * n)
write.csv(checks, file.path(out, "conditional_tails.csv"), row.names = FALSE)
print(checks, digits = 6)
# The fixed first coordinate also gives one independent PIT per replicate.
cc <- cor(u)
idx <- which.max(abs(cdf$difference))
summary_pit <- data.frame(B, n, mean = mean(u), variance = var(c(u)),
  max_abs_grid_difference = abs(cdf$difference[idx]), at_u = thresholds[idx],
  mean_pairwise_r = mean(cc[upper.tri(cc)]), var_log_sum = var(rowSums(-log(u))),
  first_coordinate_mean = mean(u[, 1]), first_coordinate_gt99 = mean(u[, 1] > .99))
print(summary_pit)
write.csv(summary_pit, file.path(out, "conditional_uniformity.csv"), row.names = FALSE)

# ---- 3. Uniform reference, signed differences and upper-tail detail ----
plot_uniform <- function() {
  old <- par(mfrow = c(1, 3), mar = c(4, 4.4, 3, 1), oma = c(1, 0, 3, 0),
             las = 1, bty = "l", col.main = "#183048", fg = "#33485B")
  on.exit(par(old))
  x <- thresholds
  green <- "#00756D"
  orange <- "#B84713"
  plot(x, G, type = "l", lwd = 3, col = green, xlab = "PIT threshold u",
       ylab = "Cumulative probability", main = "A   Marginal CDF")
  abline(0, 1, lty = 2)
  legend("topleft", c("Refitted PIT", "Uniform"), col = c(green, "black"),
         lty = 1:2, lwd = 2, bty = "n")
  y <- 100 * (G - x)
  w <- 196 * se
  plot(x, y, type = "n", ylim = range(y - w, y + w), xlab = "PIT threshold u",
       ylab = "Percentage points", main = "B   CDF minus uniform")
  polygon(c(x, rev(x)), c(y - w, rev(y + w)), col = "#B6E0DB", border = NA)
  abline(h = 0, lty = 2)
  lines(x, y, col = green, lwd = 2)
  sel <- x >= .95
  plot(x[sel], ((1 - G) / (1 - x))[sel], type = "l", col = orange, lwd = 2,
       xlab = "PIT threshold u", ylab = "Observed / expected",
       main = "C   Upper-tail ratio")
  abline(h = 1, lty = 2)
  mtext(sprintf("Conditional refitted PIT  |  Fixed shape %.4f  |  %d samples of %d",
                a$fixed[3], B, n), side = 3, outer = TRUE, line = .8, font = 2)
  mtext("Shading in B: pointwise Monte Carlo uncertainty (+/- 1.96 SE).",
        side = 1, outer = TRUE, line = -.2, cex = .9)
}
png(file.path(out, "conditional_uniformity.png"), width = 1920, height = 780, res = 140)
plot_uniform()
dev.off()
if (interactive()) plot_uniform()
