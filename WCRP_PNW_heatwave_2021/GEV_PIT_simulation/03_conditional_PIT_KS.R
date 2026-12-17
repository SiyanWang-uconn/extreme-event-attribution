# Q4. Conditional bootstrap for one stationary GEV sample, using fitted PITs.
# ---- 1. Settings and saved reference simulations ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
root <- file.path(project_root, "Results/GEV_PIT_simulation")
study <- file.path(root, "stationary_A")
out <- file.path(root, "stationary_conditional")
sample_id <- 1L
B <- 10000L
seed <- 271828L
workers <- 6L
source(file.path(project_root, "Code/GEV_PIT_simulation/stationary_gev_helpers.R"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
a <- readRDS(file.path(study, "simulation.rds"))
ref <- read.csv(file.path(study, "dependence_KS/ks_by_sample.csv"))
n <- a$n

# ---- 2. Recover the first simulated sample and freeze its MLE ----
ks_uniform <- function(u) {
  stopifnot(all(is.finite(u)), all(u >= 0 & u <= 1))
  z <- sort(u)
  j <- seq_along(z)
  max(j / length(z) - z, z - (j - 1) / length(z))
}
x <- q_gev(a$samples$True[sample_id, ], a$theta)
fixed <- fit_gev(x)
observed_pit <- pit(x, fixed)
D_obs <- ks_uniform(observed_pit)
stopifnot(max(abs(fixed - a$params[sample_id, 1:3])) < 1e-7,
          max(abs(observed_pit - a$samples$Estimated[sample_id, ])) < 1e-7,
          abs(D_obs - ref$Estimated[sample_id]) < 1e-7)

# ---- 3. Every bootstrap sample comes from the same fixed MLE ----
set.seed(seed)
draws <- matrix(runif(B * n), n, B)
one_refit <- function(i) {
  xb <- q_gev(draws[, i], fixed)
  theta_star <- fit_gev(xb)
  if (anyNA(theta_star)) return(rep(NA_real_, n + 4))
  u_star <- pit(xb, theta_star)
  D_star <- ks_uniform(u_star)
  c(theta_star, D_star, u_star)
}
run_boot <- function() {
  if (workers == 1L) return(lapply(seq_len(B), one_refit))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("draws", "fixed", "n", "fit_gev", "pit", "log_t",
                                "q_gev", "ks_uniform", "nll"))
  parallel::parLapply(cl, seq_len(B), one_refit)
}
boot <- do.call(rbind, run_boot())
U_star <- boot[, 4 + seq_len(n)]
D_star <- boot[, 4]
ok <- is.finite(D_star)
stopifnot(sum(ok) > 0, all(complete.cases(U_star) == ok))
for (i in head(which(ok), 20)) {
  check <- ks.test(U_star[i, ], "punif", exact = FALSE)$statistic
  stopifnot(abs(check - D_star[i]) < 1e-12)
}

# ---- 4. Conditional critical value and right-tail probability ----
k <- sum(D_star[ok] >= D_obs)
p <- (1 + k) / (1 + sum(ok))
q95 <- function(z) unname(quantile(z, .95, type = 1, na.rm = TRUE))
laws <- list(True = ref$True, Estimated = ref$Estimated, Conditional = D_star[ok])
critical <- vapply(laws, q95, numeric(1))
result <- data.frame(sample_id, n, B, seed, mu = fixed[1], sigma = fixed[2],
  xi = fixed[3], D_obs, successful = sum(ok), failed = sum(!ok), k, p,
  p_lower = (1 + k) / (B + 1), p_upper = (1 + k + sum(!ok)) / (B + 1),
  mcse = sqrt(p * (1 - p) / sum(ok)), conditional_95 = critical[[3]])
print(result, digits = 7)
print(critical)
write.csv(result, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(data.frame(method = names(laws), q95 = critical),
          file.path(out, "critical_values.csv"), row.names = FALSE)
write.csv(data.frame(b = seq_len(B), mu = boot[, 1], sigma = boot[, 2],
                     xi = boot[, 3], D_star),
          file.path(out, "bootstrap_KS.csv"), row.names = FALSE)
saveRDS(list(result = result, x = x, fixed = fixed, observed_pit = observed_pit,
             U_star = U_star, D_star = D_star, estimates = boot[, 1:3]),
        file.path(out, "conditional_PIT.rds"))

# ---- 5. The PIT scale and the sampling distribution of its KS distance ----
draw_result <- function() {
  old <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(1, 0, 3, 0),
             las = 1, bty = "l", col.main = "#183048", fg = "#33485B")
  on.exit(par(old))
  cols <- c("#526883", "#00756D", "#C04F1C")
  plot(ecdf(observed_pit), verticals = TRUE, do.points = FALSE, col = cols[2],
       xlim = c(0, 1), lwd = 2, main = "A   Original sample",
       xlab = "Fitted PIT", ylab = "Empirical CDF")
  abline(0, 1, lty = 2)
  z <- sort(observed_pit)
  hi <- seq_len(n) / n
  ends <- c(hi, hi - 1/n)
  j <- which.max(abs(ends - rep(z, 2)))
  u <- rep(z, 2)[j]
  segments(u, u, u, ends[j], col = cols[3], lwd = 4)
  legend("topleft", c("PIT ECDF", "Uniform(0,1)", sprintf("D observed = %.5f", D_obs)),
         col = c(cols[2], "black", cols[3]), lty = c(1, 2, 1), lwd = c(2, 1, 4), bty = "n")
  plot(NA, xlim = c(0, max(unlist(laws), D_obs)), ylim = c(0, 1),
       xlab = "KS distance from uniform", ylab = "Cumulative probability",
       main = "B   Reference distributions")
  grid(col = "#E6EBEF")
  abline(v = D_obs, h = .95, lty = 3)
  for (i in 1:3) lines(ecdf(laws[[i]]), do.points = FALSE, verticals = TRUE,
                       col = cols[i], lwd = 2, lty = c(1, 1, 2)[i])
  points(critical, rep(.95, 3), pch = c(16, 16, 17), col = cols)
  points(D_obs, mean(laws[[3]] <= D_obs), pch = 19, col = cols[3])
  legend("bottomright", sprintf("%s  %.5f", names(laws), critical),
         col = cols, lwd = 2, lty = c(1, 1, 2), title = "95th percentiles", bty = "n")
  mtext(sprintf("Fixed MLE  |  Sample %d  |  %d successful refits  |  p = %.4f",
                sample_id, sum(ok), p), outer = TRUE, side = 3, line = 1, font = 2)
}
png(file.path(out, "conditional_KS.png"), width = 1800, height = 900, res = 150)
draw_result()
dev.off()
if (interactive()) draw_result()
