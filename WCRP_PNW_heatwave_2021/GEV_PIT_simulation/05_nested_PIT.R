# Q4. Nested stationary bootstrap. Each row of the outer design fixes one MLE.
# ---- 1. Configuration ----
project_root <- "C:/Users/siyan/WCRP/wcrp_common_attribution_assessment"
code <- file.path(project_root, "Code/GEV_PIT_simulation")
root <- file.path(project_root, "Results/GEV_PIT_simulation")
out <- file.path(root, "stationary_nested_100")
outer_ids <- 1:100
B <- 10000L
seed <- 271828L
workers <- 8L
resume <- TRUE
source(file.path(code, "stationary_gev_helpers.R"))
dir.create(file.path(out, "draws"), recursive = TRUE, showWarnings = FALSE)

# ---- 2. Use the first 100 original samples in their saved order ----
a <- readRDS(file.path(root, "stationary_A/simulation.rds"))
n <- a$n
design <- a$params[outer_ids, 1:3, drop = FALSE]
stopifnot(n == 71L, all(is.finite(design)))
paths <- file.path(out, "draws", sprintf("outer_%03d.rds", outer_ids))
# Disjoint blocks of one random stream. The first block replicates study 03.
set.seed(seed)
streams <- vector("list", length(outer_ids))
for (i in seq_along(outer_ids)) {
  streams[[i]] <- .Random.seed
  invisible(runif(n * B))
}

# ---- 3. Independently refit each bootstrap sample and retain every PIT ----
one_outer <- function(i) {
  fixed <- design[i, ]
  path <- paths[i]
  if (resume && file.exists(path)) {
    old <- readRDS(path)
    stopifnot(identical(old$fixed, fixed), identical(old$stream, streams[[i]]),
              nrow(old$U) == B, ncol(old$U) == n)
    return(sum(is.finite(old$D)))
  }
  assign(".Random.seed", streams[[i]], envir = .GlobalEnv)
  draws <- matrix(runif(n * B), n, B)
  x <- q_gev(draws, fixed)
  U <- matrix(NA_real_, B, n)
  fits <- matrix(NA_real_, B, 3L)
  D <- rep(NA_real_, B)
  j <- seq_len(n)
  for (b in seq_len(B)) {
    fit <- fit_gev(x[, b])
    if (anyNA(fit)) next
    fits[b, ] <- fit
    U[b, ] <- pit(x[, b], fit)
    z <- sort.int(U[b, ], method = "quick")
    D[b] <- max(j / n - z, z - (j - 1) / n)
  }
  stopifnot(any(is.finite(D)), all(complete.cases(U) == is.finite(D)))
  saveRDS(list(id = outer_ids[i], fixed = fixed, stream = streams[[i]],
               U = U, estimates = fits, D = D), path, compress = FALSE)
  sum(is.finite(D))
}
run_nested <- function() {
  if (workers == 1L) return(lapply(seq_along(outer_ids), one_outer))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("B", "n", "design", "paths", "streams",
    "outer_ids", "resume", "fit_gev", "nll", "log_t", "pit", "q_gev"))
  parallel::parLapplyLB(cl, seq_along(outer_ids), one_outer, chunk.size = 1)
}
counts <- unlist(run_nested())
print(c(outer = length(counts), valid = sum(counts), failed = sum(B - counts)))
previous <- readRDS(file.path(root, "stationary_conditional/conditional_PIT.rds"))
stopifnot(max(abs(previous$U_star - readRDS(paths[1])$U)) < 1e-9)
