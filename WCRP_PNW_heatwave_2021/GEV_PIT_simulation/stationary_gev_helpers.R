# Shared stationary GEV generator, PIT and numerical MLE.
q_gev <- function(u, b) {
  g <- -log(-log(u))
  z <- if (abs(b[3]) < 1e-9) g else expm1(b[3] * g) / b[3]
  b[1] + b[2] * z
}
log_t <- function(x, b) {
  z <- (x - b[1]) / b[2]
  if (abs(b[3]) < 1e-9) return(-z)
  -log1p(b[3] * z) / b[3]
}
pit <- function(x, b) exp(-exp(log_t(x, b)))
nll <- function(b, x) {
  if (b[2] <= 0 || b[3] <= -1 ||
      any(1 + b[3] * (x - b[1]) / b[2] <= 0)) return(1e20)
  a <- log_t(x, b)
  sum(log(b[2]) - (1 + b[3]) * a + exp(a))
}

# Standardize before optimization. Seek an interior local likelihood maximum
# on xi > -1. Flag near-boundary or unconverged estimates instead of clipping.
fit_gev <- function(x) {
  m <- mean(x)
  s <- sd(x)
  z <- (x - m) / s
  solve_start <- function(h) {
    init <- c(-0.35, max(0.9, -h * (max(z) + 0.35) + 0.05), h)
    f <- optim(init, nll, x = z, method = "Nelder-Mead",
               control = list(maxit = 2500, reltol = 1e-12))
    b <- f$par
    if (f$convergence != 0 || f$value >= 1e20 || b[3] <= -0.9999 ||
        abs(mean(exp(log_t(z, b))) - 1) > 0.001) return(NULL)
    list(b = c(m + s * b[1], s * b[2], b[3]), value = f$value)
  }
  a <- solve_start(-0.35)
  if (is.null(a)) a <- solve_start(0)
  if (is.null(a)) return(rep(NA_real_, 3))
  a$b
}
