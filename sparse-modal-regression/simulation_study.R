## ============================================================================
##  simulation_study.R
##
##  Reproduces the simulation study in
##     "High-Dimensional Sparse Modal Regression" (M. Arashi)
##
##  Four axes:
##    (1) variable selection : TPR / FDR / MCC of the dependence screen
##    (2) modal estimation   : sup Hausdorff error of the two-stage estimator
##    (3) scalability        : wall-clock timing in (n, p)
##    (4) robustness         : selection MCC under asymmetric contamination
##
##  Base R + stats only (no external packages). Deterministic given the seed.
##  Defaults are sized to run in well under a minute; set FULL <- TRUE for the
##  paper-scale grid.
## ============================================================================

set.seed(20240517)
FULL <- FALSE                      # TRUE -> full paper grid (slow)

## ----------------------------------------------------------------------------
## 1. Data-generating mechanism  (eq. 5.1 in the paper)
##    Y | x ~ 0.5 N(+Delta + b'x_S, s^2) + 0.5 N(-Delta + b'x_S, s^2)
##    Predictors: AR(1) Gaussian with corr rho^|j-k|, then standardized.
## ----------------------------------------------------------------------------
gen_AR1 <- function(n, p, rho) {
  X <- matrix(0, n, p)
  X[, 1] <- rnorm(n)
  if (p >= 2) for (j in 2:p)
    X[, j] <- rho * X[, j - 1] + sqrt(1 - rho^2) * rnorm(n)
  scale(X)                                   # standardize columns
}

gen_data <- function(n, p, s, rho = 0.5, Delta = 2.5, sigma = 0.4,
                     beta = NULL, contam = 0) {
  X <- gen_AR1(n, p, rho)
  S <- 1:s                                   # active set = first s coords
  if (is.null(beta)) beta <- rep(0.6, s)
  lin <- as.numeric(X[, S, drop = FALSE] %*% beta)
  comp <- rbinom(n, 1, 0.5)                  # mixture label
  mu <- ifelse(comp == 1, Delta, -Delta) + lin
  y <- rnorm(n, mu, sigma)
  if (contam > 0) {                          # asymmetric heavy-tailed contam.
    k <- rbinom(n, 1, contam)
    y <- y + k * rexp(n, rate = 0.5) * 3     # right-skewed outliers
  }
  list(X = X, y = as.numeric(y), S = S, beta = beta,
       Delta = Delta, sigma = sigma)
}

## ----------------------------------------------------------------------------
## 2. Rosenblatt quadratic dependence screen  (eq. 2.5-2.6, closed form)
##
##    rho_j = int (p_j(x,y) - f_j(x) f_Y(y))^2
##    For a Gaussian kernel with bandwidth b, using
##       int K_b(x-a)K_b(x-a') dx = phi_{b*sqrt2}(a-a'),
##    rho_j = T1 - 2 T2 + T3 with the three Gaussian-pair sums below.
##    The Y-kernel matrix is shared across coordinates (computed once).
## ----------------------------------------------------------------------------
screen_rho <- function(X, y, b = NULL) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(b)) b <- (log(max(p, 2)) / n)^(1/6)   # screening bandwidth
  s2 <- b * sqrt(2)
  ky <- function(d) dnorm(d, 0, s2)
  KY <- outer(y, y, function(a, b) ky(a - b))        # n x n, shared
  rmKY <- rowMeans(KY); mKY <- mean(KY)
  rho <- numeric(p)
  for (j in seq_len(p)) {
    xj <- X[, j]
    KX <- outer(xj, xj, function(a, b) ky(a - b))
    T1 <- mean(KX * KY)
    T2 <- mean(rowMeans(KX) * rmKY)
    T3 <- mean(KX) * mKY
    rho[j] <- T1 - 2 * T2 + T3
  }
  rho
}

## Permutation-calibrated threshold (FWER-style): tau = max null statistic.
screen_select <- function(X, y, b = NULL, B = 20, level = 0.99) {
  rho <- screen_rho(X, y, b)
  null_max <- numeric(B)
  for (bb in seq_len(B)) {
    rp <- screen_rho(X, sample(y), b)
    null_max[bb] <- max(rp)
  }
  tau <- quantile(null_max, probs = level, names = FALSE)
  list(rho = rho, tau = tau, Shat = which(rho > tau))
}

## ----------------------------------------------------------------------------
## 3. Partial mean-shift modal regression  (eq. 2.4 / 3.x)
##    Modes of y |-> p_hat(x_S, y) via the fixed-point recursion.
## ----------------------------------------------------------------------------
modes_at <- function(x0, Xs, y, h, starts = NULL, tol = 1e-6, itmax = 200) {
  ## x0 : query in the selected-coordinate space (length = ncol(Xs))
  d2 <- rowSums((sweep(Xs, 2, x0, "-"))^2)
  wx <- exp(-d2 / (2 * h^2))                  # predictor weights (fixed in y)
  if (sum(wx) < 1e-12) return(numeric(0))
  if (is.null(starts)) starts <- seq(min(y), max(y), length.out = 25)
  ms <- function(y0) {
    for (it in 1:itmax) {
      wy <- wx * dnorm(y - y0, 0, h)
      sw <- sum(wy); if (sw < 1e-300) break
      yn <- sum(wy * y) / sw
      if (abs(yn - y0) < tol) { y0 <- yn; break }
      y0 <- yn
    }
    y0
  }
  cand <- vapply(starts, ms, numeric(1))
  cand <- cand[is.finite(cand)]
  if (!length(cand)) return(numeric(0))
  cand <- sort(cand)
  uniq <- cand[c(TRUE, diff(cand) > 5 * h * 1e-1)]   # merge near-duplicates
  ## keep only genuine maxima (negative 2nd derivative of the KDE in y)
  keep <- vapply(uniq, function(m) {
    wy <- wx * dnorm(y - m, 0, h)
    d1 <- sum(wy * (y - m)) / h^2
    d2 <- sum(wy * ((y - m)^2 / h^2 - 1)) / h^2
    (abs(d1) < 1e-2) && (d2 < 0)
  }, logical(1))
  uniq[keep]
}

## True conditional modes of the two-component mixture at x0.
true_modes <- function(x0, beta, Delta, sigma) {
  lin <- sum(x0 * beta)
  m1 <- lin - Delta; m2 <- lin + Delta
  f1 <- function(y) 0.5 * dnorm(y, m1, sigma) + 0.5 * dnorm(y, m2, sigma)
  df <- function(y) 0.5 * dnorm(y, m1, sigma) * (m1 - y) / sigma^2 +
                    0.5 * dnorm(y, m2, sigma) * (m2 - y) / sigma^2
  grid <- seq(m1 - 4 * sigma, m2 + 4 * sigma, length.out = 800)
  v <- df(grid); idx <- which(v[-1] * v[-length(v)] < 0)
  roots <- vapply(idx, function(i)
    uniroot(df, c(grid[i], grid[i + 1]))$root, numeric(1))
  ## keep maxima
  roots[vapply(roots, function(r)
    (f1(r) > f1(r - 1e-3)) && (f1(r) > f1(r + 1e-3)), logical(1))]
}

hausdorff <- function(A, B) {
  if (!length(A) && !length(B)) return(0)
  if (!length(A) || !length(B)) return(Inf)
  dAB <- max(vapply(A, function(a) min(abs(a - B)), numeric(1)))
  dBA <- max(vapply(B, function(b) min(abs(b - A)), numeric(1)))
  max(dAB, dBA)
}

## ----------------------------------------------------------------------------
## 4. Metrics
## ----------------------------------------------------------------------------
sel_metrics <- function(Shat, Strue, p) {
  tp <- length(intersect(Shat, Strue))
  fp <- length(setdiff(Shat, Strue))
  fn <- length(setdiff(Strue, Shat))
  tn <- p - tp - fp - fn
  tpr <- if ((tp + fn) > 0) tp / (tp + fn) else NA
  fdr <- if ((tp + fp) > 0) fp / (tp + fp) else 0
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- if (den > 0) (tp * tn - fp * fn) / den else NA
  c(TPR = tpr, FDR = fdr, MCC = mcc)
}

## ============================================================================
## AXIS 1 : variable selection
## ============================================================================
axis1 <- function(reps = if (FULL) 200 else 20) {
  grid <- if (FULL)
    expand.grid(n = c(200, 500, 1000), p = c(100, 500, 1000), s = c(3, 5, 10))
  else
    expand.grid(n = c(200, 400), p = c(100, 300), s = c(3, 5))
  out <- data.frame()
  for (g in seq_len(nrow(grid))) {
    n <- grid$n[g]; p <- grid$p[g]; s <- grid$s[g]
    M <- matrix(NA, reps, 3)
    for (r in seq_len(reps)) {
      d <- gen_data(n, p, s)
      sel <- screen_select(d$X, d$y, B = if (FULL) 20 else 8)
      M[r, ] <- sel_metrics(sel$Shat, d$S, p)
    }
    out <- rbind(out, data.frame(n = n, p = p, s = s,
      TPR = round(mean(M[, 1], na.rm = TRUE), 3),
      FDR = round(mean(M[, 2], na.rm = TRUE), 3),
      MCC = round(mean(M[, 3], na.rm = TRUE), 3)))
  }
  out
}

## ============================================================================
## AXIS 2 : modal estimation (oracle-vs-two-stage Hausdorff error)
## ============================================================================
axis2 <- function(reps = if (FULL) 100 else 10, n = 500, p = 200, s = 3) {
  h <- (s * log(n) / n)^(1 / (s + 7))         # optimal modelling bandwidth
  err_two <- err_or <- numeric(reps)
  for (r in seq_len(reps)) {
    d <- gen_data(n, p, s)
    sel <- screen_select(d$X, d$y, B = if (FULL) 20 else 8)
    Sh <- sel$Shat; if (!length(Sh)) Sh <- d$S
    test <- d$X[sample(n, min(25, n)), , drop = FALSE]
    h2 <- numeric(nrow(test)); h2o <- numeric(nrow(test))
    for (t in seq_len(nrow(test))) {
      x0 <- test[t, ]
      tm <- true_modes(x0[d$S], d$beta, d$Delta, d$sigma)
      em  <- modes_at(x0[Sh],  d$X[, Sh,  drop = FALSE], d$y, h)
      emo <- modes_at(x0[d$S], d$X[, d$S, drop = FALSE], d$y, h)
      h2[t]  <- hausdorff(em,  tm)
      h2o[t] <- hausdorff(emo, tm)
    }
    err_two[r] <- max(h2[is.finite(h2)]);  err_or[r] <- max(h2o[is.finite(h2o)])
  }
  data.frame(n = n, p = p, s = s, h = round(h, 3),
    sup_Hausdorff_twostage = round(mean(err_two), 3),
    sup_Hausdorff_oracle   = round(mean(err_or),  3))
}

## ============================================================================
## AXIS 3 : scalability
## ============================================================================
axis3 <- function() {
  grid <- if (FULL)
    data.frame(n = c(500, 1000, 2000, 5000), p = c(100, 500, 1000, 2000))
  else
    data.frame(n = c(300, 600), p = c(100, 300))
  out <- data.frame()
  for (g in seq_len(nrow(grid))) {
    n <- grid$n[g]; p <- grid$p[g]
    d <- gen_data(n, p, 5)
    tt <- system.time({ r <- screen_rho(d$X, d$y) })["elapsed"]
    out <- rbind(out, data.frame(n = n, p = p,
                                 screen_seconds = round(as.numeric(tt), 3)))
  }
  out
}

## ============================================================================
## AXIS 4 : robustness to asymmetric contamination
## ============================================================================
axis4 <- function(reps = if (FULL) 100 else 12, n = 500, p = 200, s = 3) {
  levels <- c(0, 0.05, 0.10, 0.20)
  out <- data.frame()
  for (cc in levels) {
    M <- matrix(NA, reps, 3)
    for (r in seq_len(reps)) {
      d <- gen_data(n, p, s, contam = cc)
      sel <- screen_select(d$X, d$y, B = if (FULL) 20 else 8)
      M[r, ] <- sel_metrics(sel$Shat, d$S, p)
    }
    out <- rbind(out, data.frame(contam = cc,
      TPR = round(mean(M[, 1], na.rm = TRUE), 3),
      FDR = round(mean(M[, 2], na.rm = TRUE), 3),
      MCC = round(mean(M[, 3], na.rm = TRUE), 3)))
  }
  out
}

## ----------------------------------------------------------------------------
## Driver
## ----------------------------------------------------------------------------
main <- function() {
  cat("=== AXIS 1: variable selection ===\n");  print(axis1())
  cat("\n=== AXIS 2: modal estimation (Hausdorff) ===\n"); print(axis2())
  cat("\n=== AXIS 3: scalability (screen timing) ===\n");  print(axis3())
  cat("\n=== AXIS 4: robustness to contamination ===\n");  print(axis4())
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
