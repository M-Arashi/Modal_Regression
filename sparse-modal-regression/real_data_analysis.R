## ============================================================================
##  real_data_analysis.R
##
##  Sparse modal regression pipeline for the two genomics applications in
##     "High-Dimensional Sparse Modal Regression" (M. Arashi)
##
##    (A) GENDEP antidepressant pharmacogenomics  (Uher et al., 2010)
##        response heterogeneity -> variants defining modal response strata
##    (B) TCGA high-grade serous ovarian carcinoma (TCGA, 2011)
##        bimodal "switch-like" genes -> modal expression strata with
##        separated survival
##
##  Both datasets are access-controlled. Point the loaders at the providers'
##  standard matrices to reproduce the analysis on real data; otherwise the
##  script runs end-to-end on synthetic surrogates calibrated to the documented
##  structure (bimodal expression, response heterogeneity).  Base R only.
##
##  Pipeline:  standardize -> dependence screen (rho_j) -> select
##             -> partial mean-shift modal regression -> modal strata
##             -> downstream separation (survival / response by genotype).
## ============================================================================

set.seed(20240517)

## ---------------------------------------------------------------------------
## 0. Core routines (self-contained; identical to simulation_study.R)
## ---------------------------------------------------------------------------
screen_rho <- function(X, y, b = NULL) {
  n <- nrow(X); p <- ncol(X)
  if (is.null(b)) b <- (log(max(p, 2)) / n)^(1/6)
  s2 <- b * sqrt(2)
  ky <- function(d) dnorm(d, 0, s2)
  KY <- outer(y, y, function(u, v) ky(u - v))
  rmKY <- rowMeans(KY); mKY <- mean(KY)
  rho <- numeric(p)
  for (j in seq_len(p)) {
    xj <- X[, j]; KX <- outer(xj, xj, function(u, v) ky(u - v))
    rho[j] <- mean(KX * KY) - 2 * mean(rowMeans(KX) * rmKY) + mean(KX) * mKY
  }
  rho
}

screen_select <- function(X, y, b = NULL, B = 20, level = 0.99) {
  rho <- screen_rho(X, y, b)
  null_max <- replicate(B, max(screen_rho(X, sample(y), b)))
  tau <- quantile(null_max, probs = level, names = FALSE)
  list(rho = rho, tau = tau, Shat = which(rho > tau),
       order = order(rho, decreasing = TRUE))
}

## modes of y |-> p_hat(x_S, y); set Xs=NULL for an unconditional 1-D mode scan
modes_at <- function(x0, Xs, y, h, starts = NULL, tol = 1e-6, itmax = 300) {
  if (is.null(Xs)) wx <- rep(1, length(y))
  else {
    d2 <- rowSums((sweep(Xs, 2, x0, "-"))^2); wx <- exp(-d2 / (2 * h^2))
  }
  if (sum(wx) < 1e-12) return(numeric(0))
  if (is.null(starts)) starts <- seq(min(y), max(y), length.out = 30)
  ms <- function(y0) {
    for (it in 1:itmax) {
      wy <- wx * dnorm(y - y0, 0, h); sw <- sum(wy)
      if (sw < 1e-300) break
      yn <- sum(wy * y) / sw; if (abs(yn - y0) < tol) { y0 <- yn; break }
      y0 <- yn
    }
    y0
  }
  cand <- sort(vapply(starts, ms, numeric(1)))
  cand <- cand[is.finite(cand)]; if (!length(cand)) return(numeric(0))
  uniq <- cand[c(TRUE, diff(cand) > 0.5 * h)]
  keep <- vapply(uniq, function(m) {
    wy <- wx * dnorm(y - m, 0, h)
    d1 <- sum(wy * (y - m)) / h^2
    d2 <- sum(wy * ((y - m)^2 / h^2 - 1)) / h^2
    (abs(d1) < 1e-2) && (d2 < 0)
  }, logical(1))
  uniq[keep]
}

## ---------------------------------------------------------------------------
## 1. Kaplan-Meier and log-rank test (base R, no 'survival' dependency)
## ---------------------------------------------------------------------------
km_curve <- function(time, status) {
  o <- order(time); time <- time[o]; status <- status[o]
  ut <- sort(unique(time[status == 1])); S <- 1; tt <- 0; ss <- 1
  for (u in ut) {
    d <- sum(time == u & status == 1); atrisk <- sum(time >= u)
    S <- S * (1 - d / atrisk); tt <- c(tt, u); ss <- c(ss, S)
  }
  list(time = tt, surv = ss)
}

logrank <- function(time, status, group) {
  g <- unique(group); stopifnot(length(g) == 2)
  ut <- sort(unique(time[status == 1]))
  O1 <- E1 <- V <- 0
  for (u in ut) {
    atrisk <- time >= u
    n_r <- sum(atrisk); n1 <- sum(atrisk & group == g[1])
    d <- sum(time == u & status == 1); d1 <- sum(time == u & status == 1 & group == g[1])
    E1 <- E1 + d * n1 / n_r; O1 <- O1 + d1
    if (n_r > 1) V <- V + d * (n1 / n_r) * (1 - n1 / n_r) * (n_r - d) / (n_r - 1)
  }
  chisq <- (O1 - E1)^2 / V
  list(chisq = chisq, p = pchisq(chisq, df = 1, lower.tail = FALSE),
       O1 = O1, E1 = E1)
}

## ---------------------------------------------------------------------------
## 2. Data loaders  (real file path -> use it; else synthetic surrogate)
## ---------------------------------------------------------------------------

## (B) TCGA surrogate: p genes, a few "modal genes" bimodal in expression whose
##     high/low state drives survival; the rest are unimodal nulls.  n = 489.
load_tcga <- function(path = Sys.getenv("TCGA_PATH", ""),
                      n = 489, p = 400, n_modal = 4) {
  if (nzchar(path) && file.exists(path)) {
    obj <- readRDS(path)                # expects list(expr = n x p, time, status)
    return(obj)
  }
  message("[TCGA] no data file; using calibrated synthetic surrogate.")
  expr <- matrix(rnorm(n * p, 8, 1.2), n, p)        # null genes: unimodal
  modal_idx <- 1:n_modal
  state <- matrix(0L, n, n_modal)
  for (k in seq_len(n_modal)) {
    z <- rbinom(n, 1, 0.42)                          # high-expression subgroup
    expr[, k] <- ifelse(z == 1, rnorm(n, 10.6, 0.55), rnorm(n, 7.4, 0.6))
    state[, k] <- z
  }
  ## survival driven by the modal states (high expression -> worse prognosis)
  lp <- rowSums(state) * 0.45
  med_lo <- 58; haz <- (log(2) / med_lo) * exp(lp)
  Ttrue <- rexp(n, haz)
  Cens  <- rexp(n, log(2) / 70)
  time <- pmin(Ttrue, Cens); status <- as.integer(Ttrue <= Cens)
  list(expr = expr, time = time, status = status,
       modal_idx = modal_idx, state = state)
}

## (A) GENDEP surrogate: p SNPs (genotypes 0/1/2), a few causal SNPs where
##     carriers show bimodal response; nulls have homogeneous response. n = 706.
load_gendep <- function(path = Sys.getenv("GENDEP_PATH", ""),
                        n = 706, p = 500, n_causal = 5, maf = 0.3) {
  if (nzchar(path) && file.exists(path)) {
    obj <- readRDS(path)                # expects list(geno = n x p, resp)
    return(obj)
  }
  message("[GENDEP] no data file; using calibrated synthetic surrogate.")
  geno <- matrix(rbinom(n * p, 2, maf), n, p)        # 0/1/2 genotypes
  resp <- rnorm(n, 0, 1)                              # baseline response
  causal_idx <- 1:n_causal
  for (j in causal_idx) {
    carrier <- geno[, j] >= 1
    ## carriers split into responder / non-responder modes (bimodal),
    ## with nearly equal subgroup means -> invisible to a mean test
    sub <- rbinom(n, 1, 0.5)
    resp[carrier] <- ifelse(sub[carrier] == 1,
                            rnorm(sum(carrier),  2.2, 0.5),
                            rnorm(sum(carrier), -2.2, 0.5))
  }
  list(geno = geno, resp = resp, causal_idx = causal_idx)
}

## ---------------------------------------------------------------------------
## 3. Analyses
## ---------------------------------------------------------------------------
analyze_tcga <- function(top = 10, B = 15) {
  d <- load_tcga()
  X <- scale(d$expr); y <- as.numeric(scale(log(d$time + 1)))
  cat(sprintf("[TCGA] n=%d, p=%d ; screening for modal survival genes...\n",
              nrow(X), ncol(X)))
  sel <- screen_select(X, y, B = B)
  cat("  selected genes (index):", paste(sort(sel$Shat), collapse = ", "),
      "\n  (planted modal genes:", paste(d$modal_idx, collapse = ", "), ")\n")
  ## take the top-ranked selected gene; split into modal expression strata
  jstar <- sel$order[1]
  h <- 1.06 * sd(d$expr[, jstar]) * nrow(X)^(-1/5)    # 1-D rule of thumb
  m <- modes_at(NULL, NULL, d$expr[, jstar], h)
  cat(sprintf("  top gene %d: %d expression mode(s) at %s\n",
              jstar, length(m), paste(round(m, 2), collapse = ", ")))
  if (length(m) >= 2) {
    cut <- mean(sort(m)[1:2])
    stratum <- ifelse(d$expr[, jstar] > cut, "high", "low")
    lr <- logrank(d$time, d$status, stratum)
    cat(sprintf("  modal strata survival: log-rank chi-sq=%.2f, p=%.3g\n",
                lr$chisq, lr$p))
    km_lo <- km_curve(d$time[stratum == "low"],  d$status[stratum == "low"])
    km_hi <- km_curve(d$time[stratum == "high"], d$status[stratum == "high"])
    invisible(list(sel = sel, jstar = jstar, modes = m, logrank = lr,
                   km_low = km_lo, km_high = km_hi))
  } else invisible(list(sel = sel, jstar = jstar, modes = m))
}

analyze_gendep <- function(B = 15) {
  d <- load_gendep()
  X <- scale(d$geno); y <- as.numeric(scale(d$resp))
  cat(sprintf("[GENDEP] n=%d, p=%d ; screening for modal response SNPs...\n",
              nrow(X), ncol(X)))
  sel <- screen_select(X, y, B = B)
  cat("  selected SNPs (index):", paste(sort(sel$Shat), collapse = ", "),
      "\n  (planted causal SNPs:", paste(d$causal_idx, collapse = ", "), ")\n")
  ## benchmark: marginal mean test (linear regression t-stat) on the SAME SNPs
  mean_p <- apply(d$geno, 2, function(g) {
    if (sd(g) == 0) return(1)
    summary(lm(d$resp ~ g))$coefficients[2, 4]
  })
  cat(sprintf("  mean-test min p among causal SNPs: %.3g  (modal screen rank of\n",
              min(mean_p[d$causal_idx])))
  cat(sprintf("   causal SNPs: %s of %d)\n",
              paste(match(d$causal_idx, sel$order), collapse = ","), ncol(X)))
  ## modal response by genotype for the top causal SNP
  jstar <- sel$order[1]
  h <- 1.06 * sd(d$resp) * nrow(X)^(-1/5)
  for (g in 0:2) {
    yy <- d$resp[d$geno[, jstar] == g]
    if (length(yy) > 10) {
      m <- modes_at(NULL, NULL, yy, h)
      cat(sprintf("  SNP %d genotype %d: %d response mode(s) at %s\n",
                  jstar, g, length(m), paste(round(m, 2), collapse = ", ")))
    }
  }
  invisible(list(sel = sel, jstar = jstar, mean_p = mean_p))
}

## ---------------------------------------------------------------------------
## Driver
## ---------------------------------------------------------------------------
main <- function() {
  cat("================ TCGA ovarian carcinoma ================\n")
  analyze_tcga()
  cat("\n================ GENDEP pharmacogenomics ================\n")
  analyze_gendep()
  cat("\nDone. Set TCGA_PATH / GENDEP_PATH (RDS files) to run on real data.\n")
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
