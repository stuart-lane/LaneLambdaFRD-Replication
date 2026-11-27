### ============================================================================
### HELPERS for run_simulations.R: setup, DGP, one replication, parallel
### runner and the per-design summaries. Settings live in config.R.
### ============================================================================

### ---------------------------------------------------------------------------
### SETUP
### ---------------------------------------------------------------------------

suppressMessages(library(LambdaFRD))
suppressMessages(library(rdrobust))
if (!RUN_RDROBUST && !RUN_LAMBDA) stop("Nothing to run: set RUN_RDROBUST and/or RUN_LAMBDA.", call. = FALSE)

## Single-threaded BLAS/OpenMP so the parallel workers don't oversubscribe.
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
} else {
  warning("RhpcBLASctl not installed: BLAS may oversubscribe the parallel workers ",
          "(install.packages(\"RhpcBLASctl\")).", call. = FALSE, immediate. = TRUE)
}
options(scipen = 999)

RD_METHODS  <- c("rd_conv", "rd_bc")
LAM_METHODS <- c("trK1", "trK1_bc", "trKbc1_bc")
METHODS <- intersect(c("rd_conv", "trK1", "rd_bc", "trK1_bc", "trKbc1_bc"),   # table order
                     c(if (RUN_RDROBUST) RD_METHODS, if (RUN_LAMBDA) LAM_METHODS))
DIAGS   <- c("h", "n_h", "F_stat", "F_can", "kappa_N", "psi_star", "rho_x",
             paste0("lambda_", names(LAM_RULES)))

AR_DIAG_NAMES <- c("M_Y", "M_D", "h_ar", "centre", "halfwidth", "n_fits")
if (RUN_AR && !RUN_RDROBUST) {
  warning("AR is centred on rd_conv: set RUN_RDROBUST <- TRUE to run it. AR disabled.",
          call. = FALSE, immediate. = TRUE)
  RUN_AR <- FALSE
}
if (RUN_AR && !requireNamespace("RDHonest", quietly = TRUE)) {
  warning("RDHonest is not installed - the AR block is disabled. Install with ",
          "remotes::install_github(\"kolesarm/RDHonest\").",
          call. = FALSE, immediate. = TRUE)
  RUN_AR <- FALSE
}
if (RUN_AR)
  cat(sprintf(paste0("AR: on | reps 1..%d | tauD %s | grid %d pts x %g SE | ",
                     "refine %d | fixed h %s | centre rd_conv | ROT2 M passed %s\n"),
              min(AR_N_SIM, N_SIM), paste(AR_TAUDS, collapse = "/"), AR_GRID_N,
              AR_GRID_MULT, AR_REFINE, AR_FIX_H, AR_PASS_ROT2_M))

### ---------------------------------------------------------------------------
### PRINTING
### ---------------------------------------------------------------------------

fmt_num <- function(x, fixed = FALSE) {
  out <- if (fixed) sprintf("%.3f", x) else
    formatC(x, digits = 3, format = "fg", flag = "#", big.mark = "")
  out <- sub("\\.$", "", trimws(out))
  out[!is.finite(x)] <- as.character(x[!is.finite(x)])
  out
}
print_tab <- function(df, fixed_cols = "coverage") {
  out <- df
  for (cn in names(df)) if (is.numeric(df[[cn]]))
    out[[cn]] <- fmt_num(df[[cn]], fixed = cn %in% fixed_cols)
  print(out, row.names = FALSE, right = TRUE)
}

### ---------------------------------------------------------------------------
### DGP
### ---------------------------------------------------------------------------

## tauD = pi_+ - pi_- is the discontinuity in P(D = 1 | X) at the cutoff, with
## pi_+ = (1 + tauD) / 2 and pi_- = (1 - tauD) / 2 (tauD = 0.4: 0.7 and 0.3).
base_prob <- function(X, tauD, x0 = 0) {
  p1 <- (1 + tauD) / 2; p0 <- 1 - p1
  (X <  x0) * p0 * exp(0.2 * X) + (X >= x0) * (p1 + p0 * (1 - exp(-0.2 * X)))
}

draw_data <- function(seed, tauD, n, cc, ct, tau, error_dist, running_dist,
                      rho, x0 = 0) {
  set.seed(seed)
  X <- switch(running_dist,
              uniform = runif(n, -1, 1),
              normal  = rnorm(n, 0, 1))
  Z1 <- rnorm(n); Z0 <- rnorm(n)
  U  <- if (error_dist == "t") {
    qt(pnorm(Z1), df = 4) * (0.3 * qnorm(0.75)) / qt(0.75, df = 4)
  } else 0.3 * Z1
  eps <- rho * Z1 + sqrt(1 - rho^2) * Z0
  g   <- qnorm(pmin(pmax(base_prob(X, tauD, x0), 1e-12), 1 - 1e-12))
  D   <- as.numeric(g + eps >= 0)
  Xm  <- cbind(1, X, X^2, X^3, X^4, X^5)
  Y   <- as.numeric((Xm %*% cc) * (X < x0) + (Xm %*% ct) * (X >= x0) + tau * D + U)
  list(Y = Y, D = D, X = X, U = U, x0 = x0)
}

## True canonical correlation near the cutoff: corr(U, D - pi(X)), |X| <= 0.05
canonical_rho <- function(tauD, cc, ct, tau, error_dist, running_dist, rho) {
  d <- draw_data(99991L, tauD, 400000L, cc, ct, tau, error_dist, running_dist, rho)
  near <- abs(d$X) <= 0.05
  cor(d$U[near], (d$D - base_prob(d$X, tauD))[near])
}

### ---------------------------------------------------------------------------
### ONE REPLICATION
### ---------------------------------------------------------------------------

fail <- function(...) structure(list(msg = paste0(...)), class = "fail")

one_rep <- function(i, design) {
  dat <- draw_data(1000L + i, design$tauD, design$n, design$cc, design$ct,
                   design$tau, design$error_dist, design$running_dist, design$rho)
  bws <- tryCatch(suppressWarnings(
    rdbwselect(dat$Y, dat$X, fuzzy = dat$D, all = TRUE, kernel = KERNEL, p = P_ORDER)$bws),
    error = function(e) fail("rdbwselect: ", conditionMessage(e)))
  if (inherits(bws, "fail")) return(bws)

  est <- lo <- hi <- matrix(NA_real_, length(METHODS), length(BW_RULES),
                            dimnames = list(METHODS, BW_RULES))
  dg  <- matrix(NA_real_, length(DIAGS), length(BW_RULES),
                dimnames = list(DIAGS, BW_RULES))
  z <- qnorm(1 - ALPHA / 2)

  for (bw in BW_RULES) {
    h <- bws[bw, "h (left)"]
    dg["h", bw]   <- h
    dg["n_h", bw] <- sum(abs(dat$X) <= h)

    ## ---- rdrobust: rd_conv and rd_bc (h = b) ----
    if (RUN_RDROBUST) {
      rd <- tryCatch(suppressWarnings(
        rdrobust(dat$Y, dat$X, fuzzy = dat$D, h = h, b = h, kernel = KERNEL,
                 p = P_ORDER, vce = VCE)), error = function(e) fail("rdrobust: ", conditionMessage(e)))
      if (inherits(rd, "fail")) return(rd)
      est["rd_conv", bw] <- rd$coef[1]; est["rd_bc", bw] <- rd$coef[2]
      lo["rd_conv", bw]  <- rd$coef[1] - z * rd$se[1]; hi["rd_conv", bw] <- rd$coef[1] + z * rd$se[1]
      lo["rd_bc", bw]    <- rd$coef[2] - z * rd$se[3]; hi["rd_bc", bw]   <- rd$coef[2] + z * rd$se[3]
    }

    ## ---- lambda class: trK1, trK1_bc, trKbc1_bc; also F_stat / F_can ----
    rules <- if (RUN_LAMBDA) names(LAM_RULES) else "trK1"   # trK1 call kept for F-tilde
    for (nm in rules) {
      lr <- LAM_RULES[[nm]]
      f <- tryCatch(suppressWarnings(
        LambdaFRD(y = dat$Y, x = dat$X, fuzzy = dat$D, c = dat$x0, h = h, b = h,
                  alpha_rule = lr$rule, psi = lr$psi,
                  trace_weight = lr$tw, trace_target = lr$target,
                  p = P_ORDER, kernel = KERNEL, alpha = ALPHA,
                  vce = VCE)),
        error = function(e) fail("LambdaFRD [", nm, ", ", bw, "]: ", conditionMessage(e)))
      if (inherits(f, "fail")) {
        if (RUN_LAMBDA) return(f) else next   # F-tilde only: a failure does not drop the rep
      }
      dg[paste0("lambda_", nm), bw] <- f$lambda

      if (nm == "trK1") {
        dg["F_stat", bw]   <- f$F_stat
        dg["F_can", bw]    <- f$G_P / f$C_P
        dg["kappa_N", bw]  <- f$kappa_N
        dg["psi_star", bw] <- f$psi_star
        dg["rho_x", bw]    <- f$rho_cross
        if (RUN_LAMBDA) {
          ## Conventional estimate and CI at lambda*
          est["trK1", bw] <- f$tau_lambda
          lo["trK1", bw]  <- f$ci_lower_conv
          hi["trK1", bw]  <- f$ci_upper_conv
          ## Bias-corrected estimate and Wald BC interval at lambda*
          est["trK1_bc", bw] <- f$tau_BC
          lo["trK1_bc", bw]  <- f$ci_lower_BC
          hi["trK1_bc", bw]  <- f$ci_upper_BC
        }
      } else {
        ## Bias-corrected estimate and Wald BC interval at lambda*_BC
        est["trKbc1_bc", bw] <- f$tau_BC
        lo["trKbc1_bc", bw]  <- f$ci_lower_BC
        hi["trKbc1_bc", bw]  <- f$ci_upper_BC
      }
    }
  }

  ## ---- AR: once per replication, centred on rd_conv at BW_RULES[1]. An AR
  ## failure never invalidates the replication; it just leaves ar = NULL.
  ar <- NULL
  if (RUN_AR && isTRUE(design$do_ar) && i <= AR_N_SIM) {
    bw1    <- BW_RULES[1]
    centre <- est["rd_conv", bw1]
    se_c   <- (hi["rd_conv", bw1] - lo["rd_conv", bw1]) / (2 * z)
    ar <- tryCatch(suppressWarnings(ar_one_rep(dat, design$tau, centre, se_c)),
                   error = function(e) NULL)
  }
  list(est = est, lo = lo, hi = hi, dg = dg, ar = ar)
}

### ---------------------------------------------------------------------------
### PARALLEL RUNNER
### ---------------------------------------------------------------------------

## Forked workers on macOS/Linux, a PSOCK cluster on Windows
run_reps <- function(design) {
  if (.Platform$OS.type == "windows" && NUM_CORES > 1L) {
    cl <- parallel::makeCluster(NUM_CORES)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl, setdiff(ls(globalenv()), "cl"))
    parallel::clusterEvalQ(cl, suppressMessages({ library(rdrobust); library(LambdaFRD) }))
    parallel::clusterEvalQ(cl, if (requireNamespace("RhpcBLASctl", quietly = TRUE))
      RhpcBLASctl::blas_set_num_threads(1))
    parallel::parLapply(cl, seq_len(N_SIM), one_rep, design = design)
  } else {
    parallel::mclapply(seq_len(N_SIM), one_rep, design = design,
                       mc.cores = NUM_CORES, mc.preschedule = TRUE)
  }
}

## Which replications failed, prints the most common error messages.
failed_reps <- function(reps) {
  bad <- vapply(reps, function(r) is.null(r) || inherits(r, "fail") ||
                  inherits(r, "try-error"), TRUE)
  if (any(bad)) {
    msgs <- vapply(reps[bad], function(r) {
      if (inherits(r, "fail")) r$msg
      else if (inherits(r, "try-error")) as.character(r)
      else "NULL result (worker died?)"
    }, "")
    tab <- sort(table(msgs), decreasing = TRUE)
    cat(sprintf("  %d failed replications; most common errors:\n", sum(bad)))
    for (k in seq_len(min(3, length(tab))))
      cat(sprintf("    [%d] %s\n", tab[[k]], names(tab)[k]))
  }
  bad
}

### ---------------------------------------------------------------------------
### PER-DESIGN SUMMARIES
### ---------------------------------------------------------------------------

## One row of the summary CSV: estimates e and interval limits l, u over reps.
## `keys` is a one-row data frame identifying the design.
summary_row <- function(keys, bw, m, e, l, u, tau) {
  data.frame(
    keys, bw_rule = bw, method = m,
    valid = length(e), coverage = mean(l <= tau & u >= tau),
    mean_len = mean(u - l), median_len = median(u - l),
    bias = mean(e) - tau, median_bias = median(e) - tau,
    sd = sd(e), mad = median(abs(e - tau)),
    rmse = sqrt(mean((e - tau)^2)),
    iqr = unname(diff(quantile(e, c(0.25, 0.75)))),
    stringsAsFactors = FALSE)
}

## One row of the diagnostics CSV: medians over reps of each diagnostic in d.
diag_row <- function(keys, bw, d) {
  data.frame(
    keys, bw_rule = bw,
    t(apply(d, 1, median, na.rm = TRUE)),
    F_can_q10 = unname(quantile(d["F_can", ], .1, na.rm = TRUE)),
    row.names = NULL)
}

print_diag_line <- function(bw, d) {
  cat(sprintf(paste0("  [%s] median h=%.3f  F_stat=%.1f  F_can=%.1f  kappa_N=%.3f  ",
                     "rho_x=%.3f  lambda: trK1=%.4f trKbc1=%.4f\n"),
              bw, median(d["h", ]), median(d["F_stat", ], na.rm = TRUE),
              median(d["F_can", ], na.rm = TRUE), median(d["kappa_N", ], na.rm = TRUE),
              median(d["rho_x", ], na.rm = TRUE),
              median(d["lambda_trK1", ], na.rm = TRUE),
              median(d["lambda_trKbc1", ], na.rm = TRUE)))
}

## One row of the AR CSV (replications where AR ran successfully), or NULL.
## ok: which of the N_SIM replications were valid. LO, HI, DG: their arrays.
ar_row <- function(keys, reps, ok, LO, HI, DG, tau) {
  has_ar <- vapply(reps, function(r) !is.null(r$ar), TRUE)
  n_try  <- sum(seq_len(N_SIM)[ok] <= AR_N_SIM)
  if (!any(has_ar)) {
    cat(sprintf("  [AR] no successful AR replications (0/%d)\n", n_try))
    return(NULL)
  }
  A    <- lapply(reps[has_ar], `[[`, "ar")
  covx <- vapply(A, `[[`, 0, "cov")
  covg <- vapply(A, `[[`, 0, "cov_grid")
  lenx <- vapply(A, `[[`, 0, "len")
  stx  <- vapply(A, `[[`, 0L, "status")
  hol  <- vapply(A, `[[`, 0, "holes")
  adg  <- t(vapply(A, `[[`, numeric(length(AR_DIAG_NAMES)), "dg"))
  fin  <- lenx[stx == 0L & is.finite(lenx)]
  ## Wald coverage of every row on the SAME replications
  same <- vapply(BW_RULES, function(bw) vapply(METHODS, function(m)
    mean(LO[m, bw, has_ar] <= tau & HI[m, bw, has_ar] >= tau), 0),
    numeric(length(METHODS)))
  same <- matrix(same, nrow = length(METHODS), dimnames = list(METHODS, BW_RULES))
  row <- data.frame(
    keys,
    ar_valid = sum(has_ar), ar_attempted = n_try,
    coverage = mean(covx, na.rm = TRUE),
    coverage_grid = mean(covg, na.rm = TRUE),
    median_len = median(lenx, na.rm = TRUE),
    median_len_finite = if (length(fin)) median(fin) else NA_real_,
    mean_len_finite = if (length(fin)) mean(fin) else NA_real_,
    q25_len = unname(quantile(lenx, 0.25, na.rm = TRUE)),
    q75_len = unname(quantile(lenx, 0.75, na.rm = TRUE)),
    prop_bounded = mean(stx == 0L), prop_unbounded = mean(stx == 1L),
    prop_empty = mean(stx == 2L), prop_failed_grid = mean(stx == 3L),
    prop_holes = mean(hol > 0, na.rm = TRUE),
    median_M_Y = median(adg[, "M_Y"]), median_M_D = median(adg[, "M_D"]),
    median_h_ar = median(adg[, "h_ar"], na.rm = TRUE),
    median_fits = median(adg[, "n_fits"]),
    median_F_stat = median(DG["F_stat", BW_RULES[1], has_ar], na.rm = TRUE),
    t(setNames(as.vector(same),
               paste0("wald_cov_", rep(METHODS, length(BW_RULES)), "_",
                      rep(BW_RULES, each = length(METHODS))))),
    row.names = NULL, stringsAsFactors = FALSE)
  ## Table entries for AR: Cov. | MdL bounded (MdL all) | % unbounded
  cat(sprintf(paste0("  [AR] cov=%.3f (grid %.3f)  med_len_finite=%s  med_len=%s  ",
                     "unbounded=%.1f%%  empty=%.3f  (n=%d/%d)\n"),
              row$coverage, row$coverage_grid,
              fmt_num(row$median_len_finite), fmt_num(row$median_len),
              100 * row$prop_unbounded, row$prop_empty,
              sum(has_ar), n_try))
  row
}
