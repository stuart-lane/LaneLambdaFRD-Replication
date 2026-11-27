### ---------------------------------------------------------------------------
### BIAS-AWARE AR HELPERS
### ---------------------------------------------------------------------------

calculate_ROT2 <- function(d, x0 = d$x0) {
  fit_y_below <- lm(d$Y ~ d$X + I(d$X^2), subset = which(d$X <  x0))
  fit_y_above <- lm(d$Y ~ d$X + I(d$X^2), subset = which(d$X >= x0))
  fit_d_below <- lm(d$D ~ d$X + I(d$X^2), subset = which(d$X <  x0))
  fit_d_above <- lm(d$D ~ d$X + I(d$X^2), subset = which(d$X >= x0))
  B_Y <- 2 * max(abs(2 * coef(fit_y_below)[3]), abs(2 * coef(fit_y_above)[3]))
  B_T <- 2 * max(abs(2 * coef(fit_d_below)[3]), abs(2 * coef(fit_d_above)[3]))
  unname(c(B_Y, B_T))
}

cv_bias <- function(t, alpha) {
  z <- qnorm(1 - alpha / 2)
  if (!is.finite(t)) return(Inf)
  t <- abs(t)
  if (t < 1e-10) return(z)
  f   <- function(cv) pnorm(cv - t) - pnorm(-cv - t) - (1 - alpha)
  out <- try(uniroot(f, c(z, t + z + 1e-6), tol = 1e-10)$root, silent = TRUE)
  if (inherits(out, "try-error")) t + z else out
}

rdh_stats <- function(fit) {
  cf <- fit$coef
  get1 <- function(nms) {
    for (nm in nms) {
      if (!is.null(cf) && !is.null(cf[[nm]])) return(as.numeric(cf[[nm]])[1])
      if (!is.null(fit[[nm]]))                return(as.numeric(fit[[nm]])[1])
    }
    NA_real_
  }
  c(est  = get1(c("estimate", "coefficient")),
    se   = get1(c("std.error", "sd", "se")),
    bias = get1(c("maximum.bias", "maxbias", "max.bias", "bias")),
    h    = get1(c("bandwidth", "h", "bandwidth.left")),
    lo   = get1(c("conf.low", "conf.low.onesided")),
    hi   = get1(c("conf.high", "conf.high.onesided")))
}

ar_fit_at <- function(dat, tau0, M_Y, M_D, h) {
  df <- data.frame(Yt = dat$Y - tau0 * dat$D, X = dat$X)
  M  <- M_Y + abs(tau0) * M_D
  if (!is.finite(M) || M <= 0) return(NULL)
  args <- list(formula = Yt ~ X, data = df, cutoff = dat$x0,
               kern = AR_KERN, sclass = AR_SCLASS,
               se.method = AR_SE_METHOD, alpha = ALPHA)
  if (AR_PASS_ROT2_M) args$M <- M
  if (is.null(h) || !is.finite(h) || h <= 0) {
    args$opt.criterion <- AR_OPT_CRIT
  } else {
    args$h <- h
  }
  fit <- try(suppressMessages(withCallingHandlers(
    do.call(RDHonest::RDHonest, args),
    warning = function(w) invokeRestart("muffleWarning")
  )), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  rdh_stats(fit)
}

ar_eval <- function(dat, tau0, M_Y, M_D, h) {
  st <- ar_fit_at(dat, tau0, M_Y, M_D, h)
  if (is.null(st)) return(list(acc = NA, st = NULL))
  acc <- if (is.finite(st["est"]) && is.finite(st["se"]) && st["se"] > 0 &&
             is.finite(st["bias"])) {
    abs(st["est"]) <= cv_bias(st["bias"] / st["se"], ALPHA) * st["se"]
  } else {
    is.finite(st["lo"]) && is.finite(st["hi"]) && st["lo"] <= 0 && st["hi"] >= 0
  }
  list(acc = unname(acc), st = st)
}

ar_refine <- function(dat, M_Y, M_D, h, x_rej, x_acc, iters) {
  if (iters <= 0) return((x_rej + x_acc) / 2)
  for (it in seq_len(iters)) {
    mid <- (x_rej + x_acc) / 2
    a   <- ar_eval(dat, mid, M_Y, M_D, h)$acc
    if (is.na(a)) break
    if (isTRUE(a)) x_acc <- mid else x_rej <- mid
  }
  (x_rej + x_acc) / 2
}

## status: 0 = bounded interval, 1 = unbounded (accepts a grid end),
##         2 = empty, 3 = every grid test failed
ar_one_rep <- function(dat, tau, centre, se_c) {
  M <- try(calculate_ROT2(dat), silent = TRUE)
  if (inherits(M, "try-error") || length(M) != 2 ||
      !all(is.finite(M)) || any(M < 0)) return(NULL)
  M_Y <- M[1]; M_D <- M[2]
  if (M_Y <= 0) return(NULL)
  
  if (!is.finite(centre)) centre <- 0
  hw <- max(if (is.finite(se_c) && se_c > 0) AR_GRID_MULT * se_c else 0,
            AR_HW_MIN_FRAC * abs(centre), AR_HW_MIN_ABS)
  if (!is.finite(hw) || hw <= 0) return(NULL)
  
  nfits <- 0L
  h_use <- NULL
  if (AR_FIX_H) {
    st0 <- ar_fit_at(dat, centre, M_Y, M_D, NULL)
    nfits <- nfits + 1L
    if (is.null(st0) || !is.finite(st0["h"]) || st0["h"] <= 0) return(NULL)
    h_use <- unname(st0["h"])
  }
  
  e_tau <- ar_eval(dat, tau, M_Y, M_D, h_use)
  nfits <- nfits + 1L
  cov_tau <- as.numeric(e_tau$acc)
  h_rec <- if (!is.null(h_use)) h_use else
    if (!is.null(e_tau$st)) unname(e_tau$st["h"]) else NA_real_
  
  grid <- seq(centre - hw, centre + hw, length.out = AR_GRID_N)
  acc  <- rep(NA, AR_GRID_N)
  for (g in seq_len(AR_GRID_N)) {
    acc[g] <- ar_eval(dat, grid[g], M_Y, M_D, h_use)$acc
    nfits  <- nfits + 1L
  }
  
  lo <- hi <- len <- holes <- cov_grid <- NA_real_
  status <- 3L
  if (!all(is.na(acc))) {
    idx <- which(acc %in% TRUE)
    if (!length(idx)) {
      status <- 2L; len <- 0; holes <- 0; cov_grid <- 0
    } else {
      i1 <- min(idx); i2 <- max(idx)
      holes <- sum(!(acc[i1:i2] %in% TRUE))
      if (i1 == 1L || i2 == AR_GRID_N) {
        status   <- 1L
        lo       <- if (i1 == 1L)        -Inf else grid[i1]
        hi       <- if (i2 == AR_GRID_N)  Inf else grid[i2]
        len      <- Inf
        cov_grid <- as.numeric(tau >= lo && tau <= hi)
      } else {
        lo     <- ar_refine(dat, M_Y, M_D, h_use, grid[i1 - 1L], grid[i1], AR_REFINE)
        hi     <- ar_refine(dat, M_Y, M_D, h_use, grid[i2 + 1L], grid[i2], AR_REFINE)
        nfits  <- nfits + 2L * AR_REFINE
        len    <- hi - lo
        status <- 0L
        cov_grid <- as.numeric(tau >= lo && tau <= hi)
      }
    }
  }
  list(cov = cov_tau, cov_grid = cov_grid, lo = lo, hi = hi, len = len,
       status = status, holes = holes,
       dg = setNames(c(M_Y, M_D, h_rec, centre, hw, nfits), AR_DIAG_NAMES))
}