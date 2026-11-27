cv_bias <- function(t, alpha = .05) {
  z <- qnorm(1-alpha/2); t <- abs(t)
  if (t < 1e-10) return(z)
  uniroot(function(cv) pnorm(cv-t)-pnorm(-cv-t)-(1-alpha),
          c(z, t+z+1e-6), tol = 1e-10)$root
}
calculate_ROT2 <- function(a) {
  curvature <- function(y) 4*max(abs(coef(lm(y ~ X+I(X^2), a, subset=X<0))[3]),
                                 abs(coef(lm(y ~ X+I(X^2), a, subset=X>=0))[3]))
  c(M_Y=unname(curvature(a$Y)), M_D=unname(curvature(a$D)))
}

invert_AR <- function(a, centre, explicit_ROT2 = FALSE, alpha = .05,
                      grid_limit = 100, grid_n = 801L, refine = 25L, fast_certified = FALSE) {
  M <- calculate_ROT2(a)
  fit_at <- function(tau, h = NULL, variable = NULL) {
    z <- data.frame(Yt=if (is.null(variable)) a$Y-tau*a$D else a[[variable]], X=a$X)
    args <- list(formula=Yt~X, data=z, cutoff=0, kern="triangular", sclass="H",
                 se.method="nn", alpha=alpha)
    if (explicit_ROT2) args$M <- if (is.null(variable)) M[1]+abs(tau)*M[2] else M[if (variable=="Y") 1 else 2]
    if (is.null(h)) args$opt.criterion <- "FLCI" else args$h <- h
    suppressMessages(do.call(RDHonest::RDHonest,args))$coefficients
  }
  pilot <- fit_at(centre); h <- pilot$bandwidth
  evaluate <- function(tau) {
    f <- fit_at(tau,h)
    cv <- cv_bias(f$maximum.bias/f$std.error,alpha)
    data.frame(tau, statistic=f$estimate/f$std.error, statistic_sq=(f$estimate/f$std.error)^2, estimate=f$estimate, se=f$std.error, bias=f$maximum.bias,
               M=f$M, critical=cv, accept=abs(f$estimate)<=cv*f$std.error, p_value=f$p.value)
  }
  bisect <- function(reject, accept) {
    for (i in seq_len(refine)) {
      mid <- (reject+accept)/2
      if (evaluate(mid)$accept) accept <- mid else reject <- mid
    }
    (reject+accept)/2
  }
  # Check the tails rather than equating acceptance at a finite grid edge with infinity.
  fY <- fit_at(0,h,variable="Y"); fD <- fit_at(0,h,variable="D")
  A <- fY$estimate; B <- fD$estimate; C <- fY$maximum.bias/fY$M
  all_real_certified <- FALSE; tail_rejection_limit <- NA_real_
  certificate_gap <- certificate_slope <- NA_real_
  if (!explicit_ROT2) {
    v <- list()
    for (side in c(FALSE,TRUE)) {
      ii <- (a$X>=0)==side; x <- a$X[ii]
      cy <- lm.fit(outer(x,0:4,"^"),a$Y[ii])$coefficients
      cd <- lm.fit(outer(x,0:4,"^"),a$D[ii])$coefficients
      for (xx in range(x)) v[[length(v)+1L]] <- c(2*cy[3]+6*xx*cy[4]+12*xx^2*cy[5],
                                                2*cd[3]+6*xx*cd[4]+12*xx^2*cd[5])
    }
    v <- do.call(rbind,v); lines <- rbind(v,-v); knots <- c(0,A/B)
    for (i in seq_len(nrow(lines))) for (j in seq_len(i-1L)) {
      if (abs(lines[i,2]-lines[j,2])>1e-12)
        knots <- c(knots,(lines[i,1]-lines[j,1])/(lines[i,2]-lines[j,2]))
    }
    gap <- function(tau) C*max(abs(v[,1]-tau*v[,2]))-abs(A-tau*B)
    certificate_gap <- min(vapply(knots,gap,numeric(1)))
    certificate_slope <- C*max(abs(v[,2]))-abs(B)
    all_real_certified <- certificate_gap>0 && certificate_slope>0
    if (!all_real_certified) {
      vYD <- (fY$std.error^2+fD$std.error^2-fit_at(1,h)$std.error^2)/2
      se <- function(tau) sqrt(pmax(0,fY$std.error^2-2*tau*vYD+tau^2*fD$std.error^2))
      z1 <- qnorm(1-alpha)
      slope <- C*max(abs(v[,2]))+z1*fD$std.error-abs(B)
      if (slope>0) {
        radius <- (abs(A)+C*max(abs(v[,1]))+z1*fY$std.error)/slope+1
        cuts <- sort(unique(c(-radius,radius,knots[abs(knots)<radius])))
        margin <- function(tau) gap(tau)+z1*se(tau)
        minima <- vapply(seq_len(length(cuts)-1L),function(i)
          optimize(margin,cuts[i:(i+1L)],tol=1e-9)$objective,numeric(1))
        certificate_gap <- min(minima,vapply(cuts,margin,numeric(1)))
        certificate_slope <- slope
        all_real_certified <- certificate_gap>1e-9
      }
    }
  } else {
    z <- qnorm(1-alpha/2)
    slope <- abs(B)-C*M[2]-z*fD$std.error
    if (slope>0) tail_rejection_limit <- unname((abs(A)+C*M[1]+z*fY$std.error)/slope)
    if (is.finite(tail_rejection_limit)) grid_limit <- max(grid_limit,ceiling(tail_rejection_limit)+1)
  }
  grid <- sort(unique(c(seq(-grid_limit,grid_limit,length.out=grid_n),centre,0)))
  if (fast_certified && all_real_certified) grid <- sort(unique(c(-grid_limit,0,centre,grid_limit)))
  trace <- do.call(rbind,lapply(grid,evaluate))
  if (all_real_certified) stopifnot(all(trace$accept))
  if (!all_real_certified && !is.finite(tail_rejection_limit) && any(trace$accept[c(1,nrow(trace))]))
    stop("Grid edge accepted and tails unresolved: expand/check analytically before reporting a set.")
  runs <- rle(trace$accept); ends <- cumsum(runs$lengths); starts <- ends-runs$lengths+1L
  intervals <- list()
  if (all_real_certified) intervals[[1]] <- data.frame(lower=-Inf,upper=Inf)
  else for (k in which(runs$values)) {
    lo <- starts[k]; hi <- ends[k]
    if (lo==1L || hi==nrow(trace)) stop("Increase grid_limit: accepted component reaches grid boundary.")
    intervals[[length(intervals)+1L]] <- data.frame(
      lower=bisect(grid[lo-1L],grid[lo]), upper=bisect(grid[hi+1L],grid[hi]))
  }
  set <- if (length(intervals)) do.call(rbind,intervals) else data.frame(lower=numeric(0),upper=numeric(0))
  zero <- evaluate(0)
  list(set=set,trace=trace,diagnostics=data.frame(
    mode=if (explicit_ROT2) "Explicit ROT2 bounds (sensitivity)" else "Default (MROT)",
    h=h,b=NA_real_,n=sum(abs(a$X)<h),effective_n=pilot$eff.obs,max_leverage=pilot$leverage,
    M_Y_ROT2=M[1],M_D_ROT2=M[2],M_at_centre=pilot$M,centre=centre,
    grid_lower=min(grid),grid_upper=max(grid),grid_n=length(grid),refine=refine,
    n_components=nrow(set),all_real_certified=all_real_certified,
    certificate_gap=certificate_gap,certificate_slope=certificate_slope,
    tail_rejection_limit=tail_rejection_limit,zero_p_value=zero$p_value,zero_accepted=zero$accept))
}


