calibrate.orm <- function(fit, 
                          method="boot", u, m=150, pred, B=40,
                          bw=FALSE, rule="aic",
                          type="residual", sls=.05, aics=0, force=NULL,
                          estimates=TRUE, pr=FALSE, what="observed-predicted",
                          val.surv.args=list(method='loess'),
                          ...)
{
  call    <- match.call()

  deb <- Fdebug('calibrate.debug')

  unit <- fit$units
  if(unit=="") unit <- "unit"

  y       <- fit[['y']]
  N       <- NROW(y)
  Nevents <- N

  Ncens1 <- fit$Ncens1
  if(length(Ncens1)) {
    if(Ncens1['left'] + Ncens1['interval'] > 0)
      stop('left or interval censoring not implemented') 
    Nevents <- N - Ncens1['right']
    if(Nevents < 5) stop('must have >= 5 uncensored observations')
  }

  # Claude Opus 5.5 2026-12-18          entire block
  # Y-dependent effects (yde): calibrate S(u) = P(Y > u | X, Z) for any
  # u.  With levels y_1 < ... < y_k and t- the largest level <= u,
  # S(u) = P(Y >= the level above t-), which is evaluated with that
  # level's intercept and g at that level (the stored ytransmat row),
  # as for survest.  S(u) = 1 for u below the lowest level.  This is
  # what val.surv estimates as well.
  yde <- length(fit$qyde) && fit$qyde > 0
  if(yde) {
    if(missing(u) || length(u) != 1 || ! is.numeric(u))
      stop('for an orm fit with Y-dependent effects (yde), u must be a single numeric Y value; ',
           'calibration is for S(u) = P(Y > u | X, Z)')
    if(! length(fit[['z']])) stop('fit did not use x=TRUE, y=TRUE')
    qm <- fit$qyde * ncol(fit$ytransmat)
    ur <- round(u * 1e7) / 1e7    # Y levels are rounded the same way
    # S(u | X, Z) for an orm fit (original or resample) given
    # xb = first intercept + X beta and the matching rows z of Z.  Each
    # fit uses its own levels, so a resample lacking some levels is
    # handled by the same rule.
    pYde <- function(fit, xb, z) {
      yl  <- as.numeric(fit$yunique)
      k   <- fit$non.slopes
      cof <- fit$coefficients
      G   <- fit$ytransmat
      # A level added to represent right censoring beyond the highest
      # uncensored value is not an event time: S is carried forward
      # from the last uncensored level
      cand <- seq_along(yl)
      tl   <- fit$tail
      if(length(tl) && length(tl$index)) cand <- setdiff(cand, tl$index)
      jm <- cand[yl[cand] <= ur]
      if(! length(jm)) return(rep(1, length(xb)))   # u below the lowest level
      jm <- max(jm)
      if(jm > k) return(rep(0, length(xb)))         # u at or above the highest level
      tau  <- matrix(utils::tail(cof, qm), ncol=ncol(G))
      eta  <- xb - cof[1] + cof[jm] + drop(z %*% tau %*% G[jm + 1L, ])
      cump <- eval(fit$famfunctions[1])
      unname(cump(eta))
    }
    cof <- fit$coefficients
    X   <- fit[['x']]
    nb  <- length(cof) - fit$non.slopes - qm
    xb0 <- cof[1] + if(nb > 0) drop(as.matrix(X) %*% cof[fit$non.slopes + seq_len(nb)])
                    else 0
    survival <- pYde(fit, xb0, as.matrix(fit[['z']]))
  }
  else {
  xb       <- fit$linear.predictors
  survival <- survest(fit, times=u, conf.int=0)$surv
  }
  deb(survival)
  # Claude Opus 5.5 2026-12-18          3 lines
  if(length(unique(round(survival, 6))) < 2)
    stop('estimated S(u) is the same for all observations (', format(survival[1]),
         '); choose u within the range of uncensored Y')

  if(missing(pred)) {
    lim  <- datadist(survival)$limits[c('Low:prediction','High:prediction'),]
    pred <- seq(lim[1], lim[2], length.out=100)
    deb(pred)
  }
  
  distance <- function(x, y, fit, iter, u, fit.orig, what="observed",
                       pred, z=NULL, ...) {
    deb(c(iter,
          num.intercepts(fit),
          length(fit$Design),
          if(NCOL(y) == 2) sum(y[, 1] == y[, 2])));   deb(pred);  deb(x)

    # x is X*beta, y is an Ocens object or a plain vector
    # x uses first intercept.  Adjust here to use interceptRef which
    # works better for survest.

    # Don't compute accuracy when < 5 uncensored observations
    if(NCOL(y) == 2 && sum(y[, 1] == y[, 2]) < 5) return(NA)

    if(yde) {
      psurv <- pYde(fit, x, z)
      uval  <- u
    } else {
    kint  <- fit$interceptRef
    alpha <- coef(fit)   # don't care if betas are at the end
    x     <- x - alpha[1] + alpha[kint]

    psurv <- survest(fit, linear.predictors=x, times=u, conf.int=0)$surv
    uval  <- u
    }
    deb(psurv)
    # Claude Opus 5.5 2026-12-18          5 lines
    # orm's Y levels (yunique) and survest's times are Y rounded to 7
    # decimal places, so compare y with u on that same scale; otherwise a
    # y that differs from its level in the last bit is put on the wrong
    # side of u
    rnd  <- function(v) round(v * 1e7) / 1e7
    if(! is.factor(y) && is.numeric(unclass(y))) y[] <- rnd(unclass(y))
    if(is.numeric(uval)) uval <- rnd(uval)
    
    pred.obs <- do.call(val.surv,
                        c(list(fit, S=y, u=uval, est.surv=psurv,
                               pred=pred), val.surv.args))
    deb(unclass(pred.obs))
    
    dist <- if(what=='observed') pred.obs$actualseq
            else                 pred.obs$actualseq - pred
    if(iter == 0 && pr) print(pred.obs)
    if(iter == 0) structure(dist, keepinfo=list(pred.obs=pred.obs)) else
    dist
  }

  ofit <- quickRefit(fit, what='fitter', storevals=FALSE, compstats=FALSE)

  reliability <-
    predab.resample(fit, method=method,
                    fit=ofit, measure=distance,
                    pr=pr, B=B, bw=bw, rule=rule, type=type,  
                    u=u, m=m, what=what, sls=sls, aics=aics,
                    force=force, estimates=estimates,
                    pred=pred, allow.varying.intercepts=TRUE, ...)
  kept     <- attr(reliability, 'kept')
  keepinfo <- attr(reliability, 'keepinfo')
  n    <- reliability[, "n"]
  rel  <- reliability[, "index.corrected"]
  opt  <- reliability[, "optimism"]
  if('Lower' %in% colnames(reliability)) {
    Lower <- reliability[, 'Lower']
    Upper <- reliability[, 'Upper']
  } else Lower <- Upper <- rep(NA, nrow(reliability))
  
  rel <- cbind(mean.optimism=opt, mean.corrected=rel, n=n)
  
  pred.obs              <- keepinfo$pred.obs
  calibrated            <- pred.obs$actualseq
  calibrated.corrected  <- calibrated - opt
    
  structure(cbind(pred=pred,
                  reliability[, c("index.orig", "training", "test"), drop=FALSE],
                  Lower                = Lower,
                  Upper                = Upper,
                  rel,
                  calibrated           = calibrated,
                  calibrated.corrected = calibrated.corrected  ),
                  predicted=survival, kept=kept,
                  class="calibrate", u=u, units=unit, n=N, d=Nevents,
                  p=length(fit$coefficients), m=m, B=B, what=what, call=call)
}
