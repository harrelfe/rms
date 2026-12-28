orm <- function(formula, yde=NULL, ytrans=NULL, data=environment(formula),
        subset, na.action=na.delete,
				method="orm.fit",
				family=c("logistic", "probit", "loglog", "cloglog", "cauchit"),
				model=FALSE, x=FALSE, y=FALSE, lpe=FALSE,
				linear.predictors=TRUE, se.fit=FALSE,
				penalty=0, penalty.matrix,
        var.penalty=c('simple','sandwich'),
				scale=FALSE, maxit=30, weights, normwt=FALSE,
        checkorder=0, ...)
{
  call        <- match.call()
  var.penalty <- match.arg(var.penalty)
  family      <- match.arg(family)

  nact        <- NULL

  tform <- terms(formula, data=data)
  if(! missing(data) || (
						length(atl <- attr(tform,"term.labels")) &&
						any(atl!=".")))	{ # X's present

    callenv <- parent.frame()   # don't delay these evaluations
    subset  <- if(! missing(subset )) eval(substitute(subset),  data, callenv)
    weights <- if(! missing(weights)) eval(substitute(weights), data, callenv)
    # Claude Sonnet 5 2026-11-17          entire block
    # yde/ytrans (Y-dependent effects), Stage 1 (see orm-yde-design.md).
    # yde and ytrans are new arguments, not formula specials (per
    # instructions) -- yde's own formula is passed as modelData()'s
    # formula2, the exact mechanism already built for blrm()'s ppo
    # (see rms.s's modelData: it keeps both formulas' row subsetting/NA
    # handling consistent and attaches the yde-only data as a 'data2'
    # attribute, since calling Design() twice on the same data object
    # fails -- confirmed directly, "program logic error tl"). Z is
    # built from data2 the same way rmsb::borm()'s own identical block
    # builds it (R/borm.r), immediately below, before the main
    # Design()/model.matrix() calls below consume/overwrite X's own
    # attributes.
    X <-
      modelData(data, formula, yde, weights=weights,
                subset = subset,
                na.action=na.action, callenv=callenv)
    data2 <- attr(X, 'data2')
    attr(X, 'data2') <- NULL
    Z <- qyde <- NULL
    if(length(yde)) {
      if(! length(ytrans)) stop('ytrans must be given together with yde')
      # Claude Sonnet 5 2026-11-17          1 line
      # ytrans='all' is a special request substituted for a real
      # function later, once k/ylevels/anycens are known inside
      # orm.fit() -- see its own ytrans=='all' block.
      if(! is.function(ytrans) && ! identical(ytrans, 'all'))
        stop('ytrans must be a function or "all"')
      Z     <- Design(data2, formula=yde)
      zatrx <- attributes(Z)
      zsformula <- zatrx$sformula
      zTerms <- zatrx$terms
      attr(zTerms, "formula") <- yde
      zatr   <- zatrx$Design
      zmmcolnames <- zatr$mmcolnames
      Z      <- model.matrix(zTerms, Z)
      zalt   <- attr(zmmcolnames, 'alt')
      if(! all(zmmcolnames %in% colnames(Z)) && length(zalt)) zmmcolnames <- zalt
      Z      <- Z[, zmmcolnames, drop=FALSE]
      colnames(Z) <- zatr$colnames
      qyde   <- ncol(Z)
      # Claude Sonnet 5 2026-11-17          2 lines
      # zassign, matching the main model's own "assign <- DesignAssign(atr,
      # nrp, Terms)" below -- needed by predictrms()'s existing
      # second=TRUE mechanism (built for blrm()'s own ppo; see
      # predictrms.s), which reads fit$zDesign/fit$zassign/fit$zsformula
      # by exactly those names to build the Z-only design matrix for
      # new data, the same way rmsb::borm() computes its own zass.
      zassign <- rms::DesignAssign(zatr, 0, zTerms)
    }
    # Design handles cluster(), mix_re()
    X           <- Design(X, formula=formula, specials=c("cluster", "mix_re"))
    cluster     <- attr(X, 'cluster')
    clustername <- attr(X, 'clustername')
    mix_re      <- attr(X, 'mix_re')
    mix_rename  <- attr(X, 'mix_rename')
    if(length(mix_re) && (length(mix_re) != length(cluster)))
      stop('mix_re and cluster must have the same length')

    atrx       <- attributes(X)
    sformula   <- atrx$sformula
    nact       <- atrx$na.action
    if(method == "model.frame") return(X)
    Terms      <- atrx$terms
    attr(Terms, "formula") <- formula
    atr        <- atrx$Design
    mmcolnames <- atr$mmcolnames

    Y     <- model.extract(X, 'response')
    # Claude Sonnet 5 2026-11-27
    # Ocens()'s own 'name' attribute is only populated when its a/b
    # arguments are bare variable names (it works via
    # deparse(substitute(a))); for the realistic case of genuinely
    # censored data built from an expression, e.g. Ocens(pmin(time,
    # censtime), ifelse(event, time, Inf)), it comes out "" -- unlike
    # the no-censoring case (Ocens() drops its own class and returns a
    # plain vector when a==b everywhere, so the else branch below
    # already applied there), there was no fallback to the formula's
    # own response name, so fit$yname -- and hence contrast.rms()'s
    # own row labels, which paste it in -- silently lost the variable
    # name (confirmed directly: reported by Frank as a row name of the
    # form "=2.5" instead of "y>=2.5").
    yname <- if(inherits(Y, 'Ocens')) attr(Y, 'name') else ''
    if(! length(yname) || yname == '') yname <- all.vars(formula)[1]

    offs  <- atrx$offset
    if(!length(offs)) offs <- 0
    weights <- wt <- model.extract(X, 'weights')
    if(length(weights))
      warn_once('currently weights are ignored in model validation and bootstrapping orm fits')

    if(model) m <- X
    X <- model.matrix(sformula, X)
    alt <- attr(mmcolnames, 'alt')
    if(! all(mmcolnames %in% colnames(X)) && length(alt)) mmcolnames <- alt
    X <- X[, mmcolnames, drop=FALSE]
    colnames(X) <- atr$colnames

    xpres <- length(X) > 0

    p <- length(atr$colnames)

    penpres <- !(missing(penalty) && missing(penalty.matrix))
    if(penpres && missing(var.penalty))
      warn_once('default for var.penalty has changed to "simple"')

    if(!penpres) penalty.matrix <- matrix(0,ncol=p,nrow=p) else {
      if(missing(penalty.matrix)) penalty.matrix <- Penalty.matrix(atr, X) else
      if(nrow(penalty.matrix) != p || ncol(penalty.matrix) != p) stop(
             paste("penalty.matrix does not have",p,"rows and columns"))
      psetup <- Penalty.setup(atr, penalty)
      penalty <- psetup$penalty
      multiplier <- psetup$multiplier
      if(length(multiplier)==1)
        penalty.matrix <- multiplier*penalty.matrix
      else
        {
          a <- diag(sqrt(multiplier))
          penalty.matrix <- a %*% penalty.matrix %*% a
        }
    }
  }  # end X's present
  else
    {
      stop('orm requires predictors.  Use orm.fit for the no-predictor case.')
      X <- eval.parent(m)   # but m is not defined
      offs <- model.offset(X)

      if(!length(offs)) offs <- 0
      Y <- model.extract(X, 'response')
      Y <- if(is.matrix(Y)) Y[! is.na(Y),, drop=FALSE] else Y[! is.na(Y)]
      Terms   <- X <- NULL
      xpres   <- FALSE
      penpres <- FALSE
      penalty.matrix <- NULL
    }  ##Model: y~. without data= -> no predictors

  if(method=="model.matrix") return(X)

  if(existsFunction(method)) {
      fitter <- getFunction(method)
      f <- fitter(X, Y, family=family, offset=offs, cluster=cluster, mre=mix_re,
                  Z=Z, ytrans=ytrans,
                  penalty.matrix=penalty.matrix,
                  scale=scale, maxit=maxit, weights=weights, normwt=normwt, ...)
    }
    else stop(paste("unimplemented method:", method))

  if(f$fail) {
    cat("Unable to fit model using ", dQuote(method), '\n')
    return(f)
  }

  f$call     <- NULL
  f$yname    <- yname
  uni        <- f$units
  ylab       <- f$ylabel
  f$yplabel  <- if(uni == '' && ylab == '') yname
  else if(ylab == '') labelPlotmath(upFirst(uni))
  else labelPlotmath(ylab, paste0(uni, 's'))

  f$sformula <- sformula
  # Claude Sonnet 5.6 2026-12-27          1 line
  if(length(atrx$offset)) f$offset <- atrx$offset    # used by pentrace
  # Claude Sonnet 5 2026-11-17          3 lines
  # Stored only when yde was used, so a plain orm() fit's object is
  # unchanged -- predictrms()'s existing second=TRUE mechanism reads
  # these by exactly these names.
  if(length(qyde) && qyde > 0) {
    f$zDesign   <- zatr
    f$zassign   <- zassign
    f$zsformula <- zsformula
  }
  if(model) f$model <- m
  if(x)   f$x <- X
  # Claude Sonnet 5 2026-11-17          3 lines
  # Z is also only stored under x=TRUE, mirroring f$x -- needed so
  # bootcov() can resample it in step with X/Y (see quickRefit.r and
  # bootcov.s).
  if(x && length(qyde) && qyde > 0) f$z <- Z
  if(y)   f$y <- Y
  if(! lpe) f$lpe <- NULL
  nrp  <- f$non.slopes
  info <- f$info.matrix
  if(penpres) {
    f$penalty <- penalty
    ## Get improved covariance matrix
    v <- infoMxop(info, invert=TRUE)

    if(var.penalty == 'sandwich') f$var.from.info.matrix <- v
    # Claude Sonnet 5.6 2026-12-27          5 lines
    # With random effects the information matrix also has the variance
    # parameters.  Get the effective d.f. from v and the penalty matrix; the
    # deviances already exclude the penalty, so no refit is needed for LR
    if(length(cluster)) {
      w    <- reEffDF(v, penalty.matrix, nrp, var.penalty)
      dag  <- w$dag
      f$var <- w$var
      lr   <- f$stats["Model L.R."]
    } else {
      f.nopenalty <-
          fitter(X, Y, family=family, offset=offs,
                 cluster=cluster, mre=mix_re,
                 Z=Z, ytrans=ytrans,
                 initial=f$coef, maxit=1,
                 weights=weights, normwt=normwt)
      ##  info.matrix.unpenalized <- solvet(f.nopenalty$var, tol=tol)
      info.matrix.unpenalized <- infoMxop(f.nopenalty$info.matrix)
      ## Why can't just just come from f$info.matrix ??
      dag <- Matrix::diag(info.matrix.unpenalized %*% v)
      f$var <- if(var.penalty == 'simple') v else
         v %*% info.matrix.unpenalized %*% v
      lr   <- f.nopenalty$stats["Model L.R."]
    }
    f$effective.df.diagonal <- dag
    df   <- sum(dag[-(1:nrp)])
    pval <- 1 - pchisq(lr, df)
    f$stats[c('d.f.','Model L.R.','P')] <- c(df, lr, pval)
  }
  ass <- if(xpres) DesignAssign(atr, nrp, Terms) else list()
  # Claude Sonnet 5 2026-11-17          entire block
  # Extend ass so a yde variable's tau columns are tested JOINTLY with
  # its ordinary (main-formula) effect in anova()'s Wald tests, when
  # that variable's name also appears in the main formula (the common
  # case: a predictor with both an ordinary and a Y-dependent effect).
  # zassign maps each yde-formula variable to its own 1..qyde column
  # positions within Z; tau's actual column order is column-major over
  # ytransmat's columns (see tauname's own construction in orm.fit.r --
  # as.vector(outer(zname, ytransname, ...))), so variable v's q_v
  # Z-columns appear q_v times, once per ytrans column, each shifted by
  # (m - 1) * qyde.
  if(xpres && length(qyde) && qyde > 0) {
    myde <- ncol(f$ytransmat)
    for(vn in names(zassign)) {
      if(vn %nin% c('(Intercept)', 'Intercept') && vn %in% names(ass)) {
        zpos   <- zassign[[vn]]
        taupos <- as.vector(outer(zpos, (0 : (myde - 1)) * qyde, '+'))
        ass[[vn]] <- c(ass[[vn]], nrp + ncol(X) + taupos)
      }
    }
  }

  if(xpres) {
    if(linear.predictors) names(f$linear.predictors) <- names(Y)
    else
        f$linear.predictors <- NULL

      if(se.fit) {
        nx <- ncol(X)
        X  <- cbind(1, X)
        v  <- infoMxop(info, i=c(f$interceptRef, (nrp + 1) : (nrp + nx)), B=t(X))
        se <- drop(sqrt((t(v) * X) %*% rep(1, nx + 1)))
        names(se) <- names(Y)
        f$se.fit <- se
      }
  }
  clusterInfo <- if(length(cluster))
                   list(cluster = if(x) cluster, n=f$ncluster,
                        name=clustername, mix_re = if(x) mix_re, mix_rename=mix_rename)
  f$ncluster <- NULL
  f <- c(f, list(call=call, Design=if(xpres)atr, clusterInfo=clusterInfo,
                 scale.pred=if(f$family=='logistic') c("log odds", "Odds Ratio") else
                   if(f$family=='loglog') c("log hazard", "Hazard Ratio"),
                 terms=Terms, assign=ass, na.action=nact) )
  # Claude Opus 5.5 2026-12-18          9 lines
  if(checkorder > 0) {
    if(! length(qyde) || qyde == 0)
      warn_once('checkorder is ignored when yde is absent; fits are guaranteed to have decreasing cumulative probabilities')
    else if(! ormCheckOrder(f, Z, nx=if(xpres) ncol(X) else 0L) &&
            checkorder >= 2) {
      f$fail <- TRUE
      warning('Estimated P(Y>=y | X,Z) is not always decreasing in y')
    }
  }
  class(f) <- c("orm","rms")
  f
}

# Claude Opus 5.5 2026-12-18          entire function
# For an orm fit with Y-dependent effects, checks that the estimated
# P(Y >= y | X, Z) decreases in y for every unique row of Z.  With
# eta_j = alpha_j + X beta + Z tau g(y_j) (y_j = ylevels[j + 1]) and F
# increasing, this holds when eta_{j+1} - eta_j =
# (alpha_{j+1} - alpha_j) + z tau (g(y_{j+1}) - g(y_j)) <= 0 for all
# adjacent cutoffs.  X beta (and any random effect) cancels, and since
# the fitted distribution is constant between cutoffs only adjacent
# pairs of observed cutoffs matter.  Prints a report and returns
# TRUE if no violations were found.
ormCheckOrder <- function(f, Z, nx, tol=1e-8) {
  k     <- f$non.slopes
  G     <- f$ytransmat
  m     <- ncol(G)
  q     <- ncol(Z)
  cof   <- f$coefficients
  alpha <- cof[1 : k]
  Tau   <- matrix(cof[k + nx + seq_len(q * m)], nrow=q, ncol=m)
  yl    <- f$yunique
  cat('\nCheck of decreasing P(Y>=y | X,Z) in y\n\n')
  if(k < 2) {
    cat('Only one intercept; no adjacent cutoffs to check\n\n')
    return(invisible(TRUE))
  }
  dal   <- diff(alpha)                             # k-1, normally < 0
  C     <- Tau %*% t(diff(G[2 : (k + 1), , drop=FALSE]))  # q x (k-1)
  Zu    <- unique(unname(Z))
  nz    <- nrow(Zu)
  npair <- k - 1L
  # Process cutoff pairs in blocks to bound memory when nz and k are large
  nzbad  <- integer(npair)    # no. of unique Z rows out of order, per pair
  maxinc <- rep(-Inf, npair)  # largest eta_{j+1} - eta_j, per pair
  zbad   <- logical(nz)       # unique Z rows out of order at any pair
  bs     <- max(1L, floor(5e6 / nz))
  for(st in seq(1L, npair, by=bs)) {
    j  <- st : min(npair, st + bs - 1L)
    S  <- Zu %*% C[, j, drop=FALSE]
    S  <- S + rep(dal[j], each=nz)
    B  <- S > tol
    nzbad[j]  <- colSums(B)
    maxinc[j] <- apply(S, 2, max)
    zbad      <- zbad | rowSums(B) > 0
  }
  nbad <- sum(nzbad)
  cat('Unique rows of Z:', nz, '  Adjacent pairs of Y cutoffs:', npair,
      '  Unique (Z, y) combinations:', nz * npair, '\n')
  if(nbad == 0) {
    cat('Estimated P(Y>=y | X,Z) is decreasing in y for all observed Z\n\n')
    return(invisible(TRUE))
  }
  fm <- function(x) format(x, digits=4)
  cat('Out-of-order (Z, y) combinations:', nbad,
      paste0('(', fm(100 * nbad / (nz * npair)), '%)'), '\n')
  cat('Y cutoff pairs with any out-of-order Z:', sum(nzbad > 0), 'of', npair, '\n')
  cat('Unique Z rows out of order at any y:', sum(zbad), 'of', nz, '\n')
  cat('Largest increase in the linear predictor from one cutoff to the next:',
      fm(max(maxinc)), '\n\n')
  w  <- which(nzbad > 0)
  w  <- w[order(-maxinc[w])]
  nw <- min(10L, length(w))
  d  <- data.frame(y.lower      = yl[w[1 : nw] + 1L],
                   y.upper      = yl[w[1 : nw] + 2L],
                   n.Z.out      = nzbad[w[1 : nw]],
                   max.increase = signif(maxinc[w[1 : nw]], 4),
                   alpha.diff   = signif(dal[w[1 : nw]], 4))
  cat(if(length(w) > nw) paste('Worst', nw, 'of', length(w)) else 'All',
      'out-of-order cutoff pairs (P(Y>=y.upper) > P(Y>=y.lower) for n.Z.out unique Z rows):\n\n')
  print(d, row.names=FALSE)
  cat('\nConsider binning Y (e.g., Hmisc::cutGn) or a simpler ytrans\n\n')
  invisible(FALSE)
}

print.orm <- function(x, digits=4, r2=c(0,2,4), coefs=TRUE, pg=FALSE,
                      intercepts=x$non.slopes < 10,
                      title, ...) {

  if(length(x$fail) && x$fail) {
    cat('\nFit failed\n\n')
    return(invisible())
  }
  
  if(missing(title)) {
    title <- switch(x$family,
                    logistic = 'Logistic (Proportional Odds)',
                    probit = 'Probit',
                    cauchit = 'Cauchy',
                    loglog  = '-log-log',
                    cloglog = 'Complementary log-log')
    title <- paste(title, 'Ordinal Regression Model')
  }

  z <- list()

  lf <- length(x$freq)
  if(lf > 3 && lf <= 20)
    z <- c(z, list(prModItem('print', list(x$freq),
                             title='Frequencies of Responses')))
  if(length(x$nmiss))   ## for backward compatibility
    z <- c(z, list(prModItem('print', list(x$nmiss),
                             title='Frequencies of Missing Values Due to Each Variable')))
  else if(length(x$na.action))
    z <- c(z, list(prModItem(paste('naprint', class(x$na.action), sep='.'),
                             list(x$na.action))))

  ns <- x$non.slopes
  ## coefficient intercepts kept: (fit.mult.impute)
  cik <- attr(x$coef, 'intercepts')  # esp. for fit.mult.impute
  if(length(cik) && intercepts) {
    warn_once('intercepts=TRUE not implemented for fit.mult.impute objects')
    intercepts <- FALSE
  }

  pm <- x$penalty.matrix
  penaltyFactor <- NULL
  if(length(pm)) {
    psc <- if(length(pm) == 1) sqrt(pm)
    else
      sqrt(diag(pm))
    penalty.scale <- c(rep(0, ns), psc)
    cof <- matrix(x$coef[-(1 : ns)], ncol=1)
    ## This logic does not handle fit.mult.impute objects
    z <- c(z, list(prModItem('print', list(as.data.frame(x$penalty, row.names='')),
                             title='Penalty factors')))
    penaltyFactor <- as.vector(t(cof) %*% pm %*% cof)
  }
  vv <- Matrix::diag(vcov(x, intercepts=if(intercepts) 'all' else 'none'))
  if(! intercepts) {
    nints <- if(!length(cik)) ns else {
      if(length(cik) == 1 && cik ==0) 0 else length(cik)
    }
    ints.to.delete <- if(ns == 0 || nints == 0) integer(0) else 1:nints
    vv <- c(rep(NA, nints), vv)
  }
  cof   <- x$coef
  stats <- x$stats

  maxd <- stats['Max Deriv']
  ci   <- x$clusterInfo
  xnm  <- x$info.matrix$xname
  # clusterInfo also defined by robcov with after-fit clustering
  sigmathere <- length(ci) && length(xnm) && any(xnm == 'log(sigma)')
  sigma2there <- sigmathere && any(xnm == 'sigma2')

  sigmafmt <- function(sigma, se, log=TRUE) {
    if(is.na(se)) return(formatNP(signif(sigma, 4), lang=prType()))
    z <- qnorm(0.975)
    if(log) {
      mmoe  <- exp(z * se)
      sig <- c(sigma, sigma / mmoe, sigma * mmoe)
    } else {
      moe <- z * se
      sig <- c(sigma, sigma - moe, sigma + moe)
    }
    r <- if(sigma > 0.001) round(sig, 4) else formatNP(signif(sig, 4), lang=prType())
    # Claude Sonnet 5 2026-11-22
    # Matches rmsb::bormFmtCI()'s own convention (point estimate at
    # normal size; "[lower, upper]", numbers included, in a smaller
    # font for non-plain output) -- found while auditing this
    # "point [lower, upper]" shape for consistency across orm/borm/
    # blrm; this was the one place in rms itself with that shape and
    # no such treatment at all. rmsb's own bormFmtCI() isn't callable
    # from here (rms does not depend on rmsb), so this ports the same
    # small piece of logic rather than sharing code across packages.
    lang <- prType()
    tailstr <- paste0(" [", r[2], ", ", r[3], "]")
    if(lang != 'plain') tailstr <- markupSpecs[[lang]][['smaller2']](tailstr)
    paste0(r[1], tailstr)
    }

  re_cov <- if(sigmathere) infoMxop(x$info.matrix, i='sigma_parameters')
  sigmasum <- if(sigmathere) {
    sigma  <- if(sigma2there) x$sigma1 else x$sigma
    se     <- if(sigma2there) sqrt(re_cov[1,1]) else sqrt(re_cov)
    sigmafmt(sigma, se)   # retrieves x$sigma1 if sigma not there
    }
  sigma1sum <- if(sigma2there) sigmasum
  if(sigma2there) sigmasum <- NULL
  sigma2sum <- if(sigma2there) {
    se     <- sqrt(re_cov[2,2])
    sigmafmt(x$sigma2, se, log=FALSE)
    }

  frq  <- if(length(x$freq) < 4) x$freq

  Ncens <- x$Ncens1
  if(! length(Ncens)) {ce <- ced <- NULL}
  else {
    if(sum(Ncens > 0) == 1) {   # only one type of censoring; be concise
    cthere   <- which(Ncens > 0)
    censtype <- c('L', 'R', 'I')[cthere]
    ce       <- paste0(censtype, '=', Ncens[cthere])
    ced      <- NULL
    } else {
      L     <- if(Ncens[1] > 0) paste0('L=', Ncens[1])
      R     <- if(Ncens[2] > 0) paste0('R=', Ncens[2])
      int   <- if(Ncens[3] > 0) paste0('I=', Ncens[3])
      ce    <- if(sum(Ncens) > 0) sum(Ncens)
      ced   <- if(sum(Ncens) > 0)
                 paste0(paste(c(L, R, int), collapse=', '))
    }
  }

  if(! length(stats)) {
    r2m <- R2Measures(NA, NA, 2, 2)
    statsnam <- c("Obs", "ESS", "Distinct Y", "Median Y", "Max Deriv",
            "Model L.R.", "d.f.", "P", "Score", "Score P",
            "rho", "Dxy", "R2", names(r2m), "g", "gr", "pdm", "Brier")
    stats <- rep(NA, length(statsnam))
    names(stats) <- statsnam
    }

  misc <- reListclean(Obs           = stats['Obs'],
                      ESS           = round(stats['ESS'], 1),
                      Censored      = ce,
                      ' '           = ced,
                      'Distinct Y'    = stats['Distinct Y'],
                      'Cluster on'  = ci$name,
                      Clusters      = ci$n,
                      'sigma gamma' = sigmasum,
                      sigma1        = sigma1sum,
                      sigma2        = sigma2sum,
                      'Median Y'    = stats['Median Y'],
                      'max |deriv|' = maxd)
  if(length(x$freq) < 4) {
    names(x$freq) <- paste(if(prType() == 'latex') '~~' else ' ',
                           names(x$freq), sep='')
    misc <- c(misc[1], x$freq, misc[-1])
  }

  lr   <- reListclean('LR chi2'    = stats['Model L.R.'],
                   'd.f.'       = round(stats['d.f.'],3),
                   'P(> chi2)' = stats['P'],
                   'Score chi2' = stats['Score'],
                   'P(> chi2)' = stats['Score P'],
                   Penalty      = penaltyFactor,
                   dec          = c(2,NA,-4,2,-4,2))
  newr2 <- grepl('R2\\(', names(stats))
  disc <- reListclean(R2=if(0 %in% r2) stats['R2'],
                      namesFrom = if(any(newr2)) stats[newr2][setdiff(r2, 0)],
                      g         = if(pg) stats['g'],
                      gr        = if(pg) stats['gr'],
                      '|P(Y>=median)-0.5|' = stats['pdm'],
                      Brier     = stats['Brier'],
                      dec       = 3)
  if(any(newr2)) names(disc)[names(disc) == 'R2m'] <- names(stats[newr2])

  discr <-reListclean(rho = stats['rho'],
                      Dxy = stats['Dxy'],
                      dec = 3)

  headings <- c('',
                'Model Likelihood\nRatio Test',
                'Discrimination\n Indexes',
                if(length(discr)) 'Rank Discrim.\nIndexes')
  # discr is empty if rho is NA (when there is censoring)
  data <- if(length(discr)) list(misc, lr, disc, discr) else list(misc, lr, disc)
  z <- c(z, list(prModItem('stats', list(headings=headings, data=data))))

  if(coefs) {
    if(!intercepts) {
      j   <- - ints.to.delete
      cof <- cof[j]
      vv  <- vv[j]
      if(length(pm)) penalty.scale <- penalty.scale[j]
    }
    z <- c(z, list(prModItem('coefmatrix',
                             list(coef=cof, se=sqrt(vv),
                                  aux=if(length(pm)) penalty.scale,
                                  auxname='Penalty Scale'))))
  }
  prModFit(x, title=title, z, digits=digits,
           coefs=coefs, ...)
}

Mean.orm <- function(object, codes=FALSE, ...) {
  # Claude Sonnet 5 2026-11-20          2 lines
  # A yde-fitted object needs a different closure (ormYdeMean(), in
  # predict.lrm.s) -- Mean.lrm()'s own has no notion of Z/tau at all.
  if(length(object$qyde) && object$qyde > 0) return(ormYdeMean(object, codes=codes))
  Mean.lrm(object, codes=codes, ...)
}

Quantile.orm <- function(object, codes=FALSE, ...)
{
  # Claude Sonnet 5 2026-11-20          2 lines
  # A yde-fitted object needs ormYdeQuantile() (predict.lrm.s) -- this
  # function's own shift-trick lb has no notion of Z/tau at all.
  if(length(object$qyde) && object$qyde > 0) return(ormYdeQuantile(object, codes=codes))
  ns <- object$non.slopes
  if(ns < 2)
    stop('using this function only makes sense for >2 ordered response categories')
  if(codes) vals <- 1:length(object$freq)
  else {
    vals <- object$yunique
    if(! length(vals)) vals <- names(object$freq)
    vals <- as.numeric(vals)
    if(any(is.na(vals)))
      stop('values of response levels must be numeric for codes=FALSE')
  }
  f <- function(q=numeric(0), lp=numeric(0), X=numeric(0),
                intercepts=numeric(0), slopes=numeric(0),
                info=numeric(0), values=numeric(0),
                interceptRef=integer(0), trans=trans, conf.int=0,
                method=c('interpolated', 'discrete'))
  {
    inverse <- eval(trans[2])
    cumprob <- eval(trans[1])
    deriv   <- eval(trans[5])
    ## Uses the first derivative that doesn't need the f argument

    ns <- length(intercepts)
    method <- match.arg(method)
    lp <- if(length(lp)) lp - intercepts[interceptRef] else matxv(X, slopes)
    lb <- matrix(sapply(intercepts, '+', lp), ncol = ns)
    if(method == 'interpolated'){
      m.yvals <- matrix(NA, nrow = nrow(lb), ncol = ns + 2)
      cp <- cbind(cumprob(lb), 0)
      for(j in 1:nrow(lb)){
        ws <- c(0, (cp[j, -ns-1] - cp[j, 1]) / (cp[j, ns] - cp[j, 1]), 1)
        m.yvals[j,] <- (1 - ws) * c(values[1], values) + ws * c(values, values[ns + 1])
      }
      # Claude Sonnet 5.6 High 2026-12-28          5 lines
      # approx() would drop NA points and interpolate between the two ends
      z  <- sapply(1:nrow(lb),
                   function(i) if(anyNA(cp[i,])) rep(NA_real_, length(q)) else
                     approx(c(1, cp[i,]), m.yvals[i,],
                            xout = cumprob(inverse(1 - q)), rule = 2)$y)
    }
    if(method == 'discrete'){
      m.cdf <- cbind(1 - cumprob(lb), 1)
      id <- apply(m.cdf, 1, FUN=function(x) {min(which(x >= q))[1]})
      z <- values[id]
      # Claude Sonnet 5.6 High 2026-12-28          1 lines
      z[is.na(rowSums(m.cdf))] <- NA
    }
    names(z) <- names(lp)
    if(conf.int) {
      if(! length(X)) stop('when conf.int > 0 must provide X')
      lb.se <- matrix(NA, ncol = ns, nrow = nrow(X))
      # info.inverse <- infoMxop(info, invert=TRUE)
      idx <- which(names(c(intercepts, slopes)) %in% colnames(X))
      dlb.dtheta <- as.matrix(cbind(1, X))
      for(i in 1:ns){
        # v.i <- info.inverse[c(i, idx), c(i, idx)]
        # lb.se[, i] <- sqrt(diag(dlb.dtheta %*% v.i %*% t(dlb.dtheta)))
        # Compute (i, idx) portion of info inverse, multiplied by t(dlb.dtheta)
        v.i        <- infoMxop(info, i=c(i, idx), B=t(dlb.dtheta))
        lb.se[, i] <- sqrt(Matrix::diag(dlb.dtheta %*% v.i))
      }
      w <- qnorm((1 + conf.int) / 2)
      ci.ub <- matrix(sapply(1:ns, FUN=function(i) {1 - cumprob(lb[, i] - w * lb.se[, i])}), ncol = ns)
      ci.lb <- matrix(sapply(1:ns, FUN=function(i) {1 - cumprob(lb[, i] + w * lb.se[, i])}), ncol = ns)
      if(method == 'interpolated'){
        z.ub <- sapply(1:nrow(lb),
                       function(i) approx(c(1, 1 - ci.lb[i,], 0), m.yvals[i,],
                                          xout = cumprob(inverse(1 - q)),
                                          rule = 2)$y)
        z.lb <- sapply(1:nrow(lb),
                       function(i) approx(c(1, 1 - ci.ub[i,], 0), m.yvals[i,],
                                          xout = cumprob(inverse(1 - q)),
                                          rule = 2)$y)
      }
      if(method == 'discrete'){
        id <- apply(cbind(ci.lb, 1), 1, FUN=function(x) {min(which(x >= q))[1]})
        z.ub <- values[id]
        id <- apply(cbind(ci.ub, 1), 1, FUN=function(x) {min(which(x >= q))[1]})
        z.lb <- values[id]
      }
      # Claude Sonnet 5.6 High 2026-12-28          3 lines
      miss <- is.na(rowSums(ci.lb) + rowSums(ci.ub))
      z.lb[miss] <- NA
      z.ub[miss] <- NA
      attr(z, 'limits') <- list(lower = z.lb,
                                upper = z.ub)
    }
    z
  }
  # Pass expressions instead of functions because sometimes R loses the stats:: environment for things such as
  # the C function called by plogis or qlogis
  trans <- object$famfunctions
  ir    <- object$interceptRef
  if(! length(ir)) ir <- 1
  formals(f) <- list(q=numeric(0), lp=numeric(0), X=numeric(0),
                     intercepts=object$coef[1:ns],
                     slopes=object$coef[-(1 : ns)],
                     info=object$info.matrix,
                     values=vals, interceptRef=ir, trans=trans,
                     conf.int=0, method=c('interpolated', 'discrete'))
  f
}

ExProb <- function(object, ...) UseMethod("ExProb")

ExProb.orm <- function(object, codes=FALSE, ...)
{
  # Claude Sonnet 5 2026-11-20          2 lines
  # A yde-fitted object needs ormYdeExProb() (predict.lrm.s) -- this
  # function's own shift-trick xb has no notion of Z/tau at all.
  if(length(object$qyde) && object$qyde > 0) return(ormYdeExProb(object, codes=codes))
  ns <- object$non.slopes
  if(codes) vals <- 1:length(object$freq)
  else {
    vals <- as.numeric(object$yunique)
    if(any(is.na(vals)))
      stop('values of response levels must be numeric for codes=FALSE')
  }
  f <- function(lp=numeric(0), X=numeric(0), y=NULL,
                intercepts=numeric(0), slopes=numeric(0),
                info=numeric(0), values=numeric(0),
                interceptRef=integer(0), cumprob=NULL, yname=NULL,
                conf.int=0)
  {
    cumprob <- eval(cumprob)
    lp <- if(length(lp)) lp - intercepts[interceptRef] else matxv(X, slopes)
    prob <- cumprob(sapply(c(1e30, intercepts), '+', lp))
    dim(prob) <- c(length(lp), length(values))
    if(! length(y)) {
      colnames(prob) <- paste('Prob(Y>=', values, ')', sep='')
      y <- values
      result <- structure(list(y=values, prob=prob, yname=yname),
                       class='ExProb')
    }
    else {
      p <- t(apply(prob, 1,
                 function(probs) {
                   pa <- approx(values, probs, xout=y,
                                f=1, method='constant')$y
                   pa[y < min(values)] <- 1.
                   pa[y > max(values)] <- 0.
                   pa
                 } ) )
      if(length(y) > 1) {
        colnames(p) <- paste('Prob(Y>=', y, ')', sep='')
        p <- list(y=y, prob=p)
      }
      result <- structure(drop(p), class='ExProb')
    }
    if(conf.int){
      if(! length(X)) stop('must specify X if conf.int > 0')
      index <- sapply(y, FUN=function(x) {if(x <= min(values)) result <- 1
      else if(x >= max(values)) result <- length(values)
      else which(x <= values)[1] - 1})
      # info.inverse <- as.matrix(solve(info))
      idx <- which(names(c(intercepts, slopes)) %in% colnames(X))
      dlb.dtheta <- as.matrix(cbind(1, X))
      lb.se <- sapply(1:length(y), function(i)
        # diag(dlb.dtheta %*% info.inverse[c(index[i], idx), c(index[i], idx)] %*% t(dlb.dtheta))
        Matrix::diag(dlb.dtheta %*% infoMxop(info, i=c(index[i], idx), B=t(dlb.dtheta)))
        )
      lb.se <- matrix(sqrt(lb.se), ncol = length(y))
      m.alpha <- c(intercepts, slopes)[index]
      lb <- matrix(sapply(m.alpha, '+', lp), ncol = length(y))
      ci.ub <- matrix(sapply(1:length(y), FUN=function(i)
      {cumprob(lb[, i] + qnorm((1 + conf.int) / 2) * lb.se[, i])}), ncol = length(y))
      ci.lb <- matrix(sapply(1:length(y), FUN=function(i)
      {cumprob(lb[, i] - qnorm((1 + conf.int) / 2) * lb.se[, i])}), ncol = length(y))
      ci.ub[, which(y <= min(values))] <- ci.lb[, which(y <= min(values))] <- 1
      ci.ub[, which(y >= max(values))] <- ci.lb[, which(y >= max(values))] <- 0
      if(length(y) > 1)
        colnames(ci.ub) <- colnames(ci.lb) <- colnames(result$prob)
      attr(result, 'limits') <- list(lower = ci.lb,
                                     upper = ci.ub)
    }
    result
  }

  formals(f) <- list(lp=numeric(0), X=numeric(0), y=NULL,
                     intercepts=object$coef[1:ns],
                     slopes=object$coef[-(1 : ns)],
                     info=object$info.matrix, values=vals,
                     interceptRef=object$interceptRef,
                     cumprob=object$famfunctions[1],
                     yname=all.vars(object$terms)[1],
                     conf.int=0)

  f
}

plot.ExProb <- function(x, ..., data=NULL,
                        xlim=NULL, xlab=x$yname, ylab=expression(Prob(Y>=y)),
                        col=par('col'), col.vert='gray85',
                        pch=20, pch.data=21,
                        lwd=par('lwd'), lwd.data=lwd, lty.data=2, key=TRUE)
  {
    xlab <- xlab
    Y <- x[[2]]
    x <- x[[1]]
    if(!length(xlim)) xlim <- range(x)
    plot(0, 0, xlim=xlim, ylim=c(0,1), type='n', xlab=xlab, ylab=ylab, ...)
    if(!is.matrix(Y)) Y <- matrix(Y, nrow=1)
    xpts <- ypts <- numeric(0)
    for(i in 1:nrow(Y)) {
      y <- Y[i,]
      segments(x, y, x, c(y[-1], 0), col=col.vert)
      segments(x[-length(x)], y[-1], x[-1], y[-1], col=i, lwd=lwd)
      points(x, y, pch=pch, col=i)
      if(length(data)) { xpts <- c(xpts, x); ypts <- c(ypts, y) }
    }
    if(!length(data)) return(invisible())
    if(!is.list(data)) {
      groups <- rep(' ', length(data))
      Y      <- nomiss(data)
    } else {
      if(!is.list(data) || length(data) < 2) stop('inappropriate data=')
      data <- nomiss(data)
      groups <- data[[1]]
      Y      <- data[[2]]
    }
    i      <- 0
    for(g in unique(groups)) {
      i <- i + 1
      s <- groups == g
      y <- nomiss(Y[s])
      x <- sort(unique(y))
      f <- c(1., 1. - cumsum(table(y)) / length(y))
      if(x[1] > min(Y)) {
        x <- c(min(Y), x)
        f <- c(1.,     f)
      }
      y <- f[-length(f)]
      segments(x,             y,     x,     c(y[-1], 0),
               col=col.vert, lty=lty.data)
      segments(x[-length(x)], y[-1], x[-1], y[-1],
               col=i, lty=lty.data, lwd=lwd.data)
      points(x, y, pch=pch.data, col=i)
      xpts <- c(xpts, x); ypts <- c(ypts, y)
    }
    if(key && is.list(data))
      putKeyEmpty(xpts, ypts,
                  labels=unique(groups),
                  col=1:i, xlim=xlim, grid=FALSE)
    invisible()
  }

## -----------------------------------------------------------------------
## print.orm was rewritten to use prModItem() (rmsMisc.s) instead of
## hand-built z[[k]] <- list(type=..., ...) items with a manually
## tracked k <- k + 1 counter -- part of a broader, explicitly requested
## refactor across every print.* method that calls prModFit(). No bugs
## were found in print.orm itself during this pass. Every original
## comment within print.orm (the fit.mult.impute notes, the censoring-
## type comment, the discr/rho comment) is preserved unchanged in place.
##
## Deliberately NOT changed here, matching the same item already flagged
## in print.lrm: `names(x$freq) <- paste(if(prType() == 'latex') '~~'
## else ' ', ...)` -- a two-way latex/else spacing check missing a
## dedicated typst case. Cosmetic, not broken output, so not treated as
## one of the "errors" this pass was scoped to fix -- flagged here for a
## possible separate, explicit decision alongside print.lrm's identical
## pattern.
##
## Mean.orm, Quantile.orm, ExProb/ExProb.orm, and plot.ExProb, all
## later in this file, are unrelated and were not touched -- none of
## them are print.* methods calling prModFit().
## -----------------------------------------------------------------------

# Claude Sonnet 5.6 2026-12-27          15 lines
# Effective d.f. and covariance matrix for a penalized random-effects fit.
# v is the covariance matrix of intercepts and regression coefficients from the
# penalized information matrix H = I + P, after removing the random-effect
# variance parameters.  diag(I H^-1) = 1 - diag(P H^-1), and P is zero except
# for the regression coefficients, which follow the ns intercepts
reEffDF <- function(v, penalty.matrix, ns, var.penalty='simple') {
  v   <- as.matrix(v)
  j   <- ns + seq_len(nrow(penalty.matrix))
  dag <- rep(1., nrow(v))
  dag[j] <- 1. - diag(penalty.matrix %*% v[j, j, drop=FALSE])
  if(var.penalty == 'sandwich')
    v <- v - v[, j, drop=FALSE] %*% penalty.matrix %*% v[j, , drop=FALSE]
  list(dag=dag, var=v)
}
