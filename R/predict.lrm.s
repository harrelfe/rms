predict.lrm <- function(object, ..., 
		type=c("lp","fitted","fitted.ind","mean","x","data.frame",
		"terms", "cterms", "ccterms", "adjto", "adjto.data.frame",
          "model.frame"),
		se.fit=FALSE, codes=FALSE, tmax=NULL)
{
  type <- match.arg(type)
  if(type %nin% c("fitted","fitted.ind", "mean"))
    return(predictrms(object,...,type=type, se.fit=se.fit))
  if(length(tmax) && type != 'mean')
    stop('tmax applies only to type="mean"')

  xb <- predictrms(object, ..., type="lp", se.fit=FALSE)
  rnam <- names(xb)
  ns <- object$non.slopes
  cnam <- names(object$coef[1:ns])
  cumprob <- if(length(object$famfunctions)) eval(object$famfunctions[1]) else plogis
  # Claude Opus 5.5 2026-12-04          1 line
  # type='mean' now supports se.fit=TRUE (delta method; see below)
  if(se.fit && type != 'mean')
    warning('se.fit not supported with type="fitted" or type="fitted.ind"')
  if(ns == 1 & type == "mean")
    stop('type="mean" makes no sense with a binary response')
  if(ns == 1) return(cumprob(xb))
  intcept <- object$coef[1:ns]
  interceptRef <- object$interceptRef
  if(!length(interceptRef)) interceptRef <- 1
  xb <- xb - intcept[interceptRef]
  lp0 <- xb     # pure X*beta, needed for the type='mean' se.fit gradient
  xb <- sapply(intcept, "+", xb)
  P <- cumprob(xb)
  nam <- names(object$freq)
  if(is.matrix(P)) dimnames(P) <- list(rnam, cnam)
  else names(P) <- names(object$coef[1:ns])
  if(type=="fitted") return(P)

  ##type="mean" or "fitted.ind"
  vals <- object$yunique
  P   <- matrix(P, ncol=ns)
  Peq <- cbind(1, P) - cbind(P, 0)
  if(type == "fitted.ind") {
    ynam <- as.character(attr(object$terms, "formula")[2])
    ynam <- paste(ynam, "=", vals, sep="")
    dimnames(Peq) <- list(rnam, ynam)
    return(drop(Peq))
  }
  
  ##type="mean"
  if(codes) vals <- 1:length(object$freq)
  else {
    # Claude Opus 5.5 2026-12-04          1 line
    # Same fallback Mean.lrm() uses when yunique is not stored
    if(! length(vals)) vals <- names(object$freq)
    vals <- as.numeric(vals)
    if(any(is.na(vals)))
      stop('values of response levels must be numeric for type="mean" and codes=F')
  }
  # Claude Opus 5.5 2026-12-04          entire block
  # tmax (restricted mean) and the censoring warning, plus a
  # delta-method se.fit, shared with Mean.lrm()'s own closure via
  # ordMeanValues()/ordMeanGrad() (defined after Mean.lrm()) so the
  # two code paths cannot drift apart. Predict(fun='mean') routes here
  # for an ordinary lrm/orm fit, mirroring how it already uses
  # predict(type='mean', se.fit=) for a yde-fitted orm().
  vals <- ordMeanValues(vals, tmax, P, object$Ncens1)
  m <- drop(Peq %*% vals)
  names(m) <- rnam
  if(! se.fit) return(m)
  famf <- object$famfunctions
  if(! length(famf)) famf <- probabilityFamilies$logistic
  X <- predictrms(object, ..., type='x')
  g <- ordMeanGrad(intcept, lp0, X, vals, eval(famf[5]))
  # A stored full $var (robcov, bootcov, fit.mult.impute) takes
  # precedence, as in vcov.orm(); otherwise use the (sparse) information
  # matrix without forming its inverse
  Vg <- if(length(object[['var']]))
           t(vcov(object, intercepts='all') %*% t(g))
         else {
           info <- object$info.matrix
           if(! length(info))
             stop('fit has neither var nor info.matrix; cannot compute se.fit for type="mean"')
           t(infoMxop(info, B=t(g)))
         }
  se <- sqrt(rowSums(g * as.matrix(Vg)))
  names(se) <- rnam
  list(mean=m, se.fit=se)
}

predict.orm <- function(object, ...,
		type=c("lp","fitted","fitted.ind","mean","quantile","x","data.frame",
		"terms", "cterms", "ccterms", "adjto", "adjto.data.frame",
          "model.frame"),
		se.fit=FALSE, codes=FALSE, tmax=NULL)
{
  type <- match.arg(type)
  # Claude Sonnet 5 2026-11-20          8 lines
  # A yde-fitted orm() object (qyde > 0) needs the Y-dependent (tau)
  # contribution included -- predict.lrm()/predictrms() know nothing
  # about it (no modifications to lrm() or its own methods; see
  # orm-yde-design.md section b.4). Route EVERY type through
  # ormPredictYde() when yde is active, not just the types it happens to
  # implement -- letting an unimplemented type fall through to
  # predict.lrm()/predictrms() would silently build a linear predictor
  # missing the Y-dependent contribution instead of erroring (confirmed
  # this was happening for type='fitted'/'mean' before this fix).
  # ormPredictYde() itself decides what's implemented vs. stops.
  if(length(object$qyde) && object$qyde > 0) {
    # Claude Opus 5.5 2026-12-20          1 line
    if(length(tmax) && type != 'mean') stop('tmax applies only to type="mean"')
    return(ormPredictYde(object, ..., type=type, se.fit=se.fit, codes=codes, tmax=tmax))
  }
  predict.lrm(object, ..., type=type, se.fit=se.fit, codes=codes, tmax=tmax)
}

##' Y-Dependent-Effect-Aware Prediction for an `orm()` Fit Using `yde`/`ytrans`
##'
##' Internal helper for [predict.orm()]: implements `type='lp'` and
##' `type='x'` for a `yde`-fitted `orm()` object, adding the Y-dependent
##' (`tau`) contribution that [predict.lrm()]/[predictrms()] know
##' nothing about. Reuses [predictrms()]'s existing `second=TRUE`
##' mechanism (built for [rmsb::blrm()]'s own `ppo`, reading
##' `object$zDesign`/`object$zassign`/`object$zsformula`) to build the
##' `yde`-only design matrix from `newdata`, rather than a second,
##' hand-rolled `Design()`/`model.matrix()` implementation -- the
##' analog, for an MLE fit, of [bormPredictYde()] in `rmsb`. `kint`/
##' `ycut` indexing follows the same convention already used by
##' [Predict()] and [rmsb::predict.blrm()]: `kint <- which(yunique ==
##' ycut) - 1` lands on the same 1-based index that both `coef(object)`'s
##' alpha slice uses (alpha index `i` <-> `yunique[i + 1]`, confirmed
##' from how `iname`/`ylev` are built in `orm.fit`). `object$ytransmat`
##' itself has `k+1` rows, not `k` (Claude Sonnet 5 2026-11-23, matching
##' `rmsb::borm()`'s own convention): row 1 is the baseline Y level
##' (`yunique[1]`, with no intercept of its own), so alpha index `i`'s
##' own row is `ytransmat[i + 1, ]`, not `ytransmat[i, ]`.
##' @param object an `orm()` fit object with `qyde > 0`
##' @param type `'lp'` or `'x'`; nothing else is implemented yet
##' @param kint intercept index (1-based); see Details
##' @param ycut alternative to `kint`: a Y value to evaluate the
##'   Y-dependent effect at
##' @author Frank Harrell
##' @noRd
ormPredictYde <- function(object, ..., type, kint=NULL, ycut=NULL, se.fit=FALSE,
                           Zmatrix=TRUE, zcppo=TRUE, fun=NULL, funint=TRUE,
                           codes=FALSE, posterior.summary=NULL, cint=NULL,
                           q=NULL, method=c('interpolated', 'discrete'),
                           tmax=NULL) {
  method <- match.arg(method)
  # Claude Sonnet 5 2026-11-20          4 lines
  # 'fitted'/'fitted.ind'/'mean' are handled by a separate helper,
  # ormYdeFittedMean() (below) -- a different enough computation (all k
  # cutpoints at once, or streamed over them) that threading it through
  # this function's existing single-ycut lp/x logic would be more
  # confusing than two focused functions sharing the same setup.
  # Claude Sonnet 5 2026-11-25
  # type='quantile' added to that same set (ormYdeFittedMean() now also
  # handles it) -- see its own doc comment for why the quantile needs
  # its own per-cutpoint delta-method pass, not a reuse of type='mean''s.
  implemented <- c('lp', 'x', 'fitted', 'fitted.ind', 'mean', 'quantile')
  if(type %nin% implemented)
    stop("type='", type, "' is not yet implemented for an orm() fit using yde/ytrans; ",
         "only ", paste(sQuote(implemented), collapse=', '),
         " are currently supported for such fits")
  if(type == 'quantile' && ! length(q))
    stop("q= must be given for type='quantile'")
  if(se.fit && type == 'x')
    warning('se.fit does not apply to type="x"')
  # Claude Sonnet 5 2026-11-20
  # type='mean' now has a real delta-method se.fit (see
  # ormYdeFittedMean()) -- only 'fitted'/'fitted.ind' still ignore it,
  # matching predict.lrm()'s own (non-yde) convention for those two.
  # type='quantile' (2026-11-25) uses cint directly (see its own branch
  # below -- a quantile's CI comes from inverting confidence BANDS on
  # the probability scale, which is not symmetric around the point
  # estimate the way "point +/- zcrit*se" is, so se.fit alone has no
  # meaningful quantile-scale counterpart here).
  if(se.fit && type %in% c('fitted', 'fitted.ind'))
    warning('se.fit not supported with type="fitted" or "fitted.ind"')
  if(length(fun))
    stop('fun= is not yet implemented for an orm() fit using yde/ytrans')
  # Claude Sonnet 5 2026-11-17
  # funint/codes/posterior.summary/cint are consumed here, as explicit
  # formals, purely so they do NOT fall through to ... and get forwarded
  # to predictrms() below -- predictrms()'s own model.frame() call
  # treats any unrecognized named ... argument as an extra variable to
  # evaluate in newdata, so passing fun=NULL/funint=TRUE etc. straight
  # through (as a first attempt did) crashes with "object 'fun' not
  # found", not a silent no-op. None of these apply to an MLE fit.

  X <- predictrms(object, ..., type='x')
  # Claude Sonnet 5 2026-11-17          2 lines
  # Zmatrix=FALSE: matching predict.blrm()/bormPredictYde()'s own early
  # exit, skip the (second predictrms() call plus) yde design-matrix
  # construction below entirely. zcppo accepted for interface
  # compatibility only, same as bormPredictYde() -- see its own
  # documented reason (tau has no meaningful "unweighted" form).
  if(type == 'x' && ! Zmatrix) return(X)
  Z <- predictrms(object, ..., type='x', second=TRUE)
  n <- NROW(X)

  # Claude Sonnet 5 2026-11-27          entire block
  # When only one row of newdata is predicted but ycut has length > 1,
  # duplicate X/Z to ycut's own length so a single covariate setting
  # can be evaluated at each requested Y cutoff in one call -- the same
  # row-duplication rms::predict.blrm() already does for its own
  # type='x' path (see its ly>1 && nz==1 branch, R/blrm.r in rmsb).
  # Needed by contrast.rms(): it builds exactly one design-matrix row
  # per factor setting, then passes a possibly-longer ycut through
  # unchanged (reported by Frank: contrast(orm_yde_fit, a, b, ycut=
  # 1:3) failed with "ycut must be of length 1 or the number of
  # requested predictions" before this fix, for exactly this reason --
  # the ycut-passing fix to contrast.s on 2026-11-27 made orm's own
  # yde fits reach this code path for the first time, exposing a gap
  # that was always there but never previously exercised). Only
  # applies to type='x' -- type='lp' already disallows a vector ycut
  # outright (one lp per call; see the stop() just below), and
  # 'fitted'/'fitted.ind'/'mean'/'quantile' evaluate every cutpoint at
  # once and never consult ycut at all, so this is unreachable for them
  # anyway (they return before this point -- see the type %in% check
  # just below).
  if(type == 'x' && n == 1L && length(ycut) > 1L) {
    n <- length(ycut)
    X <- X[rep(1L, n), , drop=FALSE]
    Z <- Z[rep(1L, n), , drop=FALSE]
  }

  if(type %in% c('fitted', 'fitted.ind', 'mean', 'quantile'))
    return(ormYdeFittedMean(object, X=X, Z=Z, type=type, codes=codes,
                             se.fit = se.fit && type == 'mean',
                             q=q, method=method, cint=cint, tmax=tmax))

  ylevels   <- object$yunique
  ytransmat <- object$ytransmat
  qyde      <- object$qyde
  myde      <- ncol(ytransmat)

  iref <- object$interceptRef
  if(! length(kint)) kint <- iref
  ycutgiven <- length(ycut) > 0
  if(! ycutgiven) ycut <- ylevels[kint + 1]
  if(ycutgiven) {
    if(type == 'lp' && length(ycut) > 1) stop('ycut may only be a scalar for type="lp"')
    # Claude Sonnet 5 2026-11-22          entire block
    # Fixed bug: for character/non-numeric ylevels this used to do
    # max((1:length(ylevels))[ylevels <= ycut[1]]) - 1, an ALPHABETICAL
    # string comparison, not a lookup by the levels' actual ordinal
    # position. Confirmed directly (reported by Frank from a real
    # fit): with ylevels = c("Home", "In Hospital/Facility",
    # "Vent/ARDS", "Dead"), "Dead" sorts alphabetically before all the
    # others (D < H < I < V), so it is always included in the <= set
    # and always wins the max() -- giving the SAME (wrong) index for
    # ycut="In Hospital/Facility", ycut="Dead", and even a nonexistent
    # ycut="junk", which is why none of these behaved differently and
    # why an invalid ycut never errored. Replaced with match(), an
    # exact lookup by position in ylevels (which IS already in the
    # correct modeled order) -- the same exact-match semantics the
    # numeric branch already used (which(ylevels==ycut[1])), just
    # written so it also works for character/factor ylevels, with no
    # separate branch needed. An unmatched ycut now stops with an
    # informative error instead of silently resolving to some other
    # level's index.
    kint <- match(ycut[1], ylevels) - 1
    if(is.na(kint))
      stop('ycut=', ycut[1], ' does not match any modeled Y level; valid levels are: ',
           paste(ylevels, collapse=', '))
  }

  if(length(ycut) %nin% c(1, n))
    stop('ycut must be of length 1 or the number of requested predictions')
  ycut   <- rep(ycut, length = n)
  rowidx <- match(ycut, ylevels) - 1L
  if(any(is.na(rowidx)))
    stop('ycut has value(s) not matching any modeled Y level: ',
         paste(unique(ycut[is.na(rowidx)]), collapse=', '),
         '; valid levels are: ', paste(ylevels, collapse=', '))
  if(any(rowidx < 1L))
    stop('ycut below the lowest modeled cutpoint has no defined Y-dependent effect')

  expandZ <- function(Zrow, ytransrow) as.vector(outer(Zrow, ytransrow))
  Zexp <- matrix(0., n, qyde * myde)
  # Claude Sonnet 5 2026-11-23
  # rowidx is a 1-based alpha index (1..k); ytransmat now has k+1 rows
  # (row 1 is the baseline Y level, with no intercept of its own), so
  # row (rowidx + 1) is the one that corresponds to a given alpha
  # index -- see orm.fit.r's own identical shift on idx$ia.
  for(i in 1 : n) Zexp[i, ] <- expandZ(Z[i, ], ytransmat[rowidx[i] + 1L, ])
  taunam <- utils::tail(names(coef(object)), qyde * myde)
  colnames(Zexp) <- taunam

  if(type == 'x') return(cbind(X, Zexp))

  ## type == 'lp'
  k    <- object$non.slopes
  p    <- ncol(X)
  qm   <- qyde * myde
  cof  <- coef(object)
  alpha <- cof[rowidx]
  beta  <- cof[(k + 1) : (k + p)]
  tau   <- cof[(k + p + 1) : (k + p + qm)]
  lp <- alpha + (if(p > 0) as.vector(X %*% beta) else 0.) + as.vector(Zexp %*% tau)
  names(lp) <- rownames(X)

  # Claude Sonnet 5 2026-11-17          entire block
  # Delta-method SE: v_i = [one-hot at alpha index rowidx[i] (length
  # k), X[i,], Zexp[i,]], se_i = sqrt(v_i' Vsub v_i), where Vsub is the
  # covariance submatrix for the *distinct* alpha indices actually
  # touched plus all of beta+tau -- requested from infoMxop() by name
  # (its own efficient, non-full-inversion path for an arbitrary index
  # set) rather than inverting the full (possibly huge, k large) info
  # matrix. Needed because Predict()'s default conf.int=0.95 means
  # Pred()'s caller unconditionally reads xx$lower/xx$upper -- without
  # this, a yde-fitted orm() object crashed there ("$ operator is
  # invalid for atomic vectors") on every default-options Predict()
  # call, not just when the user asked for se.fit/conf.int explicitly.
  if(! se.fit && ! length(cint)) return(lp)
  uniq_a <- sort(unique(rowidx))
  idxset <- c(uniq_a, (k + 1) : (k + p + qm))
  Vsub   <- infoMxop(object$info.matrix, i = idxset)
  napos  <- length(uniq_a)
  apos   <- match(rowidx, uniq_a)
  bpos   <- (napos + 1) : (napos + p + qm)
  se <- numeric(n)
  for(i in 1 : n) {
    v <- numeric(napos + p + qm)
    v[apos[i]] <- 1.
    if(p > 0) v[bpos[1 : p]] <- X[i, ]
    v[bpos[(p + 1) : (p + qm)]] <- Zexp[i, ]
    se[i] <- sqrt(drop(v %*% Vsub %*% v))
  }
  if(! length(cint)) return(list(linear.predictors = lp, se.fit = se))
  zcrit <- qnorm((1. + cint) / 2.)
  list(linear.predictors = lp, se.fit = se,
       lower = lp - zcrit * se, upper = lp + zcrit * se)
}

##' Monotone Rearrangement of Exceedance Probabilities Before Quantile Estimation
##'
##' With y-dependent effects `Prob(Y>=y|X)` can increase with `y`.  Sorting
##' the probabilities into decreasing order (Chernozhukov, Fernandez-Val, and
##' Galichon, 2010) makes quantiles well defined and leaves monotonic curves
##' unchanged.  `yqMonoWarn()` issues one warning about curves whose total
##' increase exceeds `getOption('rms.nonmono.tol', 0.01)`.
##' @param P matrix with one distribution per row, `Prob(Y>=y)` in columns
##' @param rise total increase for each distribution
##' @param unit what a row is, for the warning message
##' @noRd
# Claude Sonnet 5.6 High 2026-12-28          15 lines
yqMonoProbs <- function(P) {
  k    <- ncol(P)
  rise <- numeric(nrow(P))
  if(k > 1) {
    d <- P[, -1, drop=FALSE] - P[, -k, drop=FALSE]
    d[d < 0] <- 0
    rise <- rowSums(d)
    i <- which(rise > 0)
    if(length(i)) {
      Q      <- P[i, , drop=FALSE]
      P[i, ] <- matrix(Q[order(row(Q), -Q)], length(i), k, byrow=TRUE)
    }
  }
  list(P=P, rise=rise)
}

# Claude Sonnet 5.6 High 2026-12-28          12 lines
yqMonoWarn <- function(rise, unit) {
  tol  <- getOption('rms.nonmono.tol', 0.01)
  rise <- rise[! is.na(rise)]
  big  <- rise[rise > tol]
  if(length(big))
    warning(sprintf(paste0('Prob(Y>=y) increased with y (negative cell probabilities) by a total of more than %g in ',
                           '%d of %d %s (%.1f%%); median total increase %.3g, maximum %.3g. ',
                           'Quantiles were computed after sorting the probabilities into decreasing order.'),
                    tol, length(big), length(rise), unit, 100 * length(big) / length(rise),
                    median(big), max(big)), call.=FALSE)
  invisible()
}

##' Fitted/Mean Values for a Y-Dependent-Effect `orm()` Fit
##'
##' Internal helper for [ormPredictYde()]: implements `type='fitted'`,
##' `'fitted.ind'`, and `'mean'` for a `yde`-fitted `orm()` object.  All
##' three need the Y-dependent contribution at *every* cutpoint `j`
##' (1..k), unlike [ormPredictYde()]'s own `'lp'`/`'x'` branches, which
##' only ever need one (`ycut`/`kint`). Exploits the same bilinear
##' structure for that: writing `tau` as a `qyde x myde` matrix `Tau`,
##' the Y-dependent contribution at cutpoint `j` is
##' `Z %*% Tau %*% ytransmat[j + 1, ]` (Claude Sonnet 5 2026-11-23:
##' `+ 1` because `ytransmat`'s own row 1 is the baseline Y level, not
##' cutpoint 1 -- see [ormPredictYde()]'s own doc comment), which is
##' bilinear in `i` (observation) and `j` (cutpoint) and so factors
##' into two pieces computed once, independent of `k`: `Xbeta <- X %*%
##' beta` and `W <- Z %*% Tau` (`n x myde`). `'fitted'`/`'fitted.ind'`
##' then build the full `n x k` matrix of cutpoint linear predictors in
##' one matrix product (`W %*% t(ytransmat[-1, ])`), exactly as fast
##' asymptotically as just
##' materializing the `n x k` output requires (confirmed by complexity
##' analysis, not merely assumed -- see `orm-yde-implementation.md`), and
##' difference the resulting cumulative probabilities exactly as
##' [predict.lrm()] already does for an ordinary (non-`yde`) fit.
##' `'mean'` instead uses an algebraic identity -- verified directly by
##' expanding and telescoping [predict.lrm()]'s own
##' `(cbind(1,P)-cbind(P,0)) %*% values` (a general property of
##' category-probabilities-from-cumulative-probabilities, not special to
##' `yde`): `E[Y] = values[1] + sum_j (values[j+1]-values[j]) * Pcum[,j]`
##' -- to accumulate the mean via a loop over the `k` cutpoints that
##' only ever holds an `n`-length vector, rather than ever materializing
##' the full `n x k` matrix. That trades nothing in speed (`cumprob`
##' still genuinely runs `n*k` times either way) for `O(n)` instead of
##' `O(n*k)` peak memory -- the lever that matters for `orm()`'s
##' large-`k` regime. This memory saving is specific to a *scalar*
##' summary like the mean, where the `k` dimension collapses
##' algebraically before anything needs to be stored; it does not apply
##' to `'fitted'`/`'fitted.ind'`, which are asked to return the full
##' per-category table.
##' @param object a `yde`-fitted `orm()` object
##' @param X the `n x p` main-effect design matrix, as returned by
##'   `predictrms(object, ..., type='x')`
##' @param Z the `n x qyde` `yde` design matrix, as returned by
##'   `predictrms(object, ..., type='x', second=TRUE)`
##' `type='mean'`'s `se.fit=TRUE` path is a genuinely different, separate
##' code path from its point-estimate-only one (Frank's explicit request:
##' keep the fastest, `O(n)` computation for the common case where SE
##' isn't wanted, even though that means two code paths instead of one).
##' It needs the full `n x k` matrix regardless, since the delta-method
##' gradient has a nonzero entry for every alpha (every cutpoint
##' contributes to the mean, unlike `'lp'`/`'fitted.ind'`, where
##' [ormPredictYde()]'s own `se.fit` code gets away with a small "touched
##' indices" subset) -- not a new cost `yde` introduces: [Mean.lrm()]'s
##' existing (non-`yde`) `conf.int` code already pays this same `O(n*k)`
##' cost via the same `infoMxop(..., B=)` mechanism reused here, just
##' with `qm` extra `tau` columns appended to `dmean.dtheta`, computed via
##' the same bilinear identity as the point estimate
##' (`d(mean)/d(tau) = Z \%o\% (dmean.dalpha \%*\% ytransmat[-1, ])`,
##' verified by direct differentiation of the telescoping identity
##' above; `ytransmat`'s own row 1, the baseline Y level, is dropped
##' for the same reason as elsewhere in this function).
##' @param object a `yde`-fitted `orm()` object
##' @param X the `n x p` main-effect design matrix, as returned by
##'   `predictrms(object, ..., type='x')`
##' @param Z the `n x qyde` `yde` design matrix, as returned by
##'   `predictrms(object, ..., type='x', second=TRUE)`
##' @param type `'fitted'`, `'fitted.ind'`, or `'mean'`
##' @param codes see [predict.lrm()]'s own `codes` argument (only used
##'   by `type='mean'`)
##' @param se.fit only used by `type='mean'`; delta-method standard
##'   error of the mean (see Details)
##' @author Frank Harrell
##' @noRd
ormYdeFittedMean <- function(object, X, Z, type, codes=FALSE, se.fit=FALSE,
                              q=NULL, method='interpolated', cint=NULL,
                              tmax=NULL) {
  ylevels   <- object$yunique
  ytransmat <- object$ytransmat
  qyde      <- object$qyde
  myde      <- ncol(ytransmat)
  k         <- object$non.slopes
  p         <- ncol(X)
  qm        <- qyde * myde
  cof       <- coef(object)
  alpha     <- cof[1 : k]
  beta      <- cof[(k + 1) : (k + p)]
  tau       <- cof[(k + p + 1) : (k + p + qm)]
  # Claude Sonnet 5 2026-11-20
  # Tau's flattening order matches ormPredictYde()'s own expandZ()/
  # as.vector(outer(Zrow, ytransrow)) convention (column-major by
  # ytrans column), so matrix(tau, qyde, myde) (default byrow=FALSE)
  # reconstructs Tau[q, m] correctly -- confirmed, not assumed, from
  # that existing code's own comment on the flattening order.
  Tau   <- matrix(tau, nrow = qyde, ncol = myde)
  Xbeta <- if(p > 0) as.vector(X %*% beta) else 0.
  W     <- Z %*% Tau   # n x myde -- independent of k, computed once
  cumprob <- if(length(object$famfunctions)) eval(object$famfunctions[1]) else plogis
  n    <- NROW(X)
  rnam <- rownames(X)

  if(type %in% c('fitted', 'fitted.ind')) {
    # Claude Sonnet 5 2026-11-23: ytransmat's row 1 is the baseline Y
    # level (no intercept of its own) -- drop it so the remaining k
    # rows line up with alpha's own k-length indexing.
    ZTau    <- W %*% t(ytransmat[-1, , drop = FALSE])   # n x k, one matrix product
    lp_full <- sweep(ZTau, 2, alpha, '+') + Xbeta
    P       <- cumprob(lp_full)
    if(type == 'fitted') {
      dimnames(P) <- list(rnam, names(alpha))
      return(drop(P))
    }
    Peq  <- cbind(1, P) - cbind(P, 0)
    ynam <- as.character(attr(object$terms, "formula")[2])
    ynam <- paste(ynam, "=", ylevels, sep="")
    dimnames(Peq) <- list(rnam, ynam)
    return(drop(Peq))
  }

  if(type == 'quantile') {
    # Claude Sonnet 5 2026-11-25          entire block
    # Ports rms::Quantile.orm()'s own (ordinary, non-yde) conf.int
    # mechanism -- confidence BANDS on the cumulative-probability scale
    # at each cutpoint, inverted the same way the point estimate is
    # inverted -- rather than inventing a different technique, so this
    # stays consistent with the one the package already ships. The one
    # genuine difference: that mechanism's own dlb.dtheta (the gradient
    # of the cutpoint-j linear predictor w.r.t. the parameters) is
    # cbind(1, X), the SAME matrix reused for every cutpoint, because an
    # ordinary PO model's linear predictor is alpha[j] + X %*% beta --
    # unaffected by j except through which alpha is "hot". For a yde
    # fit it is alpha[j] + X %*% beta + Z %*% Tau %*% ytransmat[j+1, ],
    # and that last term genuinely depends on j, so dlb.dtheta cannot be
    # reused across cutpoints -- Zexp_j (this cutpoint's own
    # Z-times-ytransmat-row expansion, the same outer-product flattening
    # ormPredictYde()'s own type='lp' se.fit code uses for a single
    # ycut, vectorized here over all n rows of newdata at once) is
    # appended fresh inside the loop over cutpoints.
    ZTau    <- W %*% t(ytransmat[-1, , drop = FALSE])
    lp_full <- sweep(ZTau, 2, alpha, '+') + Xbeta       # n x k
# Claude Sonnet 5.6 High 2026-12-28          2 lines
    mp      <- yqMonoProbs(cumprob(lp_full))
    P       <- mp$P
    ns      <- k
    if(codes) values <- 1 : length(ylevels)
    else {
      values <- as.numeric(ylevels)
      if(any(is.na(values)))
        stop('values of response levels must be numeric for type="quantile" and codes=FALSE')
    }
    inverse <- if(length(object$famfunctions)) eval(object$famfunctions[2]) else qlogis

    m.yvals <- matrix(NA, nrow = n, ncol = ns + 2)
    cp <- cbind(P, 0)
    for(j in 1 : n) {
      ws <- c(0, (cp[j, -ns-1] - cp[j, 1]) / (cp[j, ns] - cp[j, 1]), 1)
      m.yvals[j, ] <- (1 - ws) * c(values[1], values) + ws * c(values, values[ns + 1])
    }
    if(method == 'interpolated')
      # Claude Sonnet 5.6 High 2026-12-28          3 lines
      z <- sapply(1 : n, function(i) if(anyNA(cp[i, ])) rep(NA_real_, length(q)) else
                    approx(c(1, cp[i, ]), m.yvals[i, ],
                           xout = cumprob(inverse(1 - q)), rule = 2)$y)
    if(method == 'discrete') {
      m.cdf <- cbind(1 - P, 1)
      id <- apply(m.cdf, 1, FUN = function(x) {min(which(x >= q))[1]})
      z <- values[id]
      # Claude Sonnet 5.6 High 2026-12-28          1 lines
      z[is.na(rowSums(m.cdf))] <- NA
    }
    names(z) <- rnam
    # Claude Sonnet 5 2026-11-25
    # cint=0 (not just cint missing/NULL) must also mean "no CI" --
    # length(0) is 1, not 0, so a length()-only check let a caller's
    # explicit cint=0 fall through into the CI block below and return
    # a 3-element list instead of the plain vector that cint=0 implies
    # (confirmed directly: Predict(..., fun='quantile', conf.int=0)
    # crashed downstream on exactly this shape mismatch).
# Claude Sonnet 5.6 High 2026-12-28          4 lines
    if(! length(cint) || ! cint) {
      yqMonoWarn(mp$rise, 'observations')
      return(z)
    }

    idx   <- (k + 1) : (k + p + qm)         # beta+tau positions, fixed
    lb.se <- matrix(NA, nrow = n, ncol = ns)
    for(j in 1 : ns) {
      Zexp_j <- sweep(Z[, rep(1 : qyde, myde), drop = FALSE], 2,
                       rep(ytransmat[j + 1L, ], each = qyde), '*')
      dlb.dtheta <- as.matrix(cbind(1, X, Zexp_j))      # n x (1+p+qm)
      v.j <- infoMxop(object$info.matrix, i = c(j, idx), B = t(dlb.dtheta))
      lb.se[, j] <- sqrt(Matrix::diag(dlb.dtheta %*% v.j))
    }
    w     <- qnorm((1 + cint) / 2)
# Claude Sonnet 5.6 High 2026-12-28          2 lines
    ci.ub <- 1 - yqMonoProbs(cumprob(lp_full - w * lb.se))$P
    ci.lb <- 1 - yqMonoProbs(cumprob(lp_full + w * lb.se))$P
    if(method == 'interpolated') {
      z.ub <- sapply(1 : n, function(i) approx(c(1, 1 - ci.lb[i, ], 0), m.yvals[i, ],
                                                xout = cumprob(inverse(1 - q)), rule = 2)$y)
      z.lb <- sapply(1 : n, function(i) approx(c(1, 1 - ci.ub[i, ], 0), m.yvals[i, ],
                                                xout = cumprob(inverse(1 - q)), rule = 2)$y)
    }
    if(method == 'discrete') {
      id <- apply(cbind(ci.lb, 1), 1, FUN = function(x) {min(which(x >= q))[1]})
      z.ub <- values[id]
      id <- apply(cbind(ci.ub, 1), 1, FUN = function(x) {min(which(x >= q))[1]})
      z.lb <- values[id]
    }
    # Claude Sonnet 5.6 High 2026-12-28          3 lines
    miss <- is.na(rowSums(ci.lb) + rowSums(ci.ub))
    z.lb[miss] <- NA
    z.ub[miss] <- NA
    names(z.lb) <- names(z.ub) <- rnam
# Claude Sonnet 5.6 High 2026-12-28          1 lines
    yqMonoWarn(mp$rise, 'observations')
    return(list(quantile = z, lower = z.lb, upper = z.ub))
  }

  ## type == 'mean'
  if(codes) values <- 1 : length(ylevels)
  else {
    values <- as.numeric(ylevels)
    if(any(is.na(values)))
      stop('values of response levels must be numeric for type="mean" and codes=FALSE')
  }
  # Claude Opus 5.5 2026-12-20          5 lines
  # Restricted mean (e.g., restricted mean survival time): values above
  # tmax are set to tmax, as for fits without yde (ordMeanValues()), so
  # the mean is values[1] + sum over cutoffs y_j <= tmax of
  # (min(y_j, tmax) - previous value) * P(Y >= y_j | X, Z)
  if(length(tmax)) values <- ordMeanValues(values, tmax, NULL, NULL)
  dvalues <- diff(values)

  if(! se.fit) {
    # Claude Sonnet 5 2026-11-20
    # Fastest path: O(n) memory, looping over the k cutpoints instead of
    # ever materializing the full n x k matrix -- see this function's
    # own doc comment above for the telescoping identity this
    # implements. Kept as a separate code path from the se.fit=TRUE
    # block below (which needs the full matrix anyway for the
    # gradient), per Frank's explicit request to always use the fastest
    # computation when SE isn't requested, even at the cost of two code
    # paths instead of one.
    m <- numeric(n)
    # Claude Sonnet 5 2026-11-23: j+1, not j -- ytransmat row 1 is the
    # baseline Y level, so alpha[j] (1..k) lines up with ytransmat row
    # j+1 (2..k+1).
    for(j in 1 : k)
      m <- m + dvalues[j] * cumprob(alpha[j] + Xbeta + as.vector(W %*% ytransmat[j + 1L, ]))
    m <- m + values[1]
    names(m) <- rnam
    return(m)
  }

  # Claude Sonnet 5 2026-11-20          entire block
  # se.fit=TRUE needs the full n x k matrix regardless (for the
  # gradient), so the point estimate is recomputed here from it via the
  # same telescoping identity as one matrix-vector product (P %*%
  # dvalues) instead of the loop above -- no accuracy or speed lost by
  # not reusing the O(n) loop's result, since P has to be built anyway.
  ZTau    <- W %*% t(ytransmat[-1, , drop = FALSE])
  lp_full <- sweep(ZTau, 2, alpha, '+') + Xbeta
  P       <- cumprob(lp_full)
  m       <- values[1] + as.vector(P %*% dvalues)
  names(m) <- rnam

  deriv <- if(length(object$famfunctions)) eval(object$famfunctions[5]) else dlogis
  dmean.dalpha <- sweep(deriv(lp_full), 2, dvalues, '*')        # n x k
  dmean.dbeta  <- if(p > 0) rowSums(dmean.dalpha) * X else matrix(0., n, 0)
  WD <- dmean.dalpha %*% ytransmat[-1, , drop = FALSE]          # n x myde
  # Claude Sonnet 5 2026-11-20
  # Same flattening order as expandZ()/Zexp elsewhere in this file
  # (column-major by ytrans column): column c = (m-1)*qyde + q, so Z's
  # columns cycle q=1..qyde within each of myde blocks, and WD's
  # columns repeat each m qyde times -- confirmed against expandZ()'s
  # own as.vector(outer(Zrow, ytransrow)) convention.
  dmean.dtau <- Z[, rep(1 : qyde, myde), drop = FALSE] *
                WD[, rep(1 : myde, each = qyde), drop = FALSE]  # n x qm
  dmean.dtheta <- cbind(dmean.dalpha, dmean.dbeta, dmean.dtau)
  mean.var <- diag(dmean.dtheta %*% infoMxop(object$info.matrix, B = t(dmean.dtheta)))
  se <- sqrt(mean.var)
  names(se) <- rnam
  list(mean = m, se.fit = se)
}

##' `Mean()` Closure for a Y-Dependent-Effect `orm()` Fit
##'
##' Internal helper for [Mean.orm()] when `qyde > 0`. [Mean.lrm()]'s own
##' closure takes a bare linear predictor (`lp=`) or design matrix (`X=`)
##' -- sufficient for an ordinary fit, where the mean is a function of a
##' single linear predictor value per observation, but not for a `yde`
##' fit: the Y-dependent effect varies by cutpoint, so computing the mean
##' genuinely needs the `yde` design matrix `Z` as well, at every
##' cutpoint, not just at whichever one a single `lp` was evaluated at --
##' no `lp`-only (or `X`-only) signature can represent that. So, unlike
##' [Mean.lrm()], the function this returns requires `newdata` (the
##' original covariate data frame, from which both `X` and `Z` can be
##' rebuilt) and delegates directly to `predict(object, newdata,
##' type='mean', ...)` -- the answer to "should `Mean.orm` use
##' `predict(type='mean')`": yes, specifically for this case, since
##' `predict()` is the thing that already knows how to build `Z` from
##' `newdata`, which a bare `lp`/`X` cannot supply. Calling the returned
##' function with only `lp=`/`X=` (e.g. via [Predict()]'s own `fun=`
##' mechanism, or [nomogram()]'s direct-lp evaluation, both of which only
##' ever have an `lp`/a single-cutpoint `X` in hand, not `newdata`) stops
##' with an informative error rather than silently using the wrong
##' computation or crashing inside [predict()] on a malformed `newdata`
##' (confirmed directly: passing a numeric design matrix as `newdata=`
##' fails inside `model.frame()`, with a confusing low-level message --
##' this intercepts that case earlier, with a clear one).
##' @param object a `yde`-fitted `orm()` object
##' @param codes see [predict.lrm()]'s own `codes` argument
##' @return a function of `newdata` (required), `conf.int`, and `tmax`
##'   (not yet implemented), paralleling [Mean.lrm()]'s own return value
##'   (a vector, with a `limits` attribute when `conf.int > 0`)
##' @author Frank Harrell
##' @noRd
ormYdeMean <- function(object, codes=FALSE) {
  function(lp=numeric(0), X=numeric(0), newdata=NULL, tmax=NULL, conf.int=0, ...) {
    if(! length(newdata))
      stop('Mean() for an orm() fit using yde/ytrans must be called with ',
           'newdata (the original covariate data frame) -- a bare linear ',
           'predictor or design matrix (lp=/X=) cannot represent a ',
           'Y-dependent effect, which varies by level of Y. Call this ',
           'function as m(newdata=...), or use predict(object, newdata, ',
           'type="mean", se.fit=TRUE) directly.')
    se.fit <- conf.int > 0
    r <- predict(object, newdata, type='mean', codes=codes, se.fit=se.fit, tmax=tmax)
    if(! se.fit) return(r)
    m  <- r$mean
    w  <- qnorm((1 + conf.int) / 2) * r$se.fit
    attr(m, 'limits') <- list(lower = m - w, upper = m + w)
    m
  }
}

##' `ExProb()` Closure for a Y-Dependent-Effect `orm()` Fit
##'
##' Internal helper for [ExProb.orm()] when `qyde > 0`, paralleling
##' [ormYdeMean()]: [ExProb.orm()]'s own closure takes a bare `lp`/`X`,
##' sufficient for an ordinary fit (it gets every cutpoint's probability
##' from one linear predictor via the "shift trick" --
##' `cumprob(sapply(c(1e30, intercepts), '+', lp))` -- valid only because
##' the non-intercept part of `lp` doesn't vary by cutpoint). That shift
##' trick is exactly what breaks for a `yde` fit, so this requires
##' `newdata` and sources the per-cutpoint probabilities from
##' `predict(object, newdata, type='fitted')` instead -- already
##' correctly `yde`-aware (Sec. 14.2 of `orm-yde-implementation.md`) and
##' returning precisely the same `n x k` matrix of `P(Y >= values[j+1])`
##' the shift trick was approximating. `cbind(1, P)` prepends the
##' (always-true) `P(Y >= values[1]) = 1` column, matching the original
##' closure's own `c(1e30, intercepts)` trick for the same purpose. The
##' rest -- the `y=NULL` vs. `y=`-given branching, the step-function
##' `approx(..., method='constant')` lookup for arbitrary queried `y`
##' values, the `'ExProb'`-class return shape -- is copied verbatim from
##' [ExProb.orm()], since none of it is `yde`-specific.
##' @param object a `yde`-fitted `orm()` object
##' @param codes see [ExProb.orm()]'s own `codes` argument
##' @author Frank Harrell
##' @noRd
ormYdeExProb <- function(object, codes=FALSE) {
  function(lp=numeric(0), X=numeric(0), y=NULL, newdata=NULL, conf.int=0, ...) {
    if(! length(newdata))
      stop('ExProb() for an orm() fit using yde/ytrans must be called with ',
           'newdata (the original covariate data frame) -- a bare linear ',
           'predictor or design matrix (lp=/X=) cannot represent a ',
           'Y-dependent effect, which varies by level of Y. Call this ',
           'function as f(newdata=...), or use predict(object, newdata, ',
           'type="fitted") directly.')
    if(conf.int)
      stop('conf.int is not yet implemented for ExProb() on an orm() fit using yde/ytrans')
    values <- if(codes) 1 : length(object$yunique) else as.numeric(object$yunique)
    if(any(is.na(values)))
      stop('values of response levels must be numeric for codes=FALSE')
    yname <- all.vars(object$terms)[1]
    P <- predict(object, newdata, type='fitted')
    if(! is.matrix(P)) P <- matrix(P, nrow = 1)
    prob <- cbind(1, P)
    if(! length(y)) {
      colnames(prob) <- paste('Prob(Y>=', values, ')', sep='')
      result <- structure(list(y=values, prob=prob, yname=yname), class='ExProb')
    } else {
      p <- t(apply(prob, 1,
                 function(probs) {
                   pa <- approx(values, probs, xout=y, f=1, method='constant')$y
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
    result
  }
}

##' `Quantile()` Closure for a Y-Dependent-Effect `orm()` Fit
##'
##' Internal helper for [Quantile.orm()] when `qyde > 0`, paralleling
##' [ormYdeMean()]: a thin wrapper around `predict(object, newdata,
##' type='quantile', ...)`, where the real computation lives (point
##' estimate and, as of 2026-11-25, a real delta-method `conf.int`, both
##' in [ormYdeFittedMean()]) -- the same division of labor `ormYdeMean()`
##' already uses for `type='mean'`.
##' @param object a `yde`-fitted `orm()` object
##' @param codes see [Quantile.orm()]'s own `codes` argument
##' @author Frank Harrell
##' @noRd
ormYdeQuantile <- function(object, codes=FALSE) {
  function(q=numeric(0), lp=numeric(0), X=numeric(0), newdata=NULL, conf.int=0,
           method=c('interpolated', 'discrete'), ...) {
    if(! length(newdata))
      stop('Quantile() for an orm() fit using yde/ytrans must be called with ',
           'newdata (the original covariate data frame) -- a bare linear ',
           'predictor or design matrix (lp=/X=) cannot represent a ',
           'Y-dependent effect, which varies by level of Y. Call this ',
           'function as f(newdata=...), or use predict(object, newdata, ',
           'type="quantile", q=..., cint=...) directly.')
    method <- match.arg(method)
    r <- predict(object, newdata, type='quantile', q=q, codes=codes,
                 method=method, cint=conf.int)
    if(! conf.int) return(r)
    z <- r$quantile
    attr(z, 'limits') <- list(lower = r$lower, upper = r$upper)
    z
  }
}

##' `Survival()` Closure for a Y-Dependent-Effect `orm()` Fit
##'
##' Internal helper for [Survival.orm()] when `qyde > 0`, paralleling
##' [ormYdeMean()]/[ormYdeExProb()]/[ormYdeQuantile()]. [Survival.orm()]'s
##' own closure computes `lpsi <- lps + intercepts[ints]` then
##' `surv <- cump(lpsi)` -- the same shift trick invalid for `yde`
##' (`ints` maps each requested time to a cutpoint index via
##' `approx(values, 1:k, xout=times, method='constant')`, orthogonal to
##' `yde` and reused unchanged here). This instead requires `newdata` and
##' looks the per-(row,time) survival probability up directly from
##' `Pfull <- cbind(predict(object, newdata, type='fitted'), 0)` (an
##' `n x k` matrix -- the appended `0` column matches the original's
##' fake `-Inf` intercept, both meaning "beyond the last modeled
##' cutpoint, survival 0"), via ordinary two-column matrix indexing
##' (`Pfull[cbind(Xrow, ints)]`) rather than `cump(lps + intercepts[ints])`.
##' `surv_last` (this fit's analog of the original's `lpsi_last`, the
##' survival at the last *real* cutpoint, used for the right-censored
##' carry-forward region) is likewise `Pfull[, ns]` rather than
##' `cump(lps + intercepts[k-1])`.
##'
##' Every boundary/censoring-tail branch -- `ts < min_uncens` -> 1,
##' `ts >= max_uncens` -> 0 (no censoring tail), or the tail carry-
##' forward/NA-beyond-follow-up logic (censoring tail present) -- is the
##' same *decision logic* as [Survival.orm()]'s own closure, just setting
##' `surv` directly at those positions instead of going through an `LP`
##' sentinel value (`Inf`/`lpsi_last`) and a final `cump(LP)` -- there is
##' no single scalar "LP" to use as a sentinel for a `yde` fit, since the
##' Y-dependent contribution differs by cutpoint, so the direct-lookup
##' values are set in place instead. `conf.int`/`parallel=TRUE` are not
##' yet implemented (stopped on explicitly) -- a materially larger lift
##' than the point estimate (the original's own SE code inverts parts of
##' `info` keyed by intercept/slope position, which would need the same
##' kind of `tau`-aware generalization as [ormYdeFittedMean()]'s
##' `se.fit=TRUE` path, not attempted in this pass).
##' @param object a `yde`-fitted `orm()` object
##' @param precision see [Survival.orm()]'s own `precision` argument
##' @author Frank Harrell
##' @noRd
ormYdeSurvival <- function(object, precision=7) {
  vals <- as.numeric(object$yunique)
  up <- object$yupper
  if(length(up)) {
    vals <- ifelse(is.infinite(vals), up,
                    ifelse(is.infinite(up), vals, (vals + up) / 2.))
    vals <- as.numeric(vals)
  }
  tl <- object$tail
  if(! length(tl) && length(object$rt_cens_beyond)) {
    rcb <- object$rt_cens_beyond
    tl <- list(type='right', index=length(vals),
               value=rcb$newlevel, tied=NA, range=rcb$range)
  }
  # Claude Sonnet 5 2026-11-20
  # Must NOT write precision=precision as this inner function's own
  # formal default -- that is a self-referencing promise (the formal
  # and the enclosing argument share a name), confirmed directly: it
  # errors "promise already under evaluation" on the first call.
  # Assigning the formal's default via formals()<- afterward, exactly
  # as Survival.orm()'s own non-yde closure does for several of its
  # arguments, evaluates precision in the enclosing scope instead.
  g <- function(times=numeric(0), newdata=NULL, conf.int=0, parallel=FALSE,
                forcedf=FALSE, zero=FALSE, precision=7, ...) {
    if(parallel)
      stop('parallel=TRUE is not yet implemented for Survival() on an orm() fit using yde/ytrans')
    # Claude Opus 5.5 2026-12-18          entire block
    # Design matrices X and Z come from newdata, or else from those
    # stored in the fit (x=TRUE).  A bare linear predictor or X alone
    # cannot represent a Y-dependent effect.
    if(length(newdata)) {
      X <- predictrms(object, newdata, type='x')
      Z <- predictrms(object, newdata, type='x', second=TRUE)
    } else {
      X <- object[['x']]
      Z <- object[['z']]
      if(is.null(X) || is.null(Z))
        stop('Survival() for an orm() fit using yde/ytrans must be given newdata, ',
             'or the fit must have used x=TRUE so that the stored X and Z can be used')
    }
    X <- as.matrix(X)
    Z <- as.matrix(Z)

    values   <- vals
    tailinfo <- tl
    ranges   <- object$ranges
    len_t    <- length(times)

    if(len_t) {
      mul   <- 10 ^ precision
      times <- round(times * mul) / mul
    }

    zero <- zero && ! len_t && (values[1] != 0)
    if(len_t) times <- sort(unique(times))
    else {
      times <- values
      if(length(tailinfo)) times <- values[- tailinfo$index]
    }

    k <- length(values)

    P <- ormYdeFittedMean(object, X=X, Z=Z, type='fitted')   # n x (k - 1)
    if(! is.matrix(P)) P <- matrix(P, nrow = 1)
    n  <- nrow(P)
    ns <- ncol(P)
    if(ns != k - 1L)
      stop('logic error in Survival() for an orm() fit using yde/ytrans: ',
           'ncol(fitted)=', ns, ' length(values)-1=', k - 1L)
    Pfull <- cbind(P, 0)                               # n x k; last column: the fake "-Inf" cutpoint

    xrow <- seq_len(n)
    w    <- expand.grid(time = times, Xrow = xrow)
    ts   <- w$time
    ints <- approx(values, 1 : k, xout = ts, method = 'constant', rule = 2)$y

    surv      <- Pfull[cbind(w$Xrow, ints)]
    surv_last <- Pfull[, ns]                            # survival at the last *real* cutpoint, by row
    # Intercept used for each estimate, for confidence limits
    jint      <- pmin(ints, ns)

    min_uncens <- ranges$u[1]
    max_uncens <- ranges$u[2]
    surv[ts < min_uncens] <- 1.0
    if(length(tailinfo)) {
      rng    <- tailinfo$range
      max_fu <- rng[2]
      surv[ts > max_fu] <- NA
      use_last <- ts > max_uncens & ts <= max_fu
      surv[use_last] <- surv_last[w$Xrow[use_last]]
      jint[use_last] <- ns
    } else surv[ts >= max_uncens] <- 0.0

    xr <- w$Xrow
    w  <- data.frame(time = ts, surv, Xrow = xr)
    if(n == 1) w$Xrow <- NULL
    row.names(w) <- NULL

    if(conf.int) {
      # Delta method on the linear predictor scale, as in Survival.orm:
      # S = F(eta), eta = alpha_j + X beta + Z Tau g(y_{j+1}), whose
      # gradient wrt (alpha_j, beta, tau) is
      # (1, X, as.vector(outer(Z, g(y_{j+1})))) -- tau is stored
      # column-major over the ytrans columns
      cump  <- eval(object$famfunctions[1])
      zcrit <- qnorm((1 + conf.int) / 2)
      G     <- object$ytransmat
      m     <- ncol(G)
      q     <- ncol(Z)
      p     <- ncol(X)
      qm    <- q * m
      cof   <- object$coefficients
      beta  <- cof[ns + seq_len(p)]
      Tau   <- matrix(cof[ns + p + seq_len(qm)], nrow=q, ncol=m)
      xb    <- if(p > 0) drop(X %*% beta) else rep(0, n)
      ZT    <- Z %*% Tau                                    # n x m
      Gj    <- G[jint + 1L, , drop=FALSE]                   # g at each estimate's cutoff
      eta   <- cof[jint] + xb[xr] + rowSums(ZT[xr, , drop=FALSE] * Gj)

      est <- ! is.na(surv) & surv > 0 & surv < 1
      se  <- rep(NA_real_, length(ts))
      if(any(est)) {
        r   <- which(est)
        uj  <- sort(unique(jint[r]))
        nu  <- length(uj)
        V   <- as.matrix(infoMxop(object$info.matrix, i = c(uj, ns + seq_len(p + qm))))
        npar <- nu + p + qm
        # Process in blocks to bound memory
        bs <- max(1L, floor(2e6 / npar))
        for(st in seq(1L, length(r), by=bs)) {
          rb <- r[st : min(length(r), st + bs - 1L)]
          M  <- matrix(0, length(rb), npar)
          M[cbind(seq_along(rb), match(jint[rb], uj))] <- 1
          if(p > 0) M[, nu + seq_len(p)] <- X[xr[rb], , drop=FALSE]
          Zr <- Z[xr[rb], , drop=FALSE]
          Gr <- Gj[rb, , drop=FALSE]
          for(mm in seq_len(m))
            M[, nu + p + (mm - 1L) * q + seq_len(q)] <- Zr * Gr[, mm]
          se[rb] <- sqrt(rowSums((M %*% V) * M))
        }
      }
      w$lower <- cump(eta - zcrit * se)
      w$upper <- cump(eta + zcrit * se)
      w$lower[! is.na(w$surv) & w$surv == 1.0] <- 1.0  # matches survival::survfit convention
      w$upper[! is.na(w$surv) & w$surv == 1.0] <- 1.0
      w$lower[is.na(w$surv) | w$surv == 0.0] <- NA
      w$upper[is.na(w$surv) | w$surv == 0.0] <- NA
      if(zero) {
        z <- subset(w, time == min(w$time))
        z$time <- 0; z$surv <- 1; z$lower <- NA; z$upper <- NA
        w <- rbind(z, w)
      }
      row.names(w) <- NULL
      return(w)
    }

    if(zero) {
      z <- subset(w, time == min(w$time))
      z$time <- 0; z$surv <- 1
      w <- rbind(z, w)
      row.names(w) <- NULL
    }
    if(forcedf) w
    else if(len_t == 1) w$surv
    else if(n == 1) structure(w$surv, names = paste0('P(T>', w$time, ')'))
    else w
  }
  formals(g)$precision <- precision
  g
}

Mean.lrm <- function(object, codes=FALSE, ...)
{
  ns <- object$non.slopes
  if(ns < 2)
    stop('using this function only makes sense for >2 ordered response categories')
  if(codes) vals <- 1:length(object$freq)
  else {
    vals <- object$yunique
    if(!length(vals)) vals <- names(object$freq)
    vals <- as.numeric(vals)
    if(any(is.na(vals)))
      stop('values of response levels must be numeric for codes=FALSE')
  }
  f <- function(lp=numeric(0), X=numeric(0), tmax=NULL,
                intercepts=numeric(0), slopes=numeric(0),
                info=numeric(0), values=numeric(0),
                interceptRef=integer(0), Ncens, famfunctions=NULL, conf.int=0)
  {
    ns <- length(intercepts)
    lp <- if(length(lp)) lp - intercepts[interceptRef] else matxv(X, slopes) 
    xb <- sapply(intercepts, '+', lp)
    cumprob <- eval(famfunctions[1])
    deriv   <- eval(famfunctions[5])
    P  <- matrix(cumprob(xb), ncol = ns)

    # Claude Opus 5.5 2026-12-04          entire block
    # tmax handling and the gradient now come from ordMeanValues()/
    # ordMeanGrad() (below), shared with predict.lrm(type='mean')
    values <- ordMeanValues(values, tmax, P, Ncens)

    P  <- cbind(1, P) - cbind(P, 0)
    m  <- drop(P %*% values)
    names(m) <- names(lp)
    if(conf.int) {
      if(! length(X)) stop('must specify X if conf.int > 0')
      dmean.dtheta <- ordMeanGrad(intercepts, lp, X, values, deriv)
      if(getOption('rmsdebug', FALSE)) {prn(infoMxop(info, np=TRUE)); prn(dim(dmean.dtheta))}
      mean.var <- diag(dmean.dtheta %*% infoMxop(info, B=t(dmean.dtheta)))
      w <- qnorm((1 + conf.int) / 2) * sqrt(mean.var)   
      attr(m, 'limits') <- list(lower = m - w, 
                                upper = m + w)
    }
    m
  }
  ## If lrm fit, add information that orm fits have
  family <- object$family
  famf   <- object$famfunctions
  if(! length(family)) {
    family <- 'logistic'
    famf   <- probabilityFamilies$logistic
    }
  ir <- object$interceptRef
  if(!length(ir)) ir <- 1
  # In the following ns is the original number of intercepts
  formals(f) <- list(lp=numeric(0), X=numeric(0), tmax=NULL,
                     intercepts=object$coef[1 : ns],
                     slopes=object$coef[- (1 : ns)],
                     info=object$info.matrix,   
                     values=vals, interceptRef=ir, Ncens=object$Ncens1,
                     famfunctions=famf,
                     conf.int=0)
  f 
}

##' Response Values for the Mean of an Ordinal Model, With tmax
##'
##' Internal helper shared by [Mean.lrm()]'s closure and
##' [predict.lrm()]'s `type='mean'`.  Truncates `values` at `tmax`
##' (restricted mean), or when `tmax` is omitted warns that the mean is
##' only a lower limit for censored data.
##' @param values numeric response values (or codes)
##' @param tmax restriction value or `NULL`
##' @param P matrix of `P(Y >= y_j)`, one column per intercept
##' @param Ncens censoring counts from the fit (`Ncens1`), may be `NULL`
##' @return `values`, possibly truncated
##' @author Frank Harrell
##' @noRd
ordMeanValues <- function(values, tmax, P, Ncens) {
  if(! length(tmax)) {
    if(length(Ncens) && sum(Ncens) > 0 && min(1 - P) > 1e-3)
      warning('Computing the mean when the lowest P(Y < y) is ',
              format(min(1 - P)), '\nand tmax omitted will result in only a lower limit to the mean')
  } else {
    if(tmax > max(values))
      stop('tmax=', tmax, ' > maximum observed Y=', format(max(values)))
    values[values > tmax] <- tmax
  }
  values
}

##' Delta-Method Gradient of the Mean of an Ordinal Model
##'
##' Internal helper shared by [Mean.lrm()]'s closure,
##' [predict.lrm()]'s `type='mean'` with `se.fit=TRUE`, and
##' `ormMeanGradMat()` in `contrast.s`.
##' @param intercepts all intercepts
##' @param lp0 pure linear predictor `X %*% slopes`, no intercept
##' @param X design matrix (no intercept column), one row per `lp0`
##' @param values response values used for the mean (after any `tmax`
##'   truncation)
##' @param deriv derivative of the cumulative probability function
##'   (`eval(famfunctions[5])`)
##' @return `length(lp0) x (ns + p)` matrix, intercept columns first
##' @author Frank Harrell
##' @noRd
ordMeanGrad <- function(intercepts, lp0, X, values, deriv) {
  ns <- length(intercepts)
  lb <- matrix(sapply(intercepts, '+', lp0), ncol = ns)
  dmean.dalpha <- sweep(matrix(deriv(lb), ncol = ns), 2, diff(values), '*')
  dmean.dbeta  <- rowSums(dmean.dalpha) * X
  cbind(dmean.dalpha, dmean.dbeta)
}
