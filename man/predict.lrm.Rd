\name{predict.lrm}
\alias{predict.lrm}
\alias{predict.orm}
\alias{Mean.lrm}
\alias{Mean.orm}
\title{
Predicted Values for Binary and Ordinal Logistic Models
}
\description{
Computes a variety of types of predicted values for fits from
\code{lrm} and \code{orm}, either from the original dataset or for new
observations.  The \code{Mean.lrm} and \code{Mean.orm} functions produce
an R function to compute the predicted mean of a numeric ordered
response variable given the linear predictor, which is assumed to use
the first intercept when it was computed.  The returned function has two
optional arguments if confidence intervals are desired: \code{conf.int}
and the design matrix \code{X}.  When this derived function is called
with nonzero \code{conf.int}, an attribute named \code{limits} is attached
	to the estimated mean.  This is a list with elements \code{lower} and
	\code{upper} containing normal approximations for confidence limits
	using the delta method.

For \code{orm} fits on censored data, the function created by \code{Mean.orm}
has an argument \code{tmax} which specifies the restriction time for mean
restricted survival time.

For \code{orm} fits containing random intercepts, \code{predict} and
\code{Predict} compute predictions with the random effect(s) set to
their mean of zero.  This gives a fixed-effects prediction for a
\dQuote{typical} cluster, not a population-averaged (marginal)
probability obtained by integrating over the random effect
distribution, and not a cluster-specific prediction for a particular
cluster in the data.  Because the link function is nonlinear, these
three quantities differ whenever the estimated random intercept
variance is appreciable.

For an \code{orm} fit that used the \code{yde}/\code{ytrans} Y-dependent
(non-proportional-odds) effect mechanism (see \code{\link{orm}}),
\code{type="lp"}, \code{"x"}, \code{"fitted"}, \code{"fitted.ind"},
\code{"mean"}, and (as of 2026-11-25) \code{"quantile"} are the only
types currently supported, and each correctly includes the Y-dependent
contribution at every level of \eqn{Y} (not just at
\code{kint}/\code{ycut}, which only \code{type="lp"}/\code{"x"} make
use of). Any other \code{type} (e.g. \code{"terms"}) stops with an
informative error for such a fit, rather than silently returning a result
that omits the Y-dependent effect. As with an ordinary fit, \code{type="mean"} for such a fit supports
\code{se.fit=TRUE}, returning \code{list(mean=, se.fit=)}; the fastest, lower-memory
computation is used automatically when \code{se.fit=FALSE} (the
default), with separate code used when \code{se.fit=TRUE} (needed
because every intercept, not just one, contributes to the mean, so its
standard error cannot use the smaller "touched intercepts only"
shortcut that \code{type="lp"}/\code{"fitted.ind"} use).
\code{type="quantile"} requires a new argument \code{q} (the quantile,
e.g. \code{q=.5} for the median) and uses \code{cint} (not
\code{se.fit}) to request a delta-method confidence interval, returning
\code{list(quantile=, lower=, upper=)}; its confidence limits come from
inverting confidence bands on the cumulative-probability scale at every
cutpoint (the same technique \code{Quantile.orm} already uses for an
ordinary, non-\code{yde} fit), not a symmetric \code{point +/-
zcrit*se}, since a quantile's own sampling distribution need not be
symmetric.

For such a fit, the functions returned by \code{Mean.orm} and
\code{Quantile.orm} also differ from the ordinary case described next:
because the Y-dependent effect varies by level of \eqn{Y}, it cannot be
represented by a single linear predictor value, so the returned
function requires \code{newdata} (the original covariate data frame)
rather than \code{lp} or \code{X}, and computes its result by calling
\code{predict(object, newdata, type="mean")} (or \code{type="quantile"})
internally. Calling it with only \code{lp}/\code{X} (as
\code{Predict(fun=)} and \code{nomogram} do for ordinary fits) stops
with an informative error, since a Y-dependent effect cannot be
evaluated from a linear predictor value alone; for \code{Predict}, use
\code{fun="mean"} or \code{fun="quantile"} (with the separate
\code{quantile=} argument to \code{Predict} to pick which quantile)
instead, which route to these \code{type=} calls directly.
}
\usage{
\method{predict}{lrm}(object, \dots, type=c("lp", "fitted",
            "fitted.ind", "mean", "x", "data.frame",
            "terms", "cterms", "ccterms", "adjto","adjto.data.frame", 
            "model.frame"), se.fit=FALSE, codes=FALSE, tmax=NULL)
\method{predict}{orm}(object, \dots, type=c("lp", "fitted",
            "fitted.ind", "mean", "quantile", "x", "data.frame",
            "terms", "cterms", "ccterms", "adjto","adjto.data.frame",
            "model.frame"), se.fit=FALSE, codes=FALSE, tmax=NULL)

\method{Mean}{lrm}(object, codes=FALSE, \dots)
\method{Mean}{orm}(object, codes=FALSE, \dots)
}
\arguments{
\item{object}{a object created by \code{lrm} or \code{orm}}
\item{\dots}{
arguments passed to \code{predictrms}, such as \code{kint} and \code{newdata}
(which is used if you are predicting \code{out of data}).  See
\code{predictrms} to see how NAs are handled.  Ignored for other functions.
}
\item{type}{
See \code{predict.rms} for \code{"x", "data.frame", "terms", "cterms",
  "ccterms", "adjto", "adjto.data.frame"} and
\code{"model.frame"}. \code{type="lp"} is used to get 
linear predictors (using the first intercept by default; specify
\code{kint} to use others). \code{type="fitted"}
is used to get all the probabilities \eqn{Y\geq	j}.
\code{type="fitted.ind"} gets all the individual probabilities 
\eqn{Y=j} (not recommended for \code{orm} fits). For an ordinal response
variable, \code{type="mean"} computes 
the estimated mean \eqn{Y} by summing values of \eqn{Y} 
multiplied by the estimated \eqn{Prob(Y=j)}. If \eqn{Y} was a character or
\code{factor} object, the levels are the character values or factor levels,
so these must be translatable to numeric, unless \code{codes=TRUE}.
See the Hannah and Quigley reference below for the method of estimating
(and presenting) the mean score.  If you specify
\code{type="fitted","fitted.ind","mean"} you may not specify \code{kint}.
See \dQuote{Description} above for which types are supported for an
\code{orm} fit using \code{yde}/\code{ytrans}.
}
\item{se.fit}{
applies only to \code{type="lp"} and \code{type="mean"}, to get
standard errors.  For \code{type="mean"} the result is
\code{list(mean=, se.fit=)}, with delta-method standard errors
computed from the information matrix.
}
\item{tmax}{
for \code{type="mean"}, values of \eqn{Y} above \code{tmax} are set to
\code{tmax} in computing the mean (and its standard error), giving for
example restricted mean survival time for censored data.  When omitted
and the data are censored, a warning is issued if the mean is likely only
a lower limit.  Also implemented for \code{orm} fits with Y-dependent
effects (\code{yde}), with a delta-method standard error that includes
the \code{tau} parameters.
}
\item{codes}{
if \code{TRUE}, \code{type="mean"}, \code{Mean.lrm}, and \code{Mean.orm}
use the integer codes \eqn{1,2,\ldots,k} for the \eqn{k}-level response
in computing the predicted mean response.
}
}
\value{
a vector (\code{type="lp"} with \code{se.fit=FALSE}, or
\code{type="mean"} or only one 
observation being predicted), a list (with elements \code{linear.predictors}
and \code{se.fit} if \code{se.fit=TRUE}), a matrix (\code{type="fitted"}
or \code{type="fitted.ind"}), a data frame, or a design matrix.  For
\code{Mean.lrm} and \code{Mean.orm}, the result is an R function.
}
\author{
Frank Harrell\cr
Department of Biostatistics\cr
Vanderbilt University\cr
fh@fharrell.com\cr
For the \code{Quantile} function:\cr
Qi Liu and Shengxin Tu\cr
Department of Biostatistics, Vanderbilt University
}
\references{
Hannah M, Quigley P: Presentation of ordinal regression analysis on the
original scale.  Biometrics 52:771--5; 1996.
}
\seealso{
\code{\link{lrm}}, \code{\link{orm}}, \code{\link{predict.rms}},
\code{\link{naresid}}, \code{\link{contrast.rms}} 
}
\examples{
# See help for predict.rms for several binary logistic
# regression examples


# Examples of predictions from ordinal models
set.seed(1)
y <- factor(sample(1:3, 400, TRUE), 1:3, c('good','better','best'))
x1 <- runif(400)
x2 <- runif(400)
f <- lrm(y ~ rcs(x1,4)*x2, x=TRUE)     #x=TRUE needed for se.fit
# Get 0.95 confidence limits for Prob[better or best]
L <- predict(f, se.fit=TRUE)           #omitted kint= so use 1st intercept
plogis(with(L, linear.predictors + 1.96*cbind(-se.fit,se.fit)))
predict(f, type="fitted.ind")[1:10,]   #gets Prob(better) and all others
d <- data.frame(x1=c(.1,.5),x2=c(.5,.15))
predict(f, d, type="fitted")        # Prob(Y>=j) for new observation
predict(f, d, type="fitted.ind")    # Prob(Y=j)
predict(f, d, type='mean', codes=TRUE) # predicts mean(y) using codes 1,2,3
m <- Mean(f, codes=TRUE)
lp <- predict(f, d)
m(lp)
# Can use function m as an argument to Predict or nomogram to
# get predicted means instead of log odds or probabilities
dd <- datadist(x1,x2); options(datadist='dd')
m
plot(Predict(f, x1, fun=m), ylab='Predicted Mean')
# Note: Run f through bootcov with coef.reps=TRUE to get proper confidence
# limits for predicted means from the prop. odds model
options(datadist=NULL)

# Example of type='fitted.ind'/'mean' for an orm fit using yde/ytrans
# (a Y-dependent, non-proportional-odds effect for x2)
set.seed(2)
n   <- 300
x1o <- rnorm(n); x2o <- rnorm(n)
yo  <- round(x1o + 0.3 * x2o + rnorm(n), 1)
# Center ytrans using the mean of the raw sample values of yo, not the
# mean of whatever subset ytrans happens to be called on internally
# (e.g. the distinct Y levels) -- see orm's own ytrans documentation.
# ytrans must be self-contained, so store the mean as an argument default
yt   <- function(y, ybar) y - ybar
formals(yt)$ybar <- mean(yo)
g    <- orm(yo ~ x1o + x2o, yde = ~ x2o, ytrans = yt)
dg  <- data.frame(x1o=c(0,0), x2o=c(-1,1))
predict(g, dg, type='fitted.ind')  # Prob(Y=j), including the Y-dependent effect
predict(g, dg, type='mean')        # mean(Y), computed without an N x k matrix
predict(g, dg, type='mean', se.fit=TRUE) # also get the delta-method SE
mg <- Mean(g)                      # unlike the ordinary case, requires newdata=
mg(newdata=dg, conf.int=0.95)      # mean(Y) with 0.95 confidence limits
}
\keyword{models}
\keyword{regression}
\concept{logistic regression model}
