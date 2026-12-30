## survplot(..., what='cdf'): P(Y <= y | X) = 1 - P(Y > y | X), with
## confidence limits 1 - upper and 1 - lower survival limits
require(rms)
set.seed(3); n <- 200
x    <- rnorm(n); trt <- factor(sample(c('a','b'), n, TRUE))
y    <- as.numeric(cutGn(round(exp(rnorm(n, 2 + x + .5 * (trt == 'b'))), 2), m=15))
cens <- runif(n, 2, 40); ev <- y <= cens; t <- pmin(y, cens)
d    <- data.frame(x, trt, t, ev); dd <- datadist(d); options(datadist='dd')

# Base graphics (cph, psm): values printed by pr=TRUE
prvals <- function(...) {
  o <- capture.output(survplot(..., pr=TRUE))
  r <- grep('^(Survival|CDF) ', o, value=TRUE)
  as.numeric(unlist(strsplit(trimws(sub('^(Survival|CDF)', '', r)), ' +')))
}
cf <- cph(Surv(t, ev) ~ x + trt, data=d, surv=TRUE, x=TRUE, y=TRUE)
ps <- psm(Surv(t, ev) ~ x + trt, data=d)
for(ci in c(FALSE, TRUE))
  stopifnot(isTRUE(all.equal(prvals(cf, trt, conf.int=ci, what='cdf'),
                             1 - prvals(cf, trt, conf.int=ci), tolerance=1e-3)))
stopifnot(isTRUE(all.equal(prvals(ps, trt, what='cdf'), 1 - prvals(ps, trt), tolerance=1e-3)))
survplot(cf, trt, what='cdf', conf.int=.95)
survplot(cf, trt, what='cdf', conf.int=.95, conf='bars')
cf2 <- cph(Surv(t, ev) ~ x + trt, data=d, surv=TRUE)   # CIs from surv.summary
suppressWarnings(survplot(cf2, trt, what='cdf', conf.int=.95, conf='bars'))
survplot(cf, trt, what='cdf', loglog=TRUE, n.risk=TRUE)   # loglog, n.risk ignored
stopifnot(inherits(try(survplot(cf, trt, what='cdf', fun=function(x) x), silent=TRUE),
                   'try-error'))

# ggplot2 (survplot.orm): orm, and psm with ggplot=TRUE
fo <- orm(Ocens(t, ifelse(ev, t, Inf)) ~ x + trt, data=d)
flipped <- function(ds, dc)
  isTRUE(all.equal(c(dc$surv, dc$lower, dc$upper), c(1 - ds$surv, 1 - ds$upper, 1 - ds$lower)))
stopifnot(flipped(survplot(fo, trt, conf.int=.95, onlydata=TRUE),
                  survplot(fo, trt, conf.int=.95, onlydata=TRUE, what='cdf')),
          flipped(survplot(ps, trt, conf.int=.95, onlydata=TRUE, ggplot=TRUE),
                  survplot(ps, trt, conf.int=.95, onlydata=TRUE, ggplot=TRUE, what='cdf')))
w <- survplot(fo, trt, onlydata=TRUE, what='cdf')
stopifnot(all(w$surv[w$time == 0] == 0),
          all(tapply(w$surv, w$trt, function(z) all(diff(z) >= 0))))
survplot(fo, trt, what='cdf', conf.int=.95)
survplot(ps, trt, what='cdf', conf.int=.95, ggplot=TRUE)
