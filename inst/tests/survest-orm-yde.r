## survest()/Survival() for orm fits with Y-dependent effects (yde):
## confidence limits and use of the stored X and Z
require(rms)
set.seed(3); n <- 300
x  <- rnorm(n); x2 <- factor(sample(c('a','b','c'), n, TRUE))
y  <- as.numeric(cutGn(round(exp(rnorm(n, 2 + x + 0.4*x*(x2=='b'))), 2), m=20))
d  <- data.frame(x, x2, y)
f  <- orm(y ~ x + x2, ~ x + x2, function(y) cbind(y, sqrt(y)), data=d, x=TRUE, y=TRUE)
yl <- f$yunique
tt <- c(yl[1] - .1, yl[3], (yl[8] + yl[9]) / 2, yl[14], max(yl) + 1)
nd <- d[c(1, 5, 9), ]
s1 <- survest(f, nd, times=tt)    # default conf.int=0.95
stopifnot(isTRUE(all.equal(s1$surv, survest(f, nd, times=tt, conf.int=0)$surv)))
# Limits agree with predict(type='lp', ycut=level above t-, se.fit=TRUE)
for(r in seq_len(nrow(s1))) {
  S <- s1$surv[r]
  if(is.na(S) || S %in% c(0, 1)) next
  jm <- max(which(yl <= s1$time[r]))
  pr <- predict(f, nd[s1$Xrow[r], ], type='lp', ycut=yl[jm + 1], se.fit=TRUE)
  stopifnot(isTRUE(all.equal(
    unname(c(S, s1$lower[r], s1$upper[r])),
    unname(plogis(pr$linear.predictors + c(0, -1, 1) * qnorm(.975) * pr$se.fit)))))
}
stopifnot(all(s1$lower[s1$surv == 1] == 1), all(is.na(s1$lower[s1$surv == 0])))

# Stored X and Z when newdata is omitted
s2 <- survest(f, times=tt[3]); s3 <- survest(f, d, times=tt[3])
stopifnot(isTRUE(all.equal(s2[, c('surv','lower','upper')], s3[, c('surv','lower','upper')])))
fn <- orm(y ~ x + x2, data=d, x=TRUE, y=TRUE)
a  <- survest(fn, times=tt[3]); b <- survest(fn, d, times=tt[3])
stopifnot(isTRUE(all.equal(a[, c('surv','lower','upper')], b[, c('surv','lower','upper')])))

err <- function(expr) tryCatch({expr; ''}, error=function(e) conditionMessage(e))
stopifnot(grepl('cannot represent a Y-dependent effect', err(survest(f, x=f$x, times=tt[3]))),
          grepl('specify times=', err(survest(f))))

# Right-censored Y: carried forward past the last uncensored value, NA
# beyond follow-up
set.seed(4); cens <- runif(n, 2, 40)
Y  <- Ocens(pmin(y, cens), ifelse(y <= cens, pmin(y, cens), Inf))
fc <- orm(Y ~ x + x2, ~ x, I, data=d, x=TRUE, y=TRUE)
sc <- survest(fc, nd[1, ], times=c(fc$yunique[5], 30, 39, 45))
stopifnot(all(sc$lower[1:3] < sc$surv[1:3] & sc$surv[1:3] < sc$upper[1:3]),
          is.na(sc$surv[4]))
