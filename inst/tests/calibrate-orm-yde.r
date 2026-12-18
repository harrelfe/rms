## calibrate() and validate() for orm fits with Y-dependent effects (yde)
require(rms)
set.seed(3); n <- 300
x  <- rnorm(n); x2 <- factor(sample(c('a','b','c'), n, TRUE))
y  <- as.numeric(cutGn(round(exp(rnorm(n, 2 + x + 0.4*x*(x2=='b'))), 2), m=20))
d  <- data.frame(x, x2, y)
f  <- orm(y ~ x + x2, ~ x + x2, I, data=d, x=TRUE, y=TRUE)
u  <- f$yunique[8]

# Original predictions are S(u) = P(Y > u | X, Z), matching survest, for u
# at a level and between levels
yl <- f$yunique
for(uu in c(u, (yl[8] + yl[9]) / 2)) {
  cal <- suppressWarnings(calibrate(f, u=uu, B=20))
  stopifnot(isTRUE(all.equal(unname(attr(cal, 'predicted')),
            unname(survest(f, newdata=d, times=uu, conf.int=0)$surv))))
  # Apparent calibration close to the line of identity
  i <- seq(10, 90, by=20)
  stopifnot(max(abs(cal[i, 'calibrated'] - cal[i, 'pred'])) < 0.05)
}
print(cal)

# Right-censored Y, including u beyond the highest uncensored level
set.seed(4); cens <- runif(n, 2, 40)
Y  <- Ocens(pmin(y, cens), ifelse(y <= cens, pmin(y, cens), Inf))
dc <- data.frame(x, x2)
fc <- orm(Y ~ x + x2, ~ x, I, data=dc, x=TRUE, y=TRUE)
for(uu in c(fc$yunique[5], 39))
  stopifnot(isTRUE(all.equal(
    unname(attr(suppressWarnings(calibrate(fc, u=uu, B=2)), 'predicted')),
    unname(survest(fc, newdata=dc, times=uu, conf.int=0)$surv))))

# Other ytrans types and cross-validation run
suppressWarnings(calibrate(orm(y ~ x + x2, ~ x2, function(y) cbind(y, y^2), data=d,
                               x=TRUE, y=TRUE), u=u, B=5))
suppressWarnings(calibrate(orm(y ~ x, ~ x, ytrans='all', data=d, x=TRUE, y=TRUE),
                           u=u, B=5))
suppressWarnings(calibrate(f, u=u, B=5, method='crossvalidation'))

err <- function(expr) tryCatch({expr; ''}, error=function(e) conditionMessage(e))
stopifnot(grepl('must be further developed', err(validate(f, B=5))),
          grepl('u must be a single numeric Y value', err(calibrate(f, B=5))),
          grepl('the same for all observations', err(calibrate(f, u=min(yl) - 1, B=5))),
          grepl('bw=TRUE is not implemented', err(calibrate(f, u=u, B=5, bw=TRUE))))
