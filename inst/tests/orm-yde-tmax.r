## Restricted means (tmax) for orm fits with Y-dependent effects (yde)
require(rms)
set.seed(3); n <- 300
x   <- rnorm(n); trt <- factor(sample(c('a','b'), n, TRUE))
y   <- as.numeric(cutGn(round(exp(rnorm(n, 2 + x + .5 * (trt == 'b'))), 2), m=20))
d   <- data.frame(x, trt, y); dd <- datadist(d); options(datadist='dd')
nd  <- data.frame(x=c(-1, 0, 1), trt=c('a', 'b', 'b'))
tmax <- 12

# Restricted mean = integral from 0 to tmax of S(t), Y > 0
rmint <- function(f) sapply(seq_len(nrow(nd)), function(i) {
  yl <- f$yunique
  br <- c(0, yl[yl < tmax], tmax)
  sum(diff(br) * survest(f, nd[i, ], times=br[-length(br)], conf.int=0)$surv) })

f <- orm(y ~ x + trt, ~ trt, I, data=d)
r <- predict(f, nd, type='mean', se.fit=TRUE, tmax=tmax)
stopifnot(isTRUE(all.equal(unname(r$mean), rmint(f))))

# Delta-method SE agrees with numerical differentiation
cof  <- coef(f); V <- as.matrix(infoMxop(f$info.matrix, invert=TRUE))
mfun <- function(b) { g <- f; g$coefficients <- b; predict(g, nd, type='mean', tmax=tmax) }
G <- sapply(seq_along(cof), function(j) {
  h <- 1e-5 * max(1, abs(cof[j])); bp <- bm <- cof
  bp[j] <- bp[j] + h; bm[j] <- bm[j] - h
  (mfun(bp) - mfun(bm)) / (2 * h) })
stopifnot(isTRUE(all.equal(unname(r$se.fit), unname(sqrt(rowSums((G %*% V) * G))), tolerance=1e-5)))

# Predict and Mean() agree with predict()
p  <- Predict(f, trt, fun='mean', tmax=tmax)
pm <- predict(f, data.frame(x=median(d$x), trt=c('a', 'b')), type='mean', se.fit=TRUE, tmax=tmax)
stopifnot(isTRUE(all.equal(unname(p$yhat),  unname(pm$mean))),
          isTRUE(all.equal(unname(p$upper), unname(pm$mean + qnorm(.975) * pm$se.fit))))
stopifnot(isTRUE(all.equal(unname(c(Mean(f)(newdata=nd, tmax=tmax))), unname(r$mean))))
p

# tmax at the largest Y gives the unrestricted mean
stopifnot(isTRUE(all.equal(predict(f, nd, type='mean', tmax=max(f$yunique)),
                           predict(f, nd, type='mean'))))
err <- function(expr) tryCatch({expr; ''}, error=function(e) conditionMessage(e))
stopifnot(grepl('maximum observed Y', err(predict(f, nd, type='mean', tmax=1000))),
          grepl('only to type="mean"', err(predict(f, nd, type='lp', tmax=5))))

# Right-censored Y
set.seed(4); cens <- runif(n, 2, 40)
Y  <- Ocens(pmin(y, cens), ifelse(y <= cens, pmin(y, cens), Inf))
fc <- orm(Y ~ x + trt, ~ trt, I, data=d)
stopifnot(isTRUE(all.equal(unname(predict(fc, nd, type='mean', tmax=tmax)), rmint(fc))))
Predict(fc, trt, fun='mean', tmax=tmax)

# contrast(fun='mean', tmax=): difference in restricted means with
# delta-method SE, with and without yde
a  <- list(trt='b', x=c(-1, 1)); b <- list(trt='a', x=c(-1, 1))
da <- data.frame(trt='b', x=c(-1, 1)); db <- data.frame(trt='a', x=c(-1, 1))
for(g in list(f, orm(y ~ x + trt, data=d))) {
  k  <- contrast(g, a, b, fun='mean', tmax=tmax)
  gd <- function(h) predict(h, da, type='mean', tmax=tmax) - predict(h, db, type='mean', tmax=tmax)
  cof <- coef(g); V <- as.matrix(infoMxop(g$info.matrix, invert=TRUE))
  G <- t(sapply(seq_along(cof), function(j) {
    h <- 1e-5 * max(1, abs(cof[j])); bp <- bm <- cof
    bp[j] <- bp[j] + h; bm[j] <- bm[j] - h
    gp <- g; gp$coefficients <- bp; gm <- g; gm$coefficients <- bm
    (gd(gp) - gd(gm)) / (2 * h) }))
  stopifnot(isTRUE(all.equal(unname(k$Contrast), unname(gd(g)))),
            isTRUE(all.equal(unname(k$SE), unname(sqrt(colSums(G * (V %*% G)))), tolerance=1e-4)))
}
stopifnot(grepl("only used with fun='mean'", err(contrast(f, a, b, tmax=5))))
contrast(fc, list(trt='b'), list(trt='a'), fun='mean', tmax=tmax)
