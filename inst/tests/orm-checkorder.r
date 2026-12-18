## Tests orm(..., checkorder=) for fits with Y-dependent effects
require(rms)
set.seed(3); n <- 200
x  <- rnorm(n); x2 <- sample(c('a','b','c'), n, TRUE)
y  <- round(exp(rnorm(n, 2 + x)), 2)
d  <- data.frame(x, x2, y)

# Near-continuous Y with linear-in-y effects: crossings expected
f <- orm(y ~ x + x2, ~ x + x2, I, data=d, checkorder=1)
stopifnot(! f$fail)
# Brute-force count of out-of-order (Z row, cutoff pair) combinations
k   <- f$non.slopes; cf <- coef(f)
G   <- f$ytransmat[2 : (k + 1), , drop=FALSE]
Z   <- unique(model.matrix(~ x + x2, d)[, -1])
tau <- cf[grep(' \\* ', names(cf))]
eta <- outer(rep(1, nrow(Z)), cf[1 : k]) + (Z %*% tau) %*% t(G)
nbad <- sum(t(apply(eta, 1, diff)) > 1e-8)
out <- capture.output(orm(y ~ x + x2, ~ x + x2, I, data=d, checkorder=1))
stopifnot(any(grepl(paste('combinations:', nbad, '('), out, fixed=TRUE)))

f <- suppressWarnings(orm(y ~ x + x2, ~ x + x2, I, data=d, checkorder=2))
stopifnot(f$fail)
w <- tryCatch(orm(y ~ x + x2, ~ x + x2, I, data=d, checkorder=2),
              warning=function(w) conditionMessage(w))
stopifnot(identical(w, 'Estimated P(Y>=y | X,Z) is not always decreasing in y'))

# Binned Y: no crossings
yb <- as.numeric(cutGn(y, m=20))
f  <- orm(yb ~ x, ~ x, I, data=d, checkorder=2)
stopifnot(! f$fail)

# No yde: one-time warning, fit unaffected
f <- orm(y ~ x, data=d, checkorder=1)
stopifnot(! f$fail)
