library(rms)

# GitHub issue #174: the lowest response level alone exceeds the default m.
set.seed(1)
x <- rnorm(200)
y <- cut(x + rlogis(200), c(-Inf, 0, 1, 2, 3, Inf), labels=FALSE)
f <- orm(y ~ x, x=TRUE, y=TRUE)

for(m in c(18, 19, 50, 97)) {
  cuts <- sort(unique(y))[-1]
  eligible <- vapply(cuts, function(cut)
    sum(y < cut) >= m && sum(y >= cut) >= m, logical(1))
  d <- ordParallel(f, terms=FALSE, onlydata=TRUE, m=m)
  stopifnot(identical(sort(unique(d$Ycut)), as.numeric(cuts[eligible])),
            identical(d$Yge_cut, y[d$obs] >= d$Ycut))
}

d <- ordParallel(f, terms=FALSE, onlydata=TRUE, m=18, maxcuts=2)
stopifnot(identical(sort(unique(d$Ycut)), c(2, 5)))

e <- tryCatch(ordParallel(f, m=100), error=conditionMessage)
stopifnot(is.character(e), grepl('no cutoffs', e, fixed=TRUE))

g <- ordParallel(f)
expected <- vapply(2:3, function(cut)
  unname(coef(glm(I(y >= cut) ~ x, family=binomial()))[2]), numeric(1))
stopifnot(inherits(g, 'ggplot'), identical(as.numeric(g$data$cut), c(1, 2)),
          isTRUE(all.equal(unname(g$data$beta), expected, tolerance=1e-5)))

# A binary response has exactly one eligible cutoff.
b <- as.integer(y >= 3)
fb <- orm(b ~ x, x=TRUE, y=TRUE)
d <- ordParallel(fb, terms=FALSE, onlydata=TRUE)
stopifnot(identical(unique(d$Ycut), 1), identical(d$Yge_cut, as.logical(b)))
g <- ordParallel(fb)
gp <- ordParallel(fb, which=1, lp=TRUE)
stopifnot(nrow(g$data) == 1L, is.finite(g$data$beta),
          nrow(gp$data) == 1L, is.finite(gp$data$beta))
