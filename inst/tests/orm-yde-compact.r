# Claude Opus 5.5 High 2026-12-12          47 lines
# orm() stores ytrans through Hmisc::compactFunction(): the stored function
# is self-contained (environment globalenv(), no srcref), small when
# serialized, and gives the same fit after a saveRDS/readRDS round trip.
require(rms)
chk <- function(ok, what) cat(if(isTRUE(ok)) 'OK  ' else 'FAIL', what, '\n')
nser <- function(x) length(serialize(x, NULL))

set.seed(3); n <- 300
x1 <- rnorm(n); x2 <- factor(sample(c('a', 'b'), n, TRUE))
y  <- round(10 + 3 * x1 + 2 * (x2 == 'b') + 3 * rnorm(n))
d  <- data.frame(y, x1, x2); dd <- datadist(d); options(datadist='dd')
nd <- data.frame(x1=0, x2='b')

yt <- function(y, bar) y - bar
formals(yt)$bar <- mean(y)
# A function created where a large object lives must not carry it along
mk <- function() { big <- rnorm(1e6); g <- function(y) y / 10; g }

f1 <- orm(y ~ x1 + x2, yde = ~ x2, ytrans=yt,   data=d)
f2 <- orm(y ~ x1 + x2, yde = ~ x2, ytrans=mk(), data=d)
yc <- as.numeric(as.character(cut2(y, g=6, levels.mean=TRUE)))
f3 <- orm(yc ~ x1 + x2, yde = ~ x2, ytrans='all', data=d)

chk(identical(environment(f1$ytrans), globalenv()), 'ytrans environment is globalenv()')
chk(is.null(attr(f1$ytrans, 'srcref')),             'ytrans has no srcref')
chk(nser(f2) < 1e5,                                 'fit does not carry captured 1e6 vector')
chk(is.numeric(formals(f3$ytrans)$ylevels),         "ytrans='all' default ylevels is literal")
chk(nser(f3$ytrans) < 5000,                         "ytrans='all' function is compact")

m <- 5
chk(inherits(try(orm(y ~ x1 + x2, yde = ~ x2, ytrans=function(y) y - m, data=d),
                 silent=TRUE), 'try-error'),
    'non-self-contained ytrans is an error')

s1 <- Survival(f1)(times=10, newdata=nd)
k1 <- contrast(f1, list(x2='b'), list(x2='a'), ycut=10)$Contrast
tf <- tempfile(fileext='.rds'); saveRDS(f1, tf); g1 <- readRDS(tf)
chk(identical(Survival(g1)(times=10, newdata=nd), s1), 'Survival identical after saveRDS/readRDS')
chk(identical(contrast(g1, list(x2='b'), list(x2='a'), ycut=10)$Contrast, k1),
    'contrast identical after saveRDS/readRDS')

# summary() and Predict() with ycut agree with contrast() at that ycut
s <- summary(f1, x2='a', ycut=10)
p <- Predict(f1, x2, ycut=10, conf.int=FALSE)
chk(abs(s[grepl('^x2', rownames(s)), 'Effect'][1] - k1) < 1e-10, 'summary(ycut=) matches contrast')
chk(abs(diff(p$yhat) - k1) < 1e-10,                              'Predict(ycut=) matches contrast')
chk(! inherits(try(impactPO(y ~ x1 + x2, nonpo = ~ x2, newdata=nd, data=d), silent=TRUE),
               'try-error'), 'impactPO runs (its ytrans is compacted)')
