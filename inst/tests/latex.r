require(rms)
set.seed(1)
x <- runif(100)
y <- abs(x - 0.5) + runif(100)
f <- ols(y ~ rcs(x, 5))
latex(f, file='')



require(rms)
x1 <- runif(200); x2 <- runif(200)
y <- sample(0:1, 200, TRUE)
f <- lrm(y ~ rcs(x1) + rcs(x2))
cat('\\documentclass{article}\\begin{document}\\usepackage{longtable}\n', file='/tmp/e.tex')
lat <- latex(f, file='/tmp/e.tex', append=TRUE)
sink('/tmp/e.tex', append=TRUE)
print(f, latex=TRUE)
sink()
cat('\\end{document}\n', file='/tmp/e.tex', append=TRUE)


# latex() for an orm fit with Y-dependent effects (yde/ytrans) used to stop
# with "'length = 3' in coercion to 'logical(1)'" because f$assign also
# holds the tau positions.  It should now typeset X*beta using beta only.
set.seed(1)
n  <- 400
x1 <- rnorm(n); x2 <- factor(sample(c('a', 'b', 'c'), n, TRUE))
y  <- round(pmin(15, pmax(0, 7 + 2 * x1 + rnorm(n) * 3)), 1)
y[runif(n) < .08] <- 20; y[runif(n) < .05] <- 21
f <- orm(y ~ x1 + x2, ~ x1 + x2,
         ytrans=function(y) cbind(event=1 * (y >= 20), event2=1 * (y >= 21)))
options(prType='plain')
w <- capture.output(latex(f, file='', intercepts=FALSE))
w
b <- coef(f)['x1']
stopifnot(any(grepl(format(b, digits=7), w, fixed=TRUE)))
stopifnot(length(f$assign$x1) == 3)   # stored assign still includes tau

# Full typesetting of Z tau g(y)
stopifnot(any(grepl('Z\\tau g(y)', w, fixed=TRUE)))
# Z tau-hat g(y) expanded row by row; the tau-hat table on request
stopifnot(any(grepl('Z\\hat{{\\tau}}g(y)= &', w, fixed=TRUE)))
stopifnot(! any(grepl('\\hat{{\\tau}}= &', w, fixed=TRUE)))
w <- capture.output(latex(f, file='', intercepts=FALSE, tau=TRUE))
stopifnot(any(grepl('\\hat{{\\tau}}= &', w, fixed=TRUE)))
tau <- coef(f)[c('x1 * event', 'x2=c * event2')]
for(u in tau) stopifnot(any(grepl(format(u, digits=7), w, fixed=TRUE)))
# Default: g(y) from the ytrans formula; ytrans_table=TRUE: piecewise
stopifnot(any(grepl('g_{2}(y)= & [y\\geq 21] \\\\', w, fixed=TRUE)))
w <- capture.output(latex(f, file='', intercepts=FALSE, ytrans_table=TRUE))
stopifnot(any(grepl('20 \\leq y < 21', w, fixed=TRUE)))

# Smooth ytrans with a formals() default, rcs() and lsp() in yde
x3 <- rnorm(n); x4 <- rnorm(n)
y2 <- round(pmin(15, pmax(0, 7 + 2 * x1 + rnorm(n) * 3)), 1)
yt <- function(y, bar) cbind(lin=y - bar, quad=(y - bar)^2 / 10)
formals(yt)$bar <- mean(y2)
f <- orm(y2 ~ x1 + rcs(x3, 4) + x4, ~ rcs(x3, 4) + lsp(x4, 0), ytrans=yt)
w <- capture.output(latex(f, file='', intercepts=FALSE))
w
stopifnot(any(grepl("\\mathrm{x_{3}}''= &", w, fixed=TRUE)))
stopifnot(any(grepl('g_{2}(y)= & \\frac{(y - ', w, fixed=TRUE)))

# ytrans='all'
y3 <- sample(0 : 4, n, TRUE)
f <- orm(y3 ~ x1 + x2, ~ x1, ytrans='all')
stopifnot(identical(f$ytrans.type, 'all'))
w <- capture.output(latex(f, file=''))
w
stopifnot(any(grepl('g_{v}(y)= & 1~\\mathrm{if}~y = v', w, fixed=TRUE)))

# A fit without yde is unchanged by these features
f <- orm(y3 ~ x1 + x2)
stopifnot(! length(f$ytrans.type))
stopifnot(! any(grepl('tau', capture.output(latex(f, file='')))))

# ytrans without column names: tau-hat column labeled g; identity ytrans
# gives g(y) = y unless ytrans_table=TRUE
set.seed(1); x <- runif(100)
y <- round(runif(100), 3)
y <- cutGn(y, m=10)
f <- orm(y ~ pol(x, 2), ~ x, I)
stopifnot(identical(names(coef(f))[length(coef(f))], 'x * g'))
w <- capture.output(latex(f, file='', tau=TRUE))
w
stopifnot(any(grepl('\\begin{array}{l|r} & g \\\\', w, fixed=TRUE)))
stopifnot(any(grepl('g(y)= & y \\\\', w, fixed=TRUE)))
w <- capture.output(latex(f, file='', ytrans_table=TRUE))
stopifnot(any(grepl('0.2889 \\leq y < 0.3944', w, fixed=TRUE)))


# ytrans using rcspline.eval: Z tau-hat g(y) expanded per element of Z
# (h_j(y) = sum_k tau_jk g_k(y)), with y' defined like x'; generic
# column names g1, g2 for the unnamed ytrans columns
g <- function(y) rcspline.eval(y, c(.3, .5, .7), inclx=TRUE)
f <- orm(y ~ rcs(x, 3), ~ rcs(x, 3), g)
stopifnot(identical(names(coef(f))[-(1 : f$non.slopes)],
                    c('x', "x'", 'x * g1', "x' * g1", 'x * g2', "x' * g2")))
w <- capture.output(latex(f, file='', intercepts=FALSE))
w
tau <- vapply(coef(f)[c('x * g1', 'x * g2')], format, '', digits=7)
stopifnot(any(grepl(paste0('\\mathrm{x}\\,(', tau[1], 'y - ',
                           substring(tau[2], 2), "y')"), w, fixed=TRUE)))
stopifnot(any(grepl("y'= & 6.25(y-0.3)_{+}^{3} - 12.5(y-0.5)_{+}^{3} + 6.25(y-0.7)_{+}^{3}",
                    w, fixed=TRUE)))
stopifnot(any(grepl("\\mathrm{x}'= & ", w, fixed=TRUE)))
# Knots from an argument default, combined with an event indicator
g2 <- function(y, k=c(.3, .5, .7)) cbind(ev=1 * (y > .8), rcspline.eval(y, k, inclx=TRUE))
f2 <- orm(y ~ x, ~ x, g2)
w <- capture.output(latex(f2, file='', intercepts=FALSE))
stopifnot(any(grepl("[y>0.8] + ", w, fixed=TRUE)), any(grepl("y'= &", w, fixed=TRUE)))
# Knots computed inside ytrans: taken from the stored knots attribute
g3 <- function(y) rcspline.eval(y, quantile(y, c(.2, .5, .8)), inclx=TRUE)
f3 <- orm(y ~ x, ~ x, g3)
w <- capture.output(latex(f3, file='', intercepts=FALSE))
stopifnot(any(grepl("y'= & ", w, fixed=TRUE)))
# A stored matrix that does not match the parsed spline: no expansion
f4 <- f
f4$ytransmat[, 2] <- 2 * f4$ytransmat[, 2]
w <- capture.output(latex(f4, file='', intercepts=FALSE))
stopifnot(! any(grepl('Z\\hat{{\\tau}}g(y)', w, fixed=TRUE)),
          any(grepl('\\mathrm{ytrans}(y)', w, fixed=TRUE)))
# User-supplied gtex, gtex=FALSE, and a failing gtex
w <- capture.output(latex(f, file='', intercepts=FALSE,
       gtex=function(tau, digits) paste0(format(tau['g1'], digits=digits), 'h(y)')))
stopifnot(any(grepl(paste0('(', format(coef(f)['x * g1'], digits=7), 'h(y))'), w, fixed=TRUE)))
w <- capture.output(latex(f, file='', intercepts=FALSE, gtex=FALSE))
stopifnot(! any(grepl('Z\\hat{{\\tau}}g(y)', w, fixed=TRUE)),
          any(grepl('\\hat{{\\tau}}= &', w, fixed=TRUE)))
w <- withCallingHandlers(
       capture.output(latex(f, file='', intercepts=FALSE, gtex=function(tau) stop('x'))),
       warning=function(cond) invokeRestart('muffleWarning'))
stopifnot(! any(grepl('Z\\hat{{\\tau}}g(y)', w, fixed=TRUE)))

# ytrans returning an rms-classed matrix (pol): fits, and g(y) is written out
g <- function(y) pol(y, 2)
f <- orm(y ~ rcs(x, 4), ~ pol(x, 2), g)
stopifnot(is.null(oldClass(f$ytransmat)) || identical(class(f$ytransmat), c('matrix', 'array')))
w <- capture.output(latex(f, file='', intercepts=FALSE))
stopifnot(any(grepl('g_{2}(y)= & y^{2} \\\\', w, fixed=TRUE)), any(grepl('Z\\hat{{\\tau}}g(y)= &', w, fixed=TRUE)))
