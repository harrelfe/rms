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
stopifnot(any(grepl('\\hat{{\\tau}}=', w, fixed=TRUE)))
tau <- coef(f)[c('x1 * event', 'x2=c * event2')]
for(u in tau) stopifnot(any(grepl(format(u, digits=7), w, fixed=TRUE)))
# Default: g(y) from the ytrans formula; ytrans_table=TRUE: piecewise
stopifnot(any(grepl('g_{\\mathrm{event2}}(y)= & [y\\geq 21]', w, fixed=TRUE)))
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
stopifnot(any(grepl('g_{\\mathrm{quad}}(y)= & \\frac{(y - ', w, fixed=TRUE)))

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
w <- capture.output(latex(f, file=''))
w
stopifnot(any(grepl('\\begin{array}{l|r} & g \\\\', w, fixed=TRUE)))
stopifnot(any(grepl('g(y)= & y \\\\', w, fixed=TRUE)))
w <- capture.output(latex(f, file='', ytrans_table=TRUE))
stopifnot(any(grepl('0.2889 \\leq y < 0.3944', w, fixed=TRUE)))
