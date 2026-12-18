library(rms)

d <- data.frame(y=c(1, 2, 3))
expected <- with(d, cr.setup(y))
stopifnot(identical(cr.setup(d$y), expected),
          identical(cr.setup(c(1, 2, 3)), expected),
          identical(do.call(cr.setup, list(d$y)), expected))

rating <- ordered(c('low', 'middle', 'high', NA),
                  levels=c('low', 'middle', 'high'))
direct <- cr.setup(rating)
expressed <- cr.setup(identity(rating))
stopifnot(identical(levels(direct$cohort), c('all', 'rating>=middle')),
          identical(levels(expressed$cohort), c('all', 'y>=middle')))
levels(direct$cohort) <- levels(expressed$cohort)
stopifnot(identical(expressed, direct))
