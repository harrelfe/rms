library(rms)

f <- ols(mpg ~ wt + hp, data=mtcars)
g <- ols(mpg ~ wt + hp + qsec, data=mtcars)
fits <- list(f, g)

table_without_call <- function(x) {
  attr(x, 'obj.name') <- NULL
  x
}

expected <- lapply(list(anova(f), anova(g)), table_without_call)
forwarded <- lapply(lapply(fits, anova), table_without_call)
stopifnot(identical(forwarded, expected))

expected <- lapply(list(anova(f, hp), anova(g, hp)), table_without_call)
bare <- lapply(lapply(fits, anova, hp), table_without_call)
quoted <- lapply(lapply(fits, anova, 'hp'), table_without_call)
stopifnot(identical(bare, expected), identical(quoted, expected))

expected <- lapply(list(anova(f, hp, test='Chisq'),
                       anova(g, hp, test='Chisq')), table_without_call)
forwarded <- lapply(lapply(fits, anova, hp, test='Chisq'), table_without_call)
stopifnot(identical(forwarded, expected))
