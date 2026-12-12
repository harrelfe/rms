\name{latex.cph}
\alias{latex.cph}
\alias{latex.lrm}
\alias{latex.ols}
\alias{latex.orm}
\alias{latex.pphsm}
\alias{latex.psm}
\title{LaTeX Representation of a Fitted Cox Model}

\description{Renders a LaTeX, html, or Typst representation of the
fitted model, according to \code{options(prType=)}.

For an \code{orm} fit with Y-dependent predictor effects (\code{yde} and
\code{ytrans} given to \code{orm}), the model is written
\eqn{P(Y \geq y | X, Z) = F(\alpha_{y} + X\beta + Z\tau g(y))}, where
\eqn{Z} is the \eqn{1 \times q} design row for the \code{yde} formula,
\eqn{\tau} is a \eqn{q \times m} matrix and \eqn{g(y)} is the
\eqn{m \times 1} vector computed by \code{ytrans}.  After
\eqn{X\hat{\beta}}, the elements of \eqn{Z} are written out the same
way as the elements of \eqn{X}, \eqn{\hat{\tau}} is shown as a table
whose rows are labeled by the elements of \eqn{Z} and whose columns are
labeled by the \code{ytrans} column names (\eqn{g}, or
\eqn{g_{1}, g_{2}, \ldots}, when \code{ytrans} does not name its
columns), and \eqn{g(y)} is defined.  \eqn{g(y)} is given as indicators
of \eqn{Y} levels for \code{ytrans="all"}, as \eqn{y} for an identity
\code{ytrans} such as \code{I}, and otherwise as a formula translated
from the body of \code{ytrans} (simple arithmetic, \code{log},
\code{exp}, \code{sqrt}, \code{abs}, \code{pmin}, \code{pmax},
comparisons and \code{cbind}, with numeric argument defaults
substituted).  When the body cannot be translated, \eqn{g(y)} is shown
as \eqn{\mathrm{ytrans}(y)}.  Specify \code{ytrans_table=TRUE} to
tabulate \eqn{g(y)} instead: as a piecewise function of \eqn{y} when
its values at the distinct \eqn{Y} cutoffs form at most 15 runs of
identical values, and, when the body cannot be translated, at selected
values of \eqn{y}.  For
Typst output the \eqn{\hat{\tau}} table is enclosed in brackets and
its rules are not shown.  These extra displays are not produced when
\code{which} is given or \code{inline=TRUE}.}

\usage{
\method{latex}{cph}(object, title,
      file='', 
      append=FALSE, surv=TRUE, maxt=FALSE, which=NULL, varnames, columns=65, 
      inline=FALSE, before=if(inline)"" else "&", after="", dec=3,
      pretrans=TRUE, caption, digits=.Options$digits, size="",
      \dots) # for cph fit

\method{latex}{lrm}(object, title, file, append, which, varnames,
columns, inline, before, after, pretrans, caption,
digits=.Options$digits, size="", \dots) # for lrm fit

\method{latex}{ols}(object, title, file, append, which, varnames,
columns, inline, before, after, pretrans, caption,
digits=.Options$digits, size="", \dots) # ols fit

\method{latex}{orm}(object, title, file, append, which, varnames,
columns, inline, before, after, pretrans, caption,
digits=.Options$digits, size="", intercepts=nrp < 10, tau=NULL,
ytrans_table=FALSE, \dots) # for orm fit

\method{latex}{pphsm}(object, title, file, append, which=NULL, varnames,
columns, inline, before, after, pretrans, caption,
digits=.Options$digits, size="", \dots) # pphsm fit

\method{latex}{psm}(object, title, file, append, which=NULL, varnames,
columns, inline, before, after, pretrans, caption,
digits=.Options$digits, size="", \dots) # psm fit
}
\arguments{
\item{object}{
a fit object created by a \code{rms} fitting function.
}
\item{title}{ignored}
\item{file,append}{see \code{\link[Hmisc:latex]{latex.default}}.  Defaults to
	the console.  When using html/markdown, \code{file} is ignored.}
\item{surv}{
if \code{surv=TRUE} was specified to \code{cph}, the underlying survival
probabilities from \code{object$surv.summary} will be placed in a table
unless \code{surv=FALSE}.
}
\item{maxt}{
if the maximum follow-up time in the data (\code{object$maxtime}) exceeds the
last entry in \code{object$surv.summary}, underlying survival estimates at
\code{object$maxtime} will be added to the table if \code{maxt=TRUE}.
}
\item{which,varnames,columns,inline,before,dec,pretrans}{see
  \code{\link[Hmisc]{latex.default}}}
\item{after}{if not an empty string, added to end of markup if
  \code{inline=TRUE}}
\item{caption}{a character string specifying a title for the equation to
  be centered and typeset in bold face.   Default is no title.
}
\item{digits}{see \link{latexrms}}
\item{size}{a LaTeX size to use, without the slash.  Default is the
  prevailing size}
\item{intercepts}{for \code{orm} fits.  Default is to print intercepts
	if they are fewer than 10 in number.  Set to \code{TRUE} or
	\code{FALSE} to force.}
\item{tau}{for \code{orm} fits with Y-dependent effects.  Default is to
	show the \eqn{\hat{\tau}} table if \code{ytrans} has at most 10
	columns.  Set to \code{TRUE} or \code{FALSE} to force.}
\item{ytrans_table}{for \code{orm} fits with Y-dependent effects.  Set
	to \code{TRUE} to tabulate \eqn{g(y)}; see Description.}
\item{\dots}{ignored}
}
\value{
the name of the created file, with class \code{c("latex","file")}.  This
object works with latex viewing and printing commands in Hmisc.  If
\code{file=''} and \code{options(prType=x} is in effect, where \code{x}
is \code{"html", "typst", "markdown"} or \code{"md"}, the result is run through
\code{knitr::asis_output} so that it will be rendered correctly no
matter which options are in effect in the chunk header.
}
\author{
Frank Harrell\cr
Department of Biostatistics, Vanderbilt University\cr
fh@fharrell.com
}
\seealso{
\code{\link{latexrms}}, \code{\link[Hmisc]{rcspline.restate}},
\code{\link[Hmisc]{latex}}
}
\examples{
\dontrun{
require(survival)
units(ftime) <- "Day"
f <- cph(Surv(ftime, death) ~ rcs(age)+sex, surv=TRUE, time.inc=60)
w <- latex(f, file='f.tex')  #Interprets fitted model and makes table of S0(t)
               #for t=0,60,120,180,...
w              #displays image, if viewer installed and file given above
latex(f)   # send LaTeX code to the console for knitr
options(prType='html')
latex(f)       # for use with knitr and R Markdown/Quarto using MathJax
options(prType='typst')
latex(f)       # for use with knitr and Quarto Typst output
}
}
\keyword{regression}
\keyword{character}
\keyword{survival}
\keyword{interface}
\keyword{models}
