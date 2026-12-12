## -----------------------------------------------------------------------
## latex.lrm and latex.orm, with three changes in each, all marked below:
##
## CHANGE A (caption): \begin{center} \bf caption \end{center} -> a
## $$\textbf{caption}$$ math-mode construction. The old version sits
## outside any math delimiters, so it's plain text with embedded raw
## LaTeX commands -- Pandoc drops raw LaTeX silently for any output
## format other than Markdown/LaTeX/Org/ConTeXt (Typst isn't among
## them), meaning every caption would simply vanish under
## prType='typst'. Display math is center-aligned by default in both
## real LaTeX and Typst, so \textbf{} inside $$...$$ reproduces the same
## visual result while staying in the confirmed-working math-content
## pathway. \textbf{} in math mode confirmed by direct compile test:
## words render correctly and stay separated, though exact multi-space
## runs within the caption text are not preserved (harmless for this
## use -- captions don't depend on exact internal spacing).
##
## CHANGE B (array column spec): bare \begin{array} -> \begin{array}{lll}
## -- same bug already fixed in latexrms itself: texmath's array reader
## requires an explicit column-spec argument and errors without one.
## This array is 3 columns (alpha-subscript label, "=", coefficient),
## confirmed by the &=& structure in the row-building paste() calls
## below.
##
## CHANGE C (typo, unrelated to Typst): c(w,"\\end{array}",sep="") ->
## c(w,"\\end{array}") -- c() has no sep= parameter; the original was
## silently creating a spurious named element rather than doing
## anything useful. Noticed in passing, not a Typst-specific fix.
## -----------------------------------------------------------------------
latex.lrm <-
  function(object, title, 
           file='',
           append=FALSE, which, varnames, columns=65, inline=FALSE, 
           before=if(inline)"" else "&", after="",
           pretrans=TRUE, caption=NULL, digits=.Options$digits, size='',
           ...)
{
  f <- object
  md <- prType() %in% c('html', 'md', 'markdown')
  
  if(missing(which) & !inline)
    {
      Y <- paste("\\mathrm{", as.character(attr(f$terms,"formula")[2]),
                 "}", sep="")
      lev <- names(f$freq)
      nrp <- f$non.slopes
      
      w <- '$$'
      
      j <- if(lev[2]=="TRUE") "" else paste("=", lev[2], sep="")
      if(nrp==1) w <- paste(w, "P(", Y, j,
           ") = \\frac{1}{1+\\exp(-X\\beta)}", sep="")

      else
        w <- paste(w,"P(", Y, 
                   "\\geq j) = \\frac{1}{1+\\exp(-\\alpha_{j}-X\\beta)}",
                   sep="")

      w <- paste(w, ", \\mathrm{~~where}$$", sep="")

      if(length(caption)) {
        if(md) w <- c(paste('<div align=center><strong>', caption,
                             '</strong></div>'), w)
        else
          w <- c(paste0("$$\\textbf{", caption, "}$$"), w)   ## CHANGE A
        }
      
      if(nrp > 1) {
        w <- c(w,"$$\\begin{array}{lll}")   ## CHANGE B, now $$-wrapped
        cof <- format(f$coef[1:nrp])
        for(i in 1:nrp)
          w <- c(w, paste("\\hat{{\\alpha}}_{\\rm ",
                          lev[i+1],"} &=&",cof[i],"\\\\",sep=""))
        w <- c(w,"\\end{array}$$")   ## CHANGE C, now $$-wrapped
      }
    }
  else w <- NULL
  
  if(missing(which) | missing(varnames)) at <- f$Design

  if(missing(which))    which    <- 1:length(at$name)
  if(missing(varnames)) varnames <- at$name[at$assume.code!=9]

  z <- latexrms(f, file='', which=which, varnames=varnames, 
           columns=columns, 
           before=before, after=after, prefix="X\\hat{{\\beta}}",
           inline=inline, pretrans=pretrans, digits=digits,
           size=size)
  if(inline) return(z)
  w <- c(w, z)
  if(file != '' || prType() == 'plain') {
    cat(w, file=file, append=append, sep='\n')
    return(invisible())
    }
  rendHTML(w, html=FALSE)
}


latex.orm <-
  function(object, title, 
           file='',
           append=FALSE, which, varnames, columns=65, inline=FALSE, 
           before=if(inline)"" else "&", after="",
           pretrans=TRUE, caption=NULL, digits=.Options$digits, size='',
           intercepts=nrp < 10, tau=NULL, ytrans_table=FALSE, ...)
{
  f <- object

  md <- prType() %in% c('html', 'md', 'markdown')
  # Claude Opus 5.5 2026-12-12          3 lines
  # ydep: fit has Y-dependent effects (yde/ytrans), typeset as Z tau g(y)
  ydep <- length(f$qyde) && f$qyde > 0
  hdr  <- missing(which) && ! inline
  clustername <- mixrename <- NULL

  if(missing(which) & !inline)
    {
      Y <- paste0("\\mathrm{", f$yname, "}")
      lev <- f$yunique
      nrp <- f$non.slopes

      z <- '\\alpha_{y} + X\\beta'
      zm <- '- \\alpha_{y} - X\\beta'
      if(ydep) {
        z  <- paste0(z,  ' + Z\\tau g(y)')
        zm <- paste0(zm, ' - Z\\tau g(y)')
      }

      clustername <- f$clusterInfo$name
      mixrename   <- f$clusterInfo$mix_rename
      if(length(clustername)) {
        extraterm <- if(length(mixrename)) c(paste0(c(' + ', ' - '),
                                             paste0(latexSN(f$sigma1), 'u_{j}(1 - w(t))'),
                                             c(' + ', ' - '),
                                             paste0(latexSN(f$sigma2), 'u_{j}w(t)'))) else
                                                    paste0(c(' + ', ' - '), 'u_{j}')
        z  <- paste0(z,  extraterm[1])
        zm <- paste0(zm, extraterm[2])
      }

      dist <-
        switch(f$family,
               logistic = paste('\\frac{1}{1+\\exp(', zm, ')}', sep=''),
               probit   = paste('\\Phi(', z, ')', sep=''),
               cauchit  = paste('\\frac{1}{\\pi}\\tan^{-1}(', z,
                 ') + \\frac{1}{2}', sep=''),
               loglog   = paste('\\exp(-\\exp(', zm, '))', sep=''),
               cloglog  = paste('1 - \\exp(-\\exp(', z, ')', sep=''))
               
      w <- '$$'
       
      cluscond    <- if(length(clustername)) paste0(', \\mathrm{', clustername, '}=j')
      mixrecond   <- if(length(mixrename)) ', t'
                     
      w <- paste(w, "P(", Y, 
                   "\\geq y | X", if(ydep) ", Z", cluscond, mixrecond, ") = ", dist, sep='')

      w <- paste(w, "\\mathrm{~~where}$$", sep="")

      if(length(caption)) {
        if(md) w <- c(paste('<div align=center><strong>', caption,
                             '</strong></div>'), w)
        else
          w <- c(paste0("$$\\textbf{", caption, "}$$"), w)   ## CHANGE A
        }
      
      if(intercepts) {
        nl <- as.numeric(lev)
        if(!any(is.na(nl))) lev <- format(nl, digits=digits)
          w <- c(w,"$$\\begin{array}{lll}")   ## CHANGE B, now $$-wrapped
          cof <- format(f$coef[1:nrp], digits=digits)
          for(i in 1:nrp)
            w <- c(w, paste("\\hat{{\\alpha}}_{\\mathrm{",
                            lev[i+1], "}} &=&", cof[i], "\\\\", sep=""))
          w <- c(w, "\\end{array}$$")   ## CHANGE C, now $$-wrapped
      }
    }
  else w <- NULL
  if(missing(which) | missing(varnames)) at <- f$Design

  if(missing(which)) which <- 1:length(at$name)
  if(missing(varnames)) varnames <- at$name[at$assume.code!=9]
  # Claude Opus 5.5 2026-12-12          entire block
  # For a yde fit, orm() appends each yde variable's tau positions to
  # f$assign so anova() tests them jointly with the ordinary effect.
  # latexrms() takes each term's coefficients from f$assign, so give it
  # a copy whose assign holds only intercept and beta positions (the
  # stored f$assign is unchanged).
  fl <- f
  qyde <- f$qyde
  if(length(qyde) && qyde > 0) {
    nbeta <- length(f$coefficients) - qyde * ncol(f$ytransmat)
    fl$assign <- lapply(f$assign, function(i) i[i <= nbeta])
  }
  z <-
  latexrms(fl, file='', append=TRUE, which=which, varnames=varnames,
           columns=columns, 
           before=before, after=after, prefix="X\\hat{{\\beta}}",
           inline=inline, pretrans=pretrans, digits=digits,
           size=size)
  if(inline) return(z)
  w <- c(w, z)
  # Claude Opus 5.5 2026-12-12          3 lines
  if(ydep && hdr)
    w <- c(w, latexYde(f, varnames=varnames, digits=digits, tau=tau,
                       ytrans_table=ytrans_table, columns=columns, xtex=z))
  if(length(clustername)) {
    extra <- if(length(mixrename)) paste0('u &\\sim& \\mathcal{N}(0, 1)\\\\') else
                                   paste0('u &\\sim& \\mathcal{N}(0, ', latexSN(f$sigma), '^{2})\\\\')
    extra <- c('$$\\begin{array}{ll}', extra, '\\end{array}$$')
    w <- c(w, extra)
  }
  if(file == '' && prType() != 'plain') return(rendHTML(w, html=FALSE))
  cat(w, file=file, append=append, sep='\n')
  invisible()
}


## Claude Opus 5.5 2026-12-12          entire block
## Helpers for latex.orm() when the fit has Y-dependent effects
## (orm(..., yde=, ytrans=)).  The model is
##   P(Y >= y | X, Z) = F(alpha_y + X beta + Z tau g(y))
## with Z the 1 x q yde design row, tau a q x m matrix and g(y) the
## m x 1 column of ytrans values.  latexYde() typesets Z in long form
## (following latexrms()'s conventions for the elements of X), tau-hat
## as a labeled table, and a definition of g(y).

##' Escape text for use inside \mathrm{}
##' @noRd
latexYdeEsc <- function(x) {
  x <- gsub('\\', '\\backslash ', x, fixed=TRUE)
  for(ch in c('{', '}', '&', '%', '_', '#', '$'))
    x <- gsub(ch, paste0('\\', ch), x, fixed=TRUE)
  gsub(' ', '\\ ', x, fixed=TRUE)
}

##' Format numbers for LaTeX with latexSN, one element at a time
##' @noRd
latexYdeNum <- function(x, digits)
  vapply(x, function(u) latexSN(format(u, digits=digits)), '')

##' LaTeX Names of the Columns of the yde Design Matrix Z
##'
##' Follows latexrms()'s conventions for the elements of X: variable
##' names in \mathrm with trailing digits as subscripts, [level] for
##' indicator variables, powers for pol(), (x-k)_+ for lsp(), primes
##' for the nonlinear rcs() basis functions (defined separately) and
##' \times for interactions.
##' @param f orm fit with qyde > 0
##' @param vmap named character vector mapping variable names to
##'   user-supplied display names
##' @param digits number of significant digits for rcs() definitions
##' @return list with names (one per Z column), defs (definition rows
##'   for rcs() basis functions), anyivar, anyplus
##' @noRd
latexYdeNames <- function(f, vmap=NULL, digits=4) {
  at  <- f$zDesign
  ac  <- at$assume.code
  nm  <- at$name
  za  <- f$zassign
  cn  <- at$colnames
  q   <- length(cn)
  vn  <- ifelse(nm %in% names(vmap), vmap[nm], nm)
  vs  <- sedit(vn, '*$', '_{*}', test=all.digits)
  mvn <- paste0('\\mathrm{', vs, '}')
  zn  <- alt <- rep('', q)
  defs <- character(0)
  anyivar <- anyplus <- FALSE
  from <- c('sqrt(*)',  'log(',  'I(*)', '1/(*)',   'pmin(', 'pmax(')
  to   <- c('\\sqrt{*}','\\log(','[*]',  '(*)^{-1}','\\min(','\\max(')
  tl <- names(za)
  ti <- which(ac != 8)    # Design terms that have columns, in assign order
  if(length(ti) == length(za)) for(j in seq_along(za)) {
    i    <- ti[j]
    cols <- za[[j]]
    a    <- ac[i]
    prm  <- at$parms[[nm[i]]]
    nam  <- mvn[i]
    r    <- NULL
    if(a == 1) {          # asis, possibly with an inner transformation
      t <- sedit(tl[j], nm[i], vn[i], wild.literal=TRUE)
      t <- sedit(t, from, to)
      t <- sedit(t, vn[i], vs[i], wild.literal=TRUE)
      r <- paste0('\\mathrm{', t, '}')
    }
    else if(a == 2) {     # pol
      pow <- seq_len(prm)
      r   <- ifelse(pow == 1, nam, paste0(nam, '^{', pow, '}'))
    }
    else if(a == 3) {     # lsp
      kn <- format(-prm, trim=TRUE)
      r  <- c(nam, paste0('(', nam, ifelse(prm < 0, '+', ''),
                          ifelse(prm != 0, kn, ''), ')_{+}'))
      anyplus <- TRUE
    }
    else if(a == 4) {     # rcs: x, x', x'', ... with x' etc. defined
      nk <- length(prm)
      r  <- c(nam, paste0(nam, strrep("'", seq_len(nk - 2))))
      for(k in seq_len(nk - 2)) {
        u <- rep(0, nk - 1)
        u[k + 1] <- 1
        b <- unclass(rcspline.restate(prm, u, x=nam, before='', after=''))
        b <- b[seq_len(nk + 1)]     # linear coefficient, then one per knot
        kf   <- vapply(abs(prm), format, '', digits=digits)
        kstr <- paste0(ifelse(prm < 0, '+', '-'), kf)
        bas <- c(nam, paste0('(', nam, kstr, ')_{+}^{3}'))
        nz  <- which(abs(b) > 1e-10 * max(abs(b)))
        trm <- paste0(ifelse(b[nz] < 0, ' - ', ' + '),
                      latexYdeNum(abs(b[nz]), digits), bas[nz], collapse='')
        trm <- sub('^ \\+ ', '', sub('^ - ', '-', trm))
        defs <- c(defs, paste0(r[k + 1], '= & ', trm, ' \\\\'))
      }
      anyplus <- TRUE
    }
    else if(a %in% c(5, 7)) {   # catg, scored -- same formatting as latexrms
      if(a == 7) prm <- format(prm)
      z  <- substring(prm, 1, 1) == '['
      u  <- ! z & a == 7
      p2 <- sedit(prm, c(' ', '&', '%'), c('\\ ', '\\&', '\\%'))
      p2 <- ifelse(z | u, p2, paste0('\\mathrm{', p2, '}'))
      p2 <- ifelse(z, paste(nam, '\\in ', p2), p2)
      p2 <- ifelse(u, paste(nam, '=', p2), p2)
      p3 <- paste0('[', ifelse(z | u, p2, paste0(nam, '=', p2)), ']')
      p2 <- paste0('[', p2, ']')
      if(a == 5) {
        r <- p2[-1]
        alt[cols] <- p3[-1]
      } else {
        r <- c(nam, p2[-(1 : 2)])
        alt[cols] <- c(nam, p3[-(1 : 2)])
      }
      anyivar <- TRUE
    }
    else if(a == 10)      # matrx
      r <- paste0('\\mathrm{', latexYdeEsc(cn[cols]), '}')
    else if(a == 11) {    # gTrans
      tx <- at$tex[[nm[i]]]
      if(length(tx)) {
        tx <- try(eval(parse(text=tx)), silent=TRUE)
        if(is.function(tx)) r <- tx(nam)
      }
    }
    if(length(r) == length(cols)) zn[cols] <- r
  }
  ## A level label shared by two factors would make [level] ambiguous;
  ## use [variable=level] for those columns
  if(any(duplicated(zn[zn != '']))) {
    d <- zn %in% zn[zn != ''][duplicated(zn[zn != ''])] & alt != ''
    zn[d] <- alt[d]
  }
  ## Interactions (and anything not handled above) from column names
  look <- zn
  names(look) <- cn
  for(c in which(zn == '')) {
    parts <- strsplit(cn[c], ' * ', fixed=TRUE)[[1]]
    pl    <- look[parts]
    zn[c] <- if(length(parts) > 1 && ! anyNA(pl) && all(pl != ''))
               paste(pl, collapse='\\times ')
             else paste0('\\mathrm{', latexYdeEsc(cn[c]), '}')
  }
  list(names=zn, defs=defs, anyivar=anyivar, anyplus=anyplus)
}

##' LaTeX for the Components of a ytrans Function
##'
##' Translates the body of a simple ytrans function into LaTeX: +, -,
##' *, /, ^, parentheses, log, exp, sqrt, abs, pmin, pmax, and
##' comparisons (typeset as Iverson brackets [y >= 20]); cbind() gives
##' one component per column.  Scalar numeric defaults of arguments
##' other than the first (e.g. from formals(yt)$bar <- mean(y)) are
##' substituted.  Anything else returns NULL so the caller can fall back.
##' @return named character vector, one element per ytrans column, with
##'   attribute iverson=TRUE if a comparison was used; or NULL
##' @noRd
latexYtrans <- function(fn, ytn, digits) {
  if(! is.function(fn)) return(NULL)
  fm <- formals(fn)
  if(! length(fm)) return(NULL)
  yname <- names(fm)[1]
  env <- list()
  for(a in names(fm)[-1]) {
    d <- fm[[a]]
    if(is.numeric(d) && length(d) == 1) env[[a]] <- d
  }
  e <- do.call('substitute', list(body(fn), env))
  iverson <- FALSE
  num <- function(x) {
    s <- format(x, digits=digits)
    if(grepl('e', s)) latexSN(s) else s
  }
  rec <- function(e) {
    if(is.numeric(e) && length(e) == 1) return(num(e))
    if(is.name(e)) {
      if(as.character(e) == yname) return('y')
      stop('unknown symbol')
    }
    if(! is.call(e)) stop('not a call')
    fun <- as.character(e[[1]])
    a   <- as.list(e)[-1]
    if(length(fun) != 1) stop('complex call')
    one <- function() if(length(a) == 1) rec(a[[1]]) else stop('arity')
    cmp <- c('>=' = '\\geq ', '>' = '>', '<=' = '\\leq ', '<' = '<',
             '==' = '=', '!=' = '\\neq ')
    if(fun %in% names(cmp)) {
      iverson <<- TRUE
      return(paste0('[', rec(a[[1]]), cmp[fun], rec(a[[2]]), ']'))
    }
    switch(fun,
           '('  = {
             b <- a[[1]]
             ## Parentheses are redundant around a name, a number or a
             ## comparison (already typeset in brackets)
             if(is.name(b) || is.numeric(b) ||
                (is.call(b) && as.character(b[[1]])[1] %in% names(cmp))) one()
             else paste0('(', one(), ')')
           },
           '{'  = one(),
           '+'  = if(length(a) == 1) one() else
                    paste(rec(a[[1]]), '+', rec(a[[2]])),
           '-'  = if(length(a) == 1) paste0('-', one()) else
                    paste(rec(a[[1]]), '-', rec(a[[2]])),
           '*'  = {
             if(is.numeric(a[[1]]) && a[[1]] == 1) rec(a[[2]])
             else if(is.numeric(a[[2]]) && a[[2]] == 1) rec(a[[1]])
             else paste0(rec(a[[1]]), '\\,', rec(a[[2]]))
           },
           '/'  = paste0('\\frac{', rec(a[[1]]), '}{', rec(a[[2]]), '}'),
           '^'  = {
             b <- a[[1]]
             simple <- is.name(b) || is.numeric(b) ||
                       (is.call(b) && identical(b[[1]], as.name('(')))
             paste0(if(simple) rec(b) else paste0('{', rec(b), '}'),
                    '^{', rec(a[[2]]), '}')
           },
           log  = paste0('\\log(', one(), ')'),
           exp  = paste0('\\exp(', one(), ')'),
           sqrt = paste0('\\sqrt{', one(), '}'),
           abs  = paste0('|', one(), '|'),
           pmin = paste0('\\min(', rec(a[[1]]), ', ', rec(a[[2]]), ')'),
           pmax = paste0('\\max(', rec(a[[1]]), ', ', rec(a[[2]]), ')'),
           as.numeric =, as.integer =, as.double =, I = one(),
           stop('unsupported function'))
  }
  r <- try({
    while(is.call(e) && identical(e[[1]], as.name('{')) && length(e) == 2) e <- e[[2]]
    if(is.call(e) && identical(e[[1]], as.name('cbind'))) {
      a <- as.list(e)[-1]
      if(length(a) != length(ytn)) stop('wrong number of columns')
      vapply(a, rec, '')
    }
    else {
      if(length(ytn) != 1) stop('wrong number of columns')
      rec(e)
    }
  }, silent=TRUE)
  if(inherits(r, 'try-error')) return(NULL)
  names(r) <- ytn
  attr(r, 'iverson') <- iverson
  r
}

##' LaTeX Display of Z, tau-hat and g(y) for an orm yde Fit
##' @param f orm fit with qyde > 0
##' @param varnames display names for the main model's predictors (as
##'   given to latex.orm)
##' @param tau show the tau-hat table?  Default: m <= 10
##' @param xtex the X beta-hat LaTeX already produced, used to avoid
##'   repeating the [c] and (x)_+ definitions
##' @return character vector of LaTeX lines
##' @noRd
latexYde <- function(f, varnames=NULL, digits=4, tau=NULL,
                     ytrans_table=FALSE, columns=65, xtex=character(0)) {
  q   <- f$qyde
  ytm <- f$ytransmat
  if(! is.matrix(ytm)) ytm <- matrix(ytm, ncol=1)
  m   <- ncol(ytm)
  if(! length(tau)) tau <- m <= 10
  ## Same naming rule as orm.fit() uses for the tau coefficients
  ytn <- dimnames(ytm)[[2]]
  named <- length(ytn) && all(ytn != '')
  if(! named)
    ytn <- if(m == 1L) 'yt' else paste0('yt', seq_len(m))
  isall <- identical(f$ytrans.type, 'all')

  at   <- f$Design
  vmap <- NULL
  if(length(varnames) && length(varnames) == sum(at$assume.code != 9)) {
    vmap <- varnames
    names(vmap) <- at$name[at$assume.code != 9]
  }
  zz <- latexYdeNames(f, vmap, digits=digits)
  zn <- zz$names

  cof <- f$coefficients
  nc  <- length(cof)
  Tau <- matrix(cof[(nc - q * m + 1) : nc], nrow=q, ncol=m)

  ## Labels for the elements of g(y): the ytrans column names, or
  ## g, g_1, g_2, ... when ytrans did not name its columns
  glab  <- if(named) paste0('\\mathrm{', latexYdeEsc(ytn), '}')
           else if(m == 1) 'g' else paste0('g_{', seq_len(m), '}')
  gname <- if(named) paste0('g_{', glab, '}(y)') else paste0(glab, '(y)')
  rows <- character(0)
  ## Pandoc's LaTeX math reader (used for Typst output) flattens a nested
  ## array into the outer one unless it has delimiters, so for Typst the
  ## labeled tables get brackets (and Typst drops the rules)
  typ <- prType() == 'typst'
  lb  <- if(typ) '\\left[' else ''
  rb  <- if(typ) '\\right]' else ''

  ## Z in long form: a row vector, or a comma-separated list over
  ## several lines when there are many columns
  if(q <= 10)
    rows <- c(rows, paste0('Z= & \\left[\\begin{array}{', strrep('c', q), '}',
                           paste(zn, collapse=' & '), '\\end{array}\\right] \\\\'))
  else {
    per <- 8
    grp <- split(zn, ceiling(seq_along(zn) / per))
    for(i in seq_along(grp)) {
      txt <- paste(grp[[i]], collapse=',~')
      rows <- c(rows,
                paste0(if(i == 1) 'Z= & (' else '& ~~',
                       txt, if(i < length(grp)) ',' else ')', ' \\\\'))
    }
  }

  ## tau-hat: labeled table, rows = elements of Z, columns = g(y) elements
  if(tau) {
    cells <- matrix(latexYdeNum(Tau, digits), nrow=q)
    head  <- paste0(' & ', paste(glab, collapse=' & '))
    body  <- vapply(seq_len(q), function(i)
                      paste0(zn[i], ' & ', paste(cells[i, ], collapse=' & ')), '')
    rows  <- c(rows, paste0('\\hat{{\\tau}}= & ', lb, '\\begin{array}{l|', strrep('r', m), '}',
                            head, ' \\\\ \\hline ', paste(body, collapse=' \\\\{} '),
                            '\\end{array}', rb, ' \\\\'))
  }
  else
    rows <- c(rows, paste0('\\hat{{\\tau}}= & ', q, '\\times ', m,
                           '~\\mathrm{matrix~not~shown} \\\\'))

  ## g(y)
  yl   <- f$yunique
  ylab <- if(is.numeric(yl)) vapply(yl, format, '', digits=digits)
          else paste0('\\mathrm{', latexYdeEsc(as.character(yl)), '}')
  if(m > 1 && ! isall)
    rows <- c(rows, paste0('g(y)= & \\left[\\begin{array}{c}',
                           paste(gname, collapse=' \\\\{} '),
                           '\\end{array}\\right] \\\\'))
  iverson <- FALSE
  if(isall) {
    v <- paste(ylab[match(ytn, as.character(yl))], collapse=',~')
    rows <- c(rows,
              paste0('g(y)= & (g_{v}(y))^{\\prime},~v = ', v, ' \\\\'),
              'g_{v}(y)= & 1~\\mathrm{if}~y = v,~0~\\mathrm{otherwise} \\\\')
  }
  else {
    ## Rows 2, ..., k+1 of ytransmat are g at the cutoffs y_2, ..., y_{k+1}
    G   <- ytm[-1, , drop=FALSE]
    cy  <- ylab[-1]
    key <- apply(G, 1, function(u) paste(format(u, digits=15), collapse='|'))
    st  <- which(c(TRUE, key[-1] != key[-length(key)]))   # run starts
    nr  <- length(st)
    done <- FALSE
    if(ytrans_table && nr <= 15) {
      val <- vapply(st, function(s) {
        u <- latexYdeNum(G[s, ], digits)
        if(m == 1) u else paste0('(', paste(u, collapse=', '), ')^{\\prime}')
      }, '')
      cond <- if(nr == 1) '\\mathrm{all}~y'
              else vapply(seq_len(nr), function(r)
                if(r == 1) paste0('y < ', cy[st[2]])
                else if(r == nr) paste0('y \\geq ', cy[st[r]])
                else paste0(cy[st[r]], ' \\leq y < ', cy[st[r + 1]]), '')
      rows <- c(rows, paste0(if(m > 1) '& = ' else 'g(y)= & ',
                             '\\left\\{\\begin{array}{ll}',
                             paste(val, '& \\quad', cond, collapse=' \\\\{} '),
                             '\\end{array}\\right. \\\\'))
      done <- TRUE
    }
    if(! done) {
      ## Identity ytrans (e.g. ytrans=I): g(y) = y
      ident <- m == 1 && is.numeric(yl) &&
               isTRUE(all.equal(as.numeric(ytm[, 1]), as.numeric(yl)))
      gx <- if(ident) 'y' else latexYtrans(f$ytrans, ytn, digits)
      if(length(gx)) {
        if(! ident) iverson <- attr(gx, 'iverson')
        rows <- c(rows,
                  if(m == 1) paste0('g(y)= & ', gx, ' \\\\')
                  else paste0(gname, '= & ', gx, ' \\\\'))
      }
      else if(ytrans_table) {
        ## Fallback: g at up to 8 of the cutoffs
        k  <- nrow(G)
        ii <- unique(round(seq(1, k, length.out=min(k, 8))))
        hd <- paste0('y & ', paste(gname, collapse=' & '))
        bd <- vapply(ii, function(i)
                       paste0(cy[i], ' & ',
                              paste(latexYdeNum(G[i, ], digits), collapse=' & ')), '')
        rows <- c(rows, paste0('g(y)= & ', lb, '\\begin{array}{r|', strrep('r', m), '}',
                               hd, ' \\\\ \\hline ', paste(bd, collapse=' \\\\{} '),
                               '\\end{array}', rb, '~\\mathrm{at~selected}~y \\\\'))
      }
      else
        rows <- c(rows, paste0(if(m > 1) '& = ' else 'g(y)= & ',
                               '\\mathrm{ytrans}(y) \\\\'))
    }
  }

  ## Definitions: rcs basis functions, then [c], (x)_+ and [a] if not
  ## already given in the X beta-hat display
  defs <- zz$defs
  xt   <- paste(xtex, collapse=' ')
  if(zz$anyivar && ! grepl('[c]= &', xt, fixed=TRUE))
    defs <- c(defs, '[c]= & 1~\\mathrm{if~subject~is~in~group}~c,~0~\\mathrm{otherwise} \\\\')
  if(zz$anyplus && ! grepl('(x)_{+}= &', xt, fixed=TRUE))
    defs <- c(defs, '(x)_{+}= & x~\\mathrm{if}~x > 0,~0~\\mathrm{otherwise} \\\\')
  if(iverson)
    defs <- c(defs, '[a]= & 1~\\mathrm{if}~a~\\mathrm{is~true},~0~\\mathrm{otherwise} \\\\')
  if(length(defs)) {
    rows[length(rows)] <- paste0(rows[length(rows)], '{} \\\\{}')
    rows <- c(rows, defs)
  }

  ## A row starting with [ right after a row break would be read as an
  ## optional spacing argument of the break
  rows <- ifelse(substring(rows, 1, 1) == '[', paste0('{}', rows), rows)
  c('$$\\begin{array}{ll}', rows, '\\end{array}$$')
}
