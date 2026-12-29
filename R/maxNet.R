# Author: Babak Naimi, naimi.b@gmail.com
# Date :  Jan 2024
# last update: Dec. 2026
# Version 1.4
# Licence GPL v3
#-------------


.maxNet <- function(formula,data,f=NULL,regfun = NULL ,regmult = 1,addsamplestobackground=TRUE,...) {
  nsp <- deparse(formula[[2]])
  p <- data[,nsp]
  x <- data[,colnames(data) != nsp,drop=FALSE]
  
  if (missing(f) || is.null(f)) {
    # A rare factor level can be absent in one training fold. A constant
    # dummy gives undefined hinge features and model.matrix drops the rows.
    vary <- vapply(x,function(v) any(v!=v[1L],na.rm=TRUE),logical(1))
    if (!any(vary)) stop('maxNet needs a predictor that varies in the training records.')
    x <- x[,vary,drop=FALSE]
    f <- maxnet::maxnet.formula(p,x)
  }
  if (missing(regfun) || is.null(regfun)) regfun <- maxnet::maxnet.default.regularization
  if (missing(regmult) || is.null(regmult)) regmult <- 1
  if (missing(addsamplestobackground) || is.null(addsamplestobackground)) addsamplestobackground <- TRUE
  
  maxnet::maxnet(p=p,data=x,f=f,regfun=regfun,regmult=regmult,addsamplestobackground=addsamplestobackground,...)
}
#-------------
# maxnet's feature matrix can omit rows with missing values. Scatter the
# predictions back onto the original rows, including fully missing batches.
.predictMaxNet <- function(object,newdata,...) {
  if (!anyNA(newdata)) return(stats::predict(object,newdata,...))
  vars <- intersect(names(object$levels),names(newdata))
  ok <- stats::complete.cases(if (length(vars)) newdata[,vars,drop=FALSE] else newdata)
  out <- rep(NA_real_,nrow(newdata))
  if (any(ok)) {
    z <- stats::predict(object,newdata[ok,,drop=FALSE],...)
    if (length(z)!=sum(ok)) stop('Unexpected number of predictions from maxNet.')
    out[ok] <- z
  }
  out
}
