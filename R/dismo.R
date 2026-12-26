# Author: Babak Naimi, naimi.b@gmail.com
# Date :  April 2018
# last update: Dec. 2026
# Version 1.1
# Licence GPL v3

#-------------


# Profile-based methods used from the package dismo:


.bioclimDismo <- function(formula,data,...) {
  nsp <- deparse(formula[[2]])
  w <- data[,nsp] == 1
  x <- data[w,colnames(data) != nsp]
  nFact <- .where(is.factor,x)
  if (any(nFact)) x <- x[,-which(nFact),drop=FALSE]
  if (ncol(x) < 2) stop('At least two continous variables are needed to fit the model!')
  dismo::bioclim(x=x,...)
}

#-----------

.domainDismo <- function(formula,data,...) {
  nsp <- deparse(formula[[2]])
  w <- data[,nsp] == 1
  x <- data[w,colnames(data) != nsp]
  nFact <- .where(is.factor,x)
  if (any(nFact)) x <- x[,-which(nFact),drop=FALSE]
  if (ncol(x) < 2) stop('At least two continous variables are needed to fit the model!')
  dismo::domain(x=x,...)
}

#----------

.mahalDismo <- function(formula,data,score='dismo',indicators=NULL,...) {
  if (!identical(score,'dismo') && !identical(score,'chisq'))
    stop('Choose score="dismo" or score="chisq" for mahal.dismo.')
  nsp <- deparse(formula[[2]])
  w <- data[,nsp] == 1
  x <- data[w,!names(data) %in% c(nsp,indicators),drop=FALSE]
  x <- x[,vapply(x,is.numeric,logical(1)),drop=FALSE]
  if (ncol(x) < 2) stop('At least two continuous predictors are needed for mahal.dismo.')
  m <- dismo::mahal(x=x,...)
  attr(m,'sdmScore') <- score
  if (score=='chisq') attr(m,'sdmCenter') <- colMeans(m@presence)
  m
}

.predictMahalDismo <- function(object,x,...) {
  # Earlier fits and the default retain dismo's nearest-presence score.
  if (!identical(attr(object,'sdmScore',exact=TRUE),'chisq')) return(predict(object,x,...))
  # Upper tail for squared distance from the centroid, with one degree
  # of freedom per fitted predictor. This measures environmental similarity.
  center <- attr(object,'sdmCenter',exact=TRUE)
  if (!all(names(center) %in% colnames(x))) stop('Missing predictors for mahal.dismo.')
  x <- x[,names(center),drop=FALSE]
  if (!all(vapply(as.data.frame(x),is.numeric,logical(1)))) stop('Expected numeric predictors for mahal.dismo.')
  d2 <- mahalanobis(x,center,object@cov,inverted=TRUE)
  stats::pchisq(d2,df=length(center),lower.tail=FALSE)
}
