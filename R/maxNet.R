# Author: Babak Naimi, naimi.b@gmail.com
# Date :  Jan 2024
# last update: Dec. 2026
# Version 1.2
# Licence GPL v3
#-------------


.maxNet <- function(formula,data,f=NULL,regfun = NULL ,regmult = 1,addsamplestobackground=TRUE,...) {
  nsp <- deparse(formula[[2]])
  p <- data[,nsp]
  x <- data[,colnames(data) != nsp]
  
  if (missing(f) || is.null(f)) f <- maxnet::maxnet.formula(p,x)
  if (missing(regfun) || is.null(regfun)) regfun <- maxnet::maxnet.default.regularization
  if (missing(regmult) || is.null(regmult)) regmult <- 1
  if (missing(addsamplestobackground) || is.null(addsamplestobackground)) addsamplestobackground <- TRUE
  
  maxnet::maxnet(p=p,data=x,f=f,regfun=regfun,regmult=regmult,addsamplestobackground=addsamplestobackground,...)
}
