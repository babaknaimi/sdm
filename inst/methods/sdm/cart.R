# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.3
# Licence GPL v3

#-------------
methodInfo <- list(name=c('cart','CART','tree'),
                   packages='tree',
                   modelTypes = c('pa','pb','ab','gaussian','n'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame'),
                   fitSettings = list(method = "recursive.partition",split = "deviance",x=FALSE,y=FALSE,wts=FALSE,model=FALSE),
                   fitFunction=function(formula,data,...,poissonCV=Inf) {
                     fit <- do.call(tree::tree,list(formula=formula,data=data,...))
                     if (identical(poissonCV,Inf)) return(fit)
                     if (!is.numeric(poissonCV) || length(poissonCV)!=1L ||
                         !is.finite(poissonCV) || poissonCV<=0)
                       stop('poissonCV should be positive or Inf.')
                     # Gamma-Poisson node rates with unit exposure. Use the root
                     # rate of this training split, including repeated draws.
                     mu <- fit$frame$yval[1]
                     if (mu>0) {
                       n <- fit$frame$n
                       a <- 1/poissonCV^2
                       attr(fit,'sdmCountRates') <- (n*fit$frame$yval+a)/(n+a/mu)
                     }
                     fit
                   },
                   settingRules = function(x='sdmVariables',f='fitSettings') {
                     if (x@distribution == 'poisson') f[['poissonCV']] <- 1
                     list(fitSettings=f)
                   },
                   tuneParams = NULL,
                   predictParams=list(object='model',newdata='sdmDataFrame'),
                   predictSettings=list(type='vector'),
                   predictFunction=function(object,newdata,type='vector',...) {
                     rates <- attr(object,'sdmCountRates',exact=TRUE)
                     if (!is.null(rates) && type=='vector') object$frame$yval <- rates
                     predict(object,newdata=newdata,type=type,...)
                   },
                   #------ metadata (optional):
                   title='Classification or Regression Tree',
                   creator='Babak Naimi',
                   authors=c('B. D. Ripley'), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry('book',title = "Classification and Regression Trees",
                                          author = as.person("L. Breiman [aut], J.H. Friedman [aut], R.A. Olshen [aut], C.J. Stone [aut]"),
                                          year='1984',
                                          publisher = "Wadsworth"
                   )
                   ),
                   description='A tree is grown by binary recursive partitioning using the response in the specified formula and choosing splits from the terms of the right-hand-side'
)