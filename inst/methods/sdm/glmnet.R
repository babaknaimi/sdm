# Author: Babak Naimi, naimi.b@gmail.com
# Date :  March. 2016
# last update: Dec. 2026
# Version 1.7
# Licence GPL v3

#-------------
methodInfo <- list(name=c('glmnet','GLMNET','glmelastic','glmlasso'),
                   packages='glmnet',
                   modelTypes = c('pa','pb','ab','gaussian','n'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame',v='sdmVariables'),
                   fitSettings = list(family='binomial',alpha=1),
                   fitFunction = function(formula,data,family,v,...) {
                     design <- .fitMatrix(formula,data)
                     x <- design$x
                     y <- .getData.sdmY(formula,data)
                     if (family == 'binomial') m <- glmnet::cv.glmnet(x,y,family="binomial",type.measure = 'auc')
                     else m <- glmnet::cv.glmnet(x,y,family=family)
                     fit <- glmnet::glmnet(x=x,y=y,family=family,lambda=m$lambda.1se,...)
                     attr(fit,'sdmScale') <- design$frame
                     fit
                   },
                   settingRules = function(x='sdmVariables',f='fitSettings') {
                     if (x@distribution %in% c('poisson','gaussian','multinomial')) {
                       f[['family']] <- x@distribution
                     }
                     list(fitSettings=f)
                   },
                   tuneParams = NULL,
                   predictParams=list(object='model',formula='standard.formula',newx='sdmDataFrame',v='sdmVariables'),
                   predictSettings=list(type='response'),
                   predictFunction=function(object,formula,newx,type,v,...) {
                     newx <- .predictMatrix(object,formula,newx,frame=v@varInfo$numeric)
                     predict(object,newx,type=type,...)[,1]
                   },
                   #------ metadata (optional):
                   title='GLM with lasso or elasticnet regularization',
                   creator='Babak Naimi',
                   authors=c('Jerome Friedman, Trevor Hastie, Noah Simon and Rob Tibshirani'), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry('Article',title = "Regularization Paths for Generalized Linear Models via Coordinate Descent,",
                                          author = as.person("J. Friedman [aut], T. Hastie [aut], R. Tibshirani [aut]"),
                                          year='2008',
                                          journal = "Journal of Statistical Software",
                                          number="33/1",
                                          pages="1-22"
                   )
                   ),
                   description="Fit a generalized linear model via penalized maximum likelihood. The regularization path is computed for the lasso or elasticnet penalty at a grid of values for the regularization parameter lambda."
)