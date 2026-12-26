# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.5
# Licence GPL v3

#-------------
methodInfo <- list(name=c('ranger','rangerRF','rangerForest'),
                   packages='ranger',
                   modelTypes = c('pa','pb','ab','gaussian','n'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame'),
                   fitSettings = list(num.trees=1000,
                                      mtry=NULL,
                                      importance='none',
                                      probability=TRUE,
                                      quantreg=FALSE,
                                      keep.inbag = FALSE,
                                      num.threads=1,
                                      verbose = FALSE
                   ),
                   fitFunction = 'ranger',
                   settingRules = function(x='sdmVariables',f='fitSettings') {
                     if (x@distribution %in% c('poisson','gaussian')) f[['probability']] <- FALSE
                     # The Poisson rule shrinks an empty leaf towards its parent.
                     if (x@distribution == 'poisson') {
                       if ('poisson.tau' %in% names(formals(ranger::ranger))) f[['splitrule']] <- 'poisson'
                       else warning('This ranger version lacks the Poisson rule. Using the regression default.')
                     }
                     list(fitSettings=f)
                   },
                   tuneParams = NULL,
                   predictParams=list(object='model',data='sdmDataFrame'),
                   predictSettings=list(type='response',num.threads=1,se.method = "infjack",verbose=FALSE,seed=NULL),
                   predictFunction=function(object,data,type,num.threads,se.method,verbose,seed) {
                     p <- predict(object,data=data,type=type,num.threads=num.threads,verbose=verbose,seed=seed)$predictions
                     if (!is.matrix(p)) return(p)
                     if (!identical(object$treetype,'Probability estimation') || !type %in% c('response','se')) return(p[,2])
                     # A numeric response gives unnamed columns in the fitted class order.
                     # Factor probabilities are named and can use a different order.
                     classes <- colnames(p)
                     if (is.null(classes) && is.null(object$forest$levels)) classes <- object$forest$class.values
                     if (ncol(p)!=2L || length(classes)!=2L || anyNA(classes) || anyDuplicated(classes) || !'1' %in% classes)
                       stop('Cannot identify the presence class in the ranger probabilities.')
                     p[,match('1',classes)]
                   },
                   #------ metadata (optional):
                   title='Random Forest (Ranger)',
                   creator='Babak Naimi',
                   authors=c('Marvin N. Wright'), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry('Article',title = " ranger: A fast implementation of random forests for high dimensional data in C++ and R",
                                          author = as.person("M.N. Wright [aut]"),
                                          year = "2017",
                                          journal = "J Stat Softw",
                                          number="77",
                                          pages="1-17"
                   )
                   ),
                   description="a fast implementation of random forests (Breiman 2001) or recursive partitioning, particularly suited for high dimensional data."
)