# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.3
# Licence GPL v3

#-------------
methodInfo <- list(name=c('rf','RF','randomForest','rforest'),
                   packages='randomForest',
                   modelTypes = c('pa','pb','ab','gaussian','n'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame'),
                   fitSettings = list(ntree=1000,
                                      replace=TRUE,
                                      importance=TRUE
                   ),
                   fitFunction=function(formula,data,...,poissonCV=Inf) {
                     args <- list(formula=formula,data=data,...)
                     if (identical(poissonCV,Inf)) return(do.call(randomForest::randomForest,args))
                     if (!is.numeric(poissonCV) || length(poissonCV)!=1L ||
                         !is.finite(poissonCV) || poissonCV<=0)
                       stop('poissonCV should be positive or Inf.')
                     keep <- isTRUE(args$keep.inbag)
                     args$keep.inbag <- TRUE
                     fit <- do.call(randomForest::randomForest,args)
                     # Gamma-Poisson shrinkage for the regression forest. Count
                     # bootstrap multiplicities, not just unique training rows.
                     mu <- mean(data[[1]])
                     if (mu>0) {
                       k <- fit$ntree
                       if (is.null(fit$forest) || nrow(fit$inbag)!=nrow(data) || !is.null(fit$coefs))
                         stop('Count smoothing needs an ordinary regression forest. Use poissonCV=Inf for raw estimates.')
                       size <- events <- matrix(0,fit$forest$nrnodes,k)
                       block <- max(1L,floor(1e6/k))
                       for (i in seq.int(1L,nrow(data),by=block)) {
                         rows <- i:min(nrow(data),i+block-1L)
                         nodes <- attr(predict(fit,data[rows,,drop=FALSE],nodes=TRUE),'nodes')
                         for (j in seq_len(k)) {
                           freq <- fit$inbag[rows,j]
                           sums <- rowsum(cbind(freq,freq*data[[1]][rows]),nodes[,j],reorder=FALSE)
                           leaf <- as.integer(rownames(sums))
                           size[leaf,j] <- size[leaf,j]+sums[,1]
                           events[leaf,j] <- events[leaf,j]+sums[,2]
                         }
                       }
                       # A leaf without routed training records gets the prior mean.
                       a <- 1/poissonCV^2
                       attr(fit,'sdmCountRates') <- (events+a)/(size+a/mu)
                     }
                     if (!keep) fit$inbag <- NULL
                     fit
                   },
                   settingRules = function(x='sdmVariables',f='fitSettings') {
                     if (x@distribution == 'poisson') f[['poissonCV']] <- 1
                     list(fitSettings=f)
                   },
                   tuneParams = NULL,
                   predictParams=list(object='model',newdata='sdmDataFrame'),
                   predictSettings=list(type='response'),
                   predictFunction=function(object,newdata,type='response',...) {
                     rates <- attr(object,'sdmCountRates',exact=TRUE)
                     if (!is.null(rates)) object$forest$nodepred <- rates
                     predict(object,newdata=newdata,type=type,...)
                   },
                   #------ metadata (optional):
                   title='Random Forest',
                   creator='Babak Naimi',
                   authors=c('Andy Liaw','Matthew Wiener'), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry('Article',title = "Random Forests",
                                          author = as.person("L. Breiman [aut]"),
                                          year = "2001",
                                          journal = "Machine Learning",
                                          number="45(1)",
                                          pages="5-32"
                   )
                   ),
                   description="implements Breiman's random forest algorithm (based on Breiman and Cutler's original Fortran code) for classification and regression."
)