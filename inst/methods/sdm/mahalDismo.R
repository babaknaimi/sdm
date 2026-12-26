# Author: Babak Naimi, naimi.b@gmail.com
# Date :  April 2018
# last update: Dec. 2026
# Version 1.1
# Licence GPL v3

#-------------
methodInfo <- list(name=c('mahal.dismo','MahalDismo','mahalanoubisDismo','mahalanobisDismo','mahal.dis','mahalD'),
                   packages=c('dismo'),
                   modelTypes = c('po'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame'),
                   fitSettings = list(score='dismo'),
                   fitFunction = '.mahalDismo',
                   settingRules = function(x='sdmVariables',f='fitSettings') {
                     # A full set of indicators makes the covariance singular.
                     factors <- x@varInfo$categorical
                     if (length(factors)) {
                       warning('mahal.dismo omits categorical predictors: ',paste(names(factors),collapse=', '),call.=FALSE)
                       f$indicators <- unlist(lapply(names(factors),function(n)
                         paste0(n,'__',factors[[n]]$levels)),use.names=FALSE)
                     }
                     list(fitSettings=f)
                   },
                   tuneParams = NULL,
                   predictParams=list(object='model',x='sdmDataFrame'),
                   predictSettings=NULL,
                   predictFunction='.predictMahalDismo',
                   #------ metadata (optional):
                   title='Mahalanobis distance',
                   creator='Babak Naimi',
                   authors=c('Robert J. Hijmans'), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry('Article',title = "Testing the ability of climate envelope models to predict the effect of climate change on species distributions",
                                          author = as.person("R. J. Hijmans [aut], C.H. Graham [aut]"),
                                          year='2006',
                                          number='12',
                                          pages='2272-2281',
                                          journal = "Global change biology"
                                          
                   )
                   ),
                   description="Mahalanobis distance. The default dismo score can be negative. Use score='chisq' for bounded similarity to the presence centroid."
)
