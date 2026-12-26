# Author: Babak Naimi, naimi.b@gmail.com
# Date :  April 2018
# last update: Dec. 2026
# Version 1.5
# Licence GPL v3

#-------------
methodInfo <- list(name=c('mlp','MLP','nnet.mlp','nnetMLP','ann','ANN'),
                   packages='RSNNS',
                   modelTypes = c('pa','pb','n'),
                   fitParams = list(formula='standard.formula',data='sdmDataFrame'),
                   fitSettings = list(size=10,maxit=500),
                   fitFunction = function(formula,data,...) {
                     design <- .fitMatrix(formula,data)
                     x <- design$x
                     y <- .getData.sdmY(formula,data)
                     fit <- RSNNS::mlp(x=x,y=y,...)
                     attr(fit,'sdmScale') <- design$frame
                     fit
                   },
                   settingRules = NULL,
                   tuneParams = NULL,
                   predictParams=list(object='model',formula='standard.formula',newx='sdmDataFrame'),
                   predictSettings=NULL,
                   predictFunction=function(object,formula,newx) {
                     newx <- .predictMatrix(object,formula,newx)
                     predict(object,newx)[,1]
                   },
                   #------ metadata (optional):
                   title='multilayer perceptron (MLP) network',
                   creator='Babak Naimi',
                   authors=c("Christoph Bergmeir et al. (for the package RSNNS)"), # authors of the main method
                   email='naimi.b@gmail.com',
                   url='http://r-gis.net',
                   citation=list(bibentry(bibtype='Manual',title = "SNNS Stuttgart Neural Network Simulator User Manual",
                                          author = person("A. Zell, [aut]"),
                                          year='1998',
                                          organization="University of Stuttgart and WSI, University of Tübingen"
                   )
                   ),
                   description="MLP is a type of Neural Network, a fully connected feedforward networks, and probably the most common network architecture in use."
)
