# Author: Babak Naimi, naimi.b@gmail.com
# Date :  March 2016
# Last Update :  Dec. 2026
# Version 1.6
# Licence GPL v3

#-------------
if (!isGeneric('coords')) {
  setGeneric('coords', function(obj,...)
    standardGeneric('coords'))
}

setMethod('coords', signature(obj='sdmdata'),
          function(obj,...) {
            if (!is.null(obj@info) && !is.null(obj@info@coords)) obj@info@coords[,2:3,drop=FALSE]
          }
)

setMethod('coords', signature(obj='sdmModels'),
          function(obj,...) {
            if (!is.null(obj@data@info) && !is.null(obj@data@info@coords)) obj@data@info@coords[,2:3,drop=FALSE]
          }
)


if (!isGeneric("coords<-")) {
  setGeneric("coords<-", function(object,value)
    standardGeneric("coords<-"))
}


setReplaceMethod('coords', signature(object='sdmdata'),
                 function(object,value) {
                   if (inherits(value,c('matrix','data.frame'))) {
                     id <- object@features$rID
                     if (nrow(value) != length(id)) stop('number of rows in the provided coordinates is not the same as the number of records in the sdmdata object!')
                     if (ncol(value) == 2) {
                       if (is.null(colnames(value))) colnames(value) <- c('x','y')
                       else colnames(value) <- tolower(colnames(value))
                       value <- data.frame(rID=id,value)
                     } else if (ncol(value) == 3 && 'rID' %in% colnames(value)) {
                       value <- as.data.frame(value)
                       w <- match(id,value$rID)
                       if (anyNA(w) || anyDuplicated(value$rID)) stop('Coordinate record IDs must match the sdmdata record IDs exactly once.')
                       value <- value[w,c('rID',setdiff(names(value),'rID')),drop=FALSE]
                     } else stop('The coordinates should have two columns (x and y), optionally with a record ID (rID).')
                     if (all(c('x','y') %in% names(value))) value <- value[,c('rID','x','y')]
                     else if (all(c('lon','lat') %in% names(value))) value <- value[,c('rID','lon','lat')]
                     if (is.null(object@info)) object@info <- new('.info')
                     object@info@coords <- as.matrix(value)
                   } else if (inherits(value,'character')) {
                     if (length(value) != 2) stop('value should provide either the coordinate matrix or to change the names of coordinate columns in sdmdata (character with the length of 2)!')
                     if (!is.null(object@info) && !is.null(object@info@coords)) {
                       colnames(object@info@coords)[2:3] <- value
                       .eval('cat("\nNames of coordinates in the sdmdata is changed...")',environment())
                     } else stop('There is no coordinates in the sdmdata!')
                   }
                   
                   object
                 }
)