# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.5
# Licence GPL v3
#--------

.getFeatureRecords <- function(d,ind=NULL,n=NULL) {
  if (is.null(ind)) ind <- .getIndex(d)
  if (is.null(n)) n <- d@features.name
  else {
    if (!all(n %in% d@features.name)) stop('some feature names do not exist!')
  }
  n <- c('rID',n)
  #------
  w <- match(ind,d@features$rID)
  d@features[w,n,drop=FALSE]
}



.getSpeciesRecords <- function(d,ind=NULL,sp=NULL,grp=NULL,time=NULL) {
  if (is.null(ind)) ind <- .getIndex(d,sp=sp,groups = grp,time = time)
  else {
    ind <- ind[ind %in% .getIndex(d,sp=sp,groups = grp,time = time)]
  }
  if (is.null(sp)) sp <- d@species.names
  else {
    if (!all(sp %in% d@species.names)) stop('the species name(s) does not exist')
  }
  o <- data.frame(rID=ind)
  for (s in sp) {
    if (!is.null(d@species[[s]]@abundance)) {
      w <- match(ind,d@species[[s]]@abundance$rID)
      o[,s] <- d@species[[s]]@abundance$abundance[w]
    } else if (!is.null(.getNumericalRecords(d@species[[s]]))) {
      w <- match(ind,d@species[[s]]@numerical$rID)
      o[,s] <- d@species[[s]]@numerical$value[w]
    } else if (!is.null(d@species[[s]]@Multinomial)) {
      w <- match(ind,d@species[[s]]@Multinomial$rID)
      o[,s] <- d@species[[s]]@Multinomial$name[w]
    } else {
      o[,s] <- rep(NA_real_,length(ind))
      if (!is.null(d@species[[s]]@presence)) {
        w <- which(ind %in% d@species[[s]]@presence)
        if (length(w) > 0) o[w,s] <- 1
      }
      
      if (!is.null(d@species[[s]]@absence)) {
        w <- which(ind %in% d@species[[s]]@absence)
        if (length(w) > 0) o[w,s] <- 0
      }
      
      if (!is.null(d@species[[s]]@background)) {
        w <- which(ind %in% d@species[[s]]@background)
        if (length(w) > 0) o[w,s] <- 0
      }
    }
  }
  o
}
#------
.getSdmDataFrame <- function(d,ind=NULL,sp=NULL,grp=NULL,time=NULL,preds=NULL) {
  o1 <- .getSpeciesRecords(d,ind,sp,grp,time)
  o2 <- .getFeatureRecords(d,o1$rID,preds)[,-1,drop=FALSE]
  cbind(o1,o2)
}
#--------
.getData.sdmMatrix <- function(formula,data,normalize=FALSE,frame=NULL,scale=FALSE) {
  if (normalize) {
    sp <- as.character(formula[[2]])
    if (sp %in% colnames(data)) data <- .normalize(data,except=sp,frame=frame,scale=scale)
    else data <- .normalize(data,frame=frame,scale=scale)
  }
  if (length(formula) == 3) formula <- as.formula(paste('~',deparse(formula[[3]])))
  model.matrix(formula,data)[,-1,drop=FALSE]
}

# Standardize the expanded design, including indicator columns, once per fit.
.fitMatrix <- function(formula,data,scale=FALSE) {
  x <- .getData.sdmMatrix(formula,data)
  if (scale) {
    center <- apply(x,2,min)
    divisor <- apply(x,2,max) - center
  } else {
    center <- colMeans(x)
    divisor <- apply(x,2,sd)
  }
  divisor[!is.finite(divisor) | divisor == 0] <- 1
  frame <- list(center=center,divisor=divisor)
  list(x=.scaleMatrix(x,frame),frame=frame)
}

.scaleMatrix <- function(x,frame) {
  x <- x[,names(frame$center),drop=FALSE]
  sweep(sweep(x,2,frame$center,'-'),2,frame$divisor,'/')
}

.predictMatrix <- function(object,formula,data,frame=NULL,scale=FALSE) {
  saved <- attr(object,'sdmScale',exact=TRUE)
  # Older fitted objects did not retain the scale of expanded features.
  if (is.null(saved)) return(.getData.sdmMatrix(formula,data,normalize=TRUE,frame=frame,scale=scale))
  .scaleMatrix(.getData.sdmMatrix(formula,data),saved)
}

# GAM smooths and polynomial terms apply only to continuous predictors.
# Give an expanded factor one reference level and keep its remaining indicators linear.
.smoothFormula <- function(v,data,method,...) {
  n <- setdiff(names(data),v@response)
  nFact <- NULL
  for (f in names(v@varInfo$categorical)) {
    vars <- intersect(paste0(f,'__',v@varInfo$categorical[[f]]$levels),n)
    n <- setdiff(n,vars)
    if (length(vars)) {
      vars <- vars[colSums(data[,vars,drop=FALSE]) > 0]
      if (length(vars)>1) nFact <- c(nFact,vars[-1])
    }
  }
  if (!length(n)) {
    if (!length(nFact)) stop('No varying categorical predictors available for fitting.')
    return(.getFormula(c(v@response,nFact),env=parent.frame()))
  }
  method(n=c(v@response,n),nFact=nFact,...,env=parent.frame())
}
#--------
.getData.sdmY <- function(formula,data) {
  data[,as.character(formula[[2]])]
}
#-------
#, row.names = NULL, optional = FALSE
setMethod('as.data.frame', signature(x='sdmdata'), 
          function(x, ...) {
            .getSdmDataFrame(x,...)
          }
)
#-------
setAs('sdmdata', 'data.frame',
      function(from) {
        as.data.frame(from)
      }
)

#-------
setAs('sdmdata', 'SpatialPointsDataFrame',
      function(from) {
        if (!is.null(from@info) && !is.null(from@info@coords)) {
          SpatialPointsDataFrame(coords=coords(from),data=as.data.frame(from),
                                 proj4string = if (is.null(from@info@crs)) CRS(as.character(NA)) else from@info@crs)
        }
      }
)
#-------
#-------
setAs('sdmdata', 'SpatVector',
      function(from) {
        if (!is.null(from@info) && !is.null(from@info@coords)) {
          .df <- as.data.frame(from)
          .xy <- from@info@coords
          .df <- merge(.df,.xy,by="rID")
          if (is.null(from@info@crs) || !is.character(from@info@crs) || from@info@crs == "") .crs <- ""
          else .crs <- from@info@crs
          vect(.df,geom=colnames(.xy)[-1],crs=.crs)
        } else stop('the sdmdata object has no spatial coordinates records...!')
      }
)
#----
