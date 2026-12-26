# Author: Babak Naimi, naimi.b@gmail.com
# Date:  June 2018
# Date (last update):  Dec. 2026
# Version 1.10
# Licence GPL v3


.factorFreq <- function(x) {
  x <- factor(x)
  u <- levels(x)
  names(u) <- u
  unlist(lapply(u,function(i) length(which(x == i))))
}



# The same reference row and prediction grid are used for individual and ensemble curves.
.responseCurve <- function(m,id,si=100,includeTest=FALSE,.fun=base::mean,setting=NULL,species=NULL) {
  if (missing(.fun) || !is.function(.fun)) .fun <- base::mean
  ens <- is.character(id)
  mi <- m@run.info[m@run.info$success,]
  if (ens) {
    if (is.null(setting)) setting <- list(method='weighted')
    if (!is.null(setting$id)) {
      if (!is.numeric(setting$id)) stop('Use numeric model IDs in the ensemble setting.')
      if (anyDuplicated(setting$id)) stop('Duplicate model IDs in the ensemble setting.')
      mi <- mi[mi$modelID %in% setting$id,]
    }
  } else mi <- mi[mi$modelID %in% id,]
  if (!is.null(species)) {
    if (is.numeric(species)) species <- names(m@setting@distribution)[species]
    mi <- mi[mi$species %in% species,]
  }
  if (!nrow(mi)) stop('No successfully fitted model matches the selection.')
  sp <- unique(as.character(mi$species))
  if (length(sp) > 1) {
    warning('Multiple species selected. Only the first is used. Specify species to select one.')
    sp <- sp[1]
    mi <- mi[mi$species == sp,]
  }
  if (ens) {
    if (nrow(mi) < 2) stop('An ensemble response curve requires two or more fitted models.')
    # The fitted order can differ from the order supplied with the weights.
    if (!is.null(setting$id) && !is.null(setting$weight)) {
      setting$weight <- .alignEnsembleWeights(setting$weight,setting$id,mi$modelID)
    }
    setting$id <- mi$modelID
    .predict <- function(d) ensemble(m,newdata=d,setting=setting)
    nm <- 'Response'
  } else {
    .predict <- function(d) predict(m,newdata=d,id=mi$modelID)
    nm <- paste0(mi$method,'_ID-',mi$modelID)
  }

  # Only occurrence models have presence locations. Count 1 is an ordinary observation.
  train <- as.data.frame(m@data,grp='train',sp=sp)
  if (includeTest) dt <- as.data.frame(m@data,sp=sp)
  else dt <- train
  if (m@setting@distribution[[sp]] %in% c('binomial','bernoulli','bernouli')) {
    ref <- dt[which(dt[,sp]==1),,drop=FALSE]
  } else ref <- train
  if (!nrow(ref)) stop('No reference observations are available for the response curve.')

  offset <- .offsetName(m@setting@sdmFormula@formula)
  nf <- setdiff(m@setting@featureFrame@predictors,offset)
  nFact <- intersect(names(m@setting@featureFrame@categorical),nf)
  rc <- new('.responseCurve',multi=length(nm)>1,variables=nf)
  if (length(nFact)) rc@categorical <- nFact
  dm <- ref[1,c(nf,offset),drop=FALSE]
  for (n in setdiff(nf,nFact)) dm[[n]] <- .fun(ref[[n]],na.rm=TRUE)
  for (n in nFact) {
    u <- .factorFreq(ref[[n]])
    dm[[n]] <- ref[[n]][match(names(which.max(u)),ref[[n]])]
  }
  if (length(offset)) dm[[offset]] <- mean(train[[offset]],na.rm=TRUE)

  for (n in c(nFact,setdiff(nf,nFact))) {
    if (n %in% nFact) u <- unique(dt[[n]])
    else u <- seq(min(dt[[n]],na.rm=TRUE),max(dt[[n]],na.rm=TRUE),length.out=si)
    dv <- dm[rep(1,length(u)),,drop=FALSE]
    dv[[n]] <- u
    rownames(dv) <- NULL
    p <- .predict(dv)
    if (ncol(p) != length(nm)) stop('A response curve needs one prediction per selected model or one ensemble method.')
    dc <- data.frame(u,p)
    colnames(dc) <- c(n,nm)
    rc@response[[n]] <- dc
  }
  rc
}
#-----------

if (!isGeneric("getResponseCurve")) {
  setGeneric("getResponseCurve", function(x,id,...)
    standardGeneric("getResponseCurve"))
}


setMethod("getResponseCurve", signature(x='sdmModels'),
          function(x,id,size=100,includeTest=FALSE,fun='mean',setting,species=NULL,...,cache=TRUE,refresh=FALSE) {
            if (missing(fun)) fun <- base::mean
            else {
              if (is.character(fun)) {
                fun <- fun[1]
                if (fun == 'mean') fun <- base::mean
                else if (fun == 'median') fun <- stats::median
                else if (fun == 'max') fun <- max
                else if (fun == 'min') fun <- min
                else {
                  warning('fun should be one of c("mean","median","max","min") or a function (default="mean" is considered)!')
                  fun <- base::mean
                }
              } else if (!is.function(fun)) {
                warning('fun should be one of c("mean","median","max","min") or a function (default="mean" is considered)!')
                fun <- base::mean
              }
            }
            
            if (missing(size)) size <- 100
            if (missing(setting)) setting <- NULL
            
            if (missing(includeTest)) includeTest <- FALSE
            
            
            if (missing(id)) {
              id <- x@run.info[which(x@run.info$success),1]
              if (length(id) == 1) cat(paste0('The id argument is not specified; id = ',id,' is considered. \n'))
              else if (length(id) > 1) cat(paste0('The id argument is not specified; The modelIDs of ', length(id),' successfully fitted models are assigned to id...! \n'))
              else stop('It seems that no successfully fitted models do exist in the sdmModels object!')
            } 
            
            if (is.numeric(id)) {
              setting <- NULL
            } else if (is.character(id)) {
              if (!tolower(id[1]) %in% c('ens','ensemble','ensmble','ensmbl','en','ensembl','e')) stop('id should be either "ensemble" (character) or a numeric vector specifying model IDs!')
              id <- 'ensemble'
            } else stop('Supply numeric model IDs or "ensemble".')
            # Only known, deterministic summaries have reusable results.
            builtins <- list(base::mean,stats::median,base::max,base::min)
            f <- which(vapply(builtins,identical,logical(1),fun))
            ids <- if (is.numeric(id)) id else if (!is.null(setting$id)) setting$id else
              x@run.info$modelID[x@run.info$success]
            ids <- x@run.info$modelID[x@run.info$success & x@run.info$modelID %in% ids]
            key <- if (length(f) && is.null(setting$expr))
              list(type='response',id=as.numeric(ids),ensemble=is.character(id),species=species,
                   size=as.numeric(size),includeTest=includeTest,fun=f,
                   setting=if (is.character(id)) .diagnosticSetting(setting,ids))
            .diagnostic(x,key,.responseCurve(x,id=id,si=size,includeTest=includeTest,
                        .fun=fun,setting=setting,species=species),cache,refresh)
          }
)


if (!isGeneric("rcurve")) {
  setGeneric("rcurve", function(x,n,id,mean,fun,confidence,gg,...)
    standardGeneric("rcurve"))
}  


setMethod("rcurve", signature(x='sdmModels'),
          function(x,n,id,mean,fun,confidence,gg,size,includeTest,setting,species=NULL,...,cache=TRUE,refresh=FALSE) {
            
            if (missing(n)) n <- NULL
            if (missing(gg)) gg <- TRUE
            if (missing(mean)) mean <- TRUE
            if (missing(size)) size <- 100
            if (missing(includeTest)) includeTest <- FALSE
            if (missing(fun)) fun <- base::mean
            if (missing(setting)) setting <- NULL
            rc <- getResponseCurve(x,id=id,size=size,includeTest=includeTest,fun=fun,
                                   setting=setting,species=species,cache=cache,refresh=refresh)
            if (missing(confidence)) confidence <- rc@multi
            else if (confidence && !rc@multi) {
              confidence <- FALSE
              if (!missing(id) && is.numeric(id))
                warning('Intervals require more than one selected model.')
            }
            plot(rc,y=n,gg=gg,mean=mean,confidence=confidence,...)
          }
)



setMethod("rcurve", signature(x='.responseCurve'),
          function(x,n,id,mean=TRUE,fun,confidence=TRUE,gg=TRUE,...) {
            if (missing(fun)) fun <- NULL
            
            if (missing(gg)) gg <- TRUE
            
            if (missing(mean)) mean <- TRUE
            
            if (missing(confidence)) confidence <- TRUE
            
            if (missing(n)) n <- NULL
            
            plot(x,y=n,gg=gg,mean=mean,confidence=confidence,...)
          }
)
