# Author: Babak Naimi, naimi.b@gmail.com
# Date :  July 2016
# Date (last update):  Dec. 2026
# Version 3.12
# Licence GPL v3
#----------------------


# for internal use in .workLoad
# # pv is pred.par
# vn: names of main predictor variables (without transformation)
# frame: featureGenerator Function
._varImp <- function(pv,pred,sp,nsim=5,.df,vn,frame,distribution='binomial') {
  .predict <- function(d) {
    pv[[2]] <- frame(d)
    pred(pv)
  }
  .permutationImportance(.df,vn,.df[,sp],.predict,nsim,distribution)
}
#------
# Use the fitted response family even when numeric observations include 0 and 1.
.permutationImportance <- function(.df,vn,obs,.predict,nsim,distribution) {
  binary <- distribution %in% c('binomial','bernoulli','bernouli')
  d1 <- .predict(.df)
  vi <- rep(NA_real_,nsim)
  varImp1 <- rep(NA_real_,length(vn))
  names(varImp1) <- vn
  if (binary) {
    vj <- vi
    varImp2 <- varImp1
    a1 <- .auc(obs,d1)
  }
  .df2 <- .df
  for (v in vn) {
    for (i in 1:nsim) {
      .df2[,v] <- .df[sample(nrow(.df)),v]
      d2 <- .predict(.df2)
      if (length(d1) != nrow(.df) || length(d2) != length(d1)) stop('One prediction per row is required.')
      ok <- is.finite(d1) & is.finite(d2)
      cr <- NA_real_
      if (sum(ok) > 1 && sd(d1[ok]) > 0 && sd(d2[ok]) > 0) cr <- cor(d1[ok],d2[ok])
      if (!is.na(cr) && cr < 0) cr <- 0
      vi[i] <- 1 - cr
      if (binary) {
        a2 <- .auc(obs,d2)
        a2 <- (a1-a2)*2
        if (!is.na(a2)) a2 <- min(1,max(0,a2))
        vj[i] <- a2
      }
    }
    if (any(is.finite(vi))) varImp1[v] <- round(mean(vi,na.rm=TRUE),4)
    if (binary && any(is.finite(vj))) varImp2[v] <- round(mean(vj,na.rm=TRUE),4)
    .df2 <- .df
  }
  out <- data.frame(variables=vn,corTest=varImp1)
  if (binary) out$AUCtest <- varImp2
  vi <- new('.varImportance',variables=vn,varImportance=out)
  attr(vi,'n.records') <- nrow(.df)
  attr(vi,'nsim') <- nsim
  vi
}
#------

# This is for calculation of varImp based on ensemble approach!
.varImpEns <- function(m,sp=NULL,nsim=5,setting,wtest=NULL,...) {
  vn <- m@setting@featureFrame@predictors
  if (is.null(sp)) sp <- m@setting@featureFrame@responses[1]
  distribution <- m@setting@distribution[[sp]]
  offset <- .offsetName(m@setting@sdmFormula@formula)
  vn <- setdiff(vn,offset)
  binary <- distribution %in% c('binomial','bernoulli','bernouli')
  if (missing(setting) || is.null(setting)) setting <- list(method='weighted')
  if (is.null(setting$stat)) setting$stat <- if (binary) 'AUC' else 'RMSE'
  if (!binary && tolower(setting$stat[1]) == 'auc') stop('AUC weights require a binomial response.')

  # Resolve expression filters before deciding whether a test fold is shared.
  selected <- .ensSetting(m,NULL,setting)
  if (length(selected$method)!=1L) stop('Select a single ensemble method for importance.')
  setting$id <- selected$id
  setting$weight <- selected$weight
  setting$expr <- NULL
  if (!is.null(wtest) && wtest!='pooled') dd <- .ensembleFrame(m,sp,setting$id,wtest)
  else dd <- as.data.frame(m@data,sp=sp,...)
  obs <- dd[,sp]
  dd <- dd[,c(vn,offset),drop=FALSE]
  .old <- options(warn=-1)
  on.exit(options(.old),add=TRUE)
  .predict <- function(d) {
    z <- ensemble(m,d,setting=setting)
    if (ncol(z)!=1L) stop('Select a single ensemble prediction for importance.')
    z[,1]
  }
  vi <- .permutationImportance(dd,vn,obs,.predict,nsim,distribution)
  attr(vi,'partition') <- if (is.null(wtest)) 'pooled' else wtest
  vi
}
#------
# Reuse the fitted model and its transformations for an explicit partition.
.partitionImp <- function(x,i,sp,mo,model,run,label) {
  split <- length(x@replicates[[sp]]) > 0L
  if (label=='pooled') df <- as.data.frame(x@data,sp=sp)
  else {
    df <- .ensembleFrame(x,sp,i,label)
    if (label=='training' && split) {
      rows <- getReplication(x,id=i,index=TRUE,test=FALSE)
      df <- df[rows,,drop=FALSE]
    }
  }
  if (!nrow(df)) stop('No records available for ',label,'.')
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  .loadLib(.methodPackages(mo))
  # Legacy numeric GLMs may use a vector indexed by original training row.
  # Align the offset with the same indices as the requested observations.
  raw <- NULL
  if (isTRUE(attr(model,'trainingOffset',exact=TRUE))) {
    opts <- x@setting@modelSettings[[mo]]
    j <- which(tolower(names(opts)) %in% c('fitsettings','fitsetting','fitset'))
    if (length(j)==1L) opts <- opts[[j]]
    raw <- opts[['offset']]
    if (label=='test.dep') rows <- getReplication(x,id=i,index=TRUE,test=TRUE)
    if (split && label %in% c('training','test.dep')) raw <- raw[rows]
    if (label=='test.indep' || length(raw)!=nrow(df) || any(!is.finite(raw)))
      stop('The training offset vector is unavailable for these records.')
  }
  w <- .generateWLP(x,df,w=i,parallelSetting=new('.parallelSetting'),trainingRows=!is.null(raw))
  ff <- attr(model,'featureFrame',exact=TRUE)
  localFrame <- !is.null(ff)
  if (!localFrame) ff <- x@setting@featureFrame
  d <- ff@featureGenerator(df)
  p <- w$getPredictArgs(sp,mo,d,model)
  if (localFrame) p <- .frameArgs(p,ff,c(sp,names(d)))
  p[[1]] <- .modelObject(model)
  if (identical(p[['type']],'link') && mo %in% c('glm','glmpoly','gam','glmnet','brt','mars'))
    p$type <- 'response'
  vn <- setdiff(ff@predictors,.offsetName(x@setting@sdmFormula@formula))
  nsim <- if (split && 'test' %in% .getGroupNames(x@data,levels=TRUE)) 5 else 10
  seed <- x@setting@seed
  if (is.numeric(seed) && length(seed)) {
    old <- get0('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
    on.exit(if (is.null(old)) rm(list='.Random.seed',envir=.GlobalEnv)
            else assign('.Random.seed',old,envir=.GlobalEnv),add=TRUE)
    .modelSeed(seed[1],sp,mo,if (split) run else 0L,label)
  }
  frame <- ff@featureGenerator
  if (!is.null(raw)) frame <- function(x) {
    z <- ff@featureGenerator(x)
    z$.sdmOffset <- raw
    z
  }
  vi <- ._varImp(p,pred=w$funs[[mo]],sp=sp,nsim=nsim,.df=df,vn=vn,
                 frame=frame,distribution=x@setting@distribution[[sp]])
  attr(vi,'partition') <- label
  vi
}
#--------
.getVarImpObject <- function(x,id,wtest=NULL) {
  .checkRangerScores(x,id)
  mi <- x@run.info
  id <- unique(id)
  .getOne <- function(i) {
    j <- match(i,mi$modelID)
    sp <- as.character(mi$species[j])
    mo <- as.character(mi$method[j])
    model <- x@models[[sp]][[mo]][[as.character(i)]]
    scores <- model@varImportance
    if (!length(scores)) return(NULL)
    numericResponse <- x@setting@distribution[[sp]] %in% c('gaussian','poisson')
    label <- wtest
    if (is.null(label)) {
      if ('pooled' %in% names(scores)) label <- 'pooled'
      else label <- intersect(c('test.indep','test.dep','training'),names(scores))[1]
    }
    vi <- scores[[label]]
    # With one training group and no split the two sets of rows coincide.
    if (!is.null(wtest) && label %in% c('training','pooled') && !length(x@replicates[[sp]]) &&
        !'test' %in% .getGroupNames(x@data,levels=TRUE)) {
      if (is.null(vi)) vi <- if (label=='training') scores$pooled else scores$training
      if (!is.null(vi)) {
        attr(vi,'partition') <- label
        if (numericResponse) vi@varImportance$AUCtest <- NULL
        return(vi)
      }
    }
    # Earlier binomial fits copied pooled scores under evaluation labels.
    # Preserve the saved value by default, never trust those labels on request.
    if (!is.null(wtest) && (is.null(vi) || (!numericResponse && label!='pooled')))
      return(.partitionImp(x,i,sp,mo,model,mi$replicationID[j],label))
    if (is.null(vi)) return(NULL)
    if (is.null(attr(vi,'partition'))) attr(vi,'partition') <- if (numericResponse) label else 'legacy'
    if (numericResponse) vi@varImportance$AUCtest <- NULL
    vi
  }
  if (length(id) == 1) {
    return(.getOne(id))
  } else {
    o <- list()
    for (i in id) o[[as.character(i)]] <- .getOne(i)
    if (!length(o)) return(NULL)

    variables <- as.character(o[[1]]@varImportance$variables)
    if (!all(vapply(o,function(x) !anyDuplicated(x@varImportance$variables) &&
                    setequal(x@varImportance$variables,variables),logical(1))))
      stop('All selected models must have the same predictor names.')

    # Align predictors by name. Each interval uses only models with a finite score.
    .summary <- function(metric) {
      v <- matrix(NA_real_,nrow=length(o),ncol=length(variables))
      for (i in seq_along(o)) {
        z <- o[[i]]@varImportance
        v[i,] <- z[[metric]][match(variables,z$variables)]
      }
      v[!is.finite(v)] <- NA_real_
      n <- colSums(!is.na(v))
      avg <- colMeans(v,na.rm=TRUE)
      avg[n == 0] <- NA_real_
      # Descriptive spread across fitted models, including correlated resamples.
      bounds <- apply(v,2,function(z) {
        z <- z[is.finite(z)]
        if (length(z)<2L) return(c(NA_real_,NA_real_))
        stats::quantile(z,c(.025,.975),names=FALSE,type=7)
      })
      out <- data.frame(variables=variables,value=avg,lower=bounds[1,],upper=bounds[2,],n=n)
      names(out)[2] <- metric
      rownames(out) <- variables
      out
    }
    out <- list(corTest=.summary('corTest'))
    if (all(vapply(o,function(x) 'AUCtest' %in% names(x@varImportance),logical(1))))
      out$AUCtest <- .summary('AUCtest')
    o <- new('.varImportanceList',variables=variables,varImportanceList=o,
             varImportanceMean=out)
    attr(o,'interval') <- '2.5% and 97.5% quantiles across models'
    attr(o,'partition') <- unique(vapply(o@varImportanceList,attr,character(1),'partition'))
    return(o)
  }
}


#--------
if (!isGeneric("getVarImp")) {
  setGeneric("getVarImp", function(x,id, wtest, setting, ...)
    standardGeneric("getVarImp"))
}  

setMethod('getVarImp', signature(x='sdmModels'),
          function(x, id, wtest,setting=NULL,...,cache=TRUE,refresh=FALSE) {
            if (missing(setting)) setting <- NULL
            if (missing(wtest)) wtest <- NULL
            if (!is.null(wtest)) {
              if (!is.character(wtest) || length(wtest)!=1L || is.na(wtest))
                stop('Specify one partition for wtest.')
              if (tolower(wtest)=='test') wtest <- 'test.indep'
              wtest <- match.arg(tolower(wtest),c('pooled','training','test.dep','test.indep'))
            }
            
            mi <- x@run.info[x@run.info$success,]
            
            if (nrow(mi) == 0) stop('No successfully fitted models exist in the sdmModels object!')
            
            if (missing(id) || is.null(id)) {
              id <- getModelId(x, success = TRUE, ...)
              if (length(id) == 0) stop('No successfully fitted models is selected!')
              else if (length(id) > 1 && length(id) == nrow(mi)) cat('\nThe variable importance for all the models are combined (averaged)... \n')
              else cat(paste0('\nThe values of relative variable importance are generated from ', length(id),' models... \n'))
              
              
              .getVarImpObject(x,id,wtest)
              
            } else {
              if (is.character(id)) {
                if (!tolower(id[1]) %in% c('ens','ensemble','ensmble','ensmbl','en','ensembl','e')) stop('id should be either "ensemble" (character) or a numeric vector specifying model IDs!')
                
                id <- getModelId(x, success = TRUE, ...)
                
                if (length(id) == 0) stop('No successfully fitted models is selected!')
                
                if (!is.null(setting$id)) {
                  if (!is.numeric(setting$id)) stop('Use numeric model IDs in the ensemble setting.')
                  if (anyDuplicated(setting$id)) stop('Duplicate model IDs in the ensemble setting.')
                  id <- intersect(setting$id,id)
                  if (!length(id)) stop('No successfully fitted models are selected by setting$id.')
                }
                sp <- as.character(unique(mi$species[mi$modelID %in% id]))
                
                if (length(sp) > 1) {
                  sp <- sp[1]
                  warning('More than one species are avaialble in the sdmModels object; the first species is considered (or use species="speciesName" in the function to select the certain species)...!')
                }
                
                id <- id[id %in% mi$modelID[mi$species == sp]]
                # Keep manual weights paired with their original IDs after selection.
                if (!is.null(setting$id) && !is.null(setting$weight) && length(id)<length(setting$id)) {
                  if (length(setting$weight)!=length(setting$id)) stop('Provide one weight per selected model ID.')
                  if (is.null(names(setting$weight))) setting$weight <- setting$weight[match(id,setting$id)]
                  else setting$weight <- setting$weight[as.character(id)]
                }
                setting$id <- id
                key <- if (is.null(setting$expr))
                  list(type='importance',id=as.numeric(id),species=sp,
                       setting=.diagnosticSetting(setting,id),wtest=wtest,nsim=5)
                .diagnostic(x,key,.varImpEns(x,sp=sp,nsim=5,setting=setting,wtest=wtest),cache,refresh)
              } else {
                if (!any(id %in% mi$modelID)) stop('No successfully fitted models corresspond to the specified modelIDs (id)!')
                
                if (!all(id %in% mi$modelID)) {
                  id <- id[id %in% mi$modelID]
                  if (length(id) == 1) cat(paste0('Only the id  = ',id,' does exist in the list of successfully fitted models. \n'))
                  else if (length(id) > 1) cat(paste0('Some of the specified modelIDs (id) are not available; ', length(id),' models are considered...! \n'))
                }
                
                mi <- mi[mi$modelID %in% id,]
                
                if (length(unique(mi$species)) > 1) {
                  warning('Consider that the specified modelIDs in id are related to several species!')
                }
                
                if (length(unique(mi$method)) > 1) {
                  warning('Consider that the specified modelIDs in id are related to several methods!')
                }
                .getVarImpObject(x,id,wtest)
                
              }
              
            }
            #--------------
            
            
          }
)



# setMethod('getVarImp', signature(x='sdmModels'),
#           function(x, id, wtest,...) {
#             if (missing(id)) id <- NULL
#             if (missing(wtest)) wtest <- NULL
#             
#             if (!is.null(id) & length(id) == 1) {
#               .getVarImpObject(x,id,wtest)
#             } else {
#               stop('This version only support extracting the variable importance for 1 model each time!')
#             }
#             
#           }
# )




