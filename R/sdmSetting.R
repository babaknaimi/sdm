# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.12
# Licence GPL v3
#--------


.settingFeatures <- function(s,data,formula=NULL,sobj=NULL) {
  # Independent test records must not set scales, factor levels or PCA loadings.
  train <- droplevels(as.data.frame(data,grp='train')[,-1,drop=FALSE])
  #---------
  if (inherits(formula,'sdmFormula')) s@sdmFormula <- formula
  else if (inherits(formula,'formula')) {
    s@sdmFormula <- .exFormula(formula,train,species=names(data@species))
    if (is.null(s@sdmFormula@data.terms) ) {
      if (!is.null(data@sdmFormula@data.terms)) {
        .tmp <- sapply(data@sdmFormula@data.terms,class)
        if (any(c(".scaleSetting",".pcaSetting") %in% .tmp)) {
          s@sdmFormula@data.terms <- data@sdmFormula@data.terms[.tmp %in% c(".scaleSetting",".pcaSetting")]
        }
      }
    } else {
      if (!is.null(data@sdmFormula@data.terms)) {
        .tmp <- sapply(data@sdmFormula@data.terms,class)
        if (any(c(".scaleSetting",".pcaSetting") %in% .tmp)) {
          .tmp2 <- sapply(s@sdmFormula@data.terms,class)
          w <- c(".scaleSetting",".pcaSetting")[c(".scaleSetting",".pcaSetting") %in% .tmp]
          if (any(!w %in% .tmp2)) {
            w <- w[!w %in% .tmp2]
            s@sdmFormula@data.terms <- c(s@sdmFormula@data.terms,data@sdmFormula@data.terms[.tmp %in% w])
          }
        }
      }
    }
  } else if (!is.null(sobj) && all(sobj@sdmFormula@vars@names %in% c(data@features.name,data@species.names))) {
    s@sdmFormula <- sobj@sdmFormula
  } else s@sdmFormula <- data@sdmFormula

  # A stored sdmFormula may have been created on a different set of rows.
  if (!inherits(formula,'formula')) {
    nf <- s@sdmFormula@vars@numeric$names
    nFact <- names(s@sdmFormula@vars@categorical)
    if (length(nf)) s@sdmFormula@vars@numeric <- .getDataParams(train,nf=nf)
    if (length(nFact)) s@sdmFormula@vars@categorical <- .getDataParams(train,nFact=nFact)
  }
  s@featureFrame <- .getFeatureFrame(s@sdmFormula,data = train)
  s
}
#---------
.replicateCount <- function(n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n > .Machine$integer.max || n != floor(n))
    stop('n should be a positive whole number')
  n
}
#---------
.replicationSetting <- function(s,data,replication=NULL,cv.folds=NULL) {
  if (!is.null(replication)) {
    nx <- .replicate.methodFix(replication)
    if (anyNA(nx)) warning(paste(paste(replication[is.na(nx)],collapse=', '),'methods in replication are not found [They are ignored!]'))
    s@replicate <- nx[!is.na(nx)]
    if (!'cross_validation' %in% s@replicate) s@cv.folds <- NULL
  } else if (is.null(s@replicate) && !is.null(s@test.percentage)) s@replicate <- 'subsampling'
  if ('subsampling' %in% s@replicate && is.null(s@test.percentage)) s@test.percentage <- 30

  if (is.null(cv.folds)) cv.folds <- s@cv.folds
  if (is.null(cv.folds)) {
    if ('cross_validation' %in% s@replicate) s@cv.folds <- 5
    return(s)
  }
  if (!is.numeric(cv.folds) || !is.null(dim(cv.folds)) || !length(cv.folds) ||
      any(!is.finite(cv.folds)) || any(cv.folds != floor(cv.folds)) ||
      any(abs(cv.folds) > .Machine$integer.max))
    stop('cv.folds must be a fold count or a vector of integer fold labels.')
  if (length(cv.folds)==1L) {
    if (cv.folds < 2) stop('cv.folds must specify at least two folds.')
  } else {
    # Bind labels to the retained training records before selecting species.
    id <- as.character(.getIndex(data,groups='train'))
    if (length(cv.folds)!=length(id))
      stop("Supply one cv.folds label per row of as.data.frame(data, grp='train').")
    if (!is.null(names(cv.folds))) {
      if (anyDuplicated(names(cv.folds)) || !setequal(names(cv.folds),id))
        stop('Names of cv.folds must match the training rID values exactly once.')
      cv.folds <- cv.folds[id]
    } else names(cv.folds) <- id
    if (length(unique(cv.folds)) < 2L) stop('cv.folds must contain at least two distinct labels.')
  }
  s@cv.folds <- cv.folds
  if (!'cross_validation' %in% s@replicate) s@replicate <- c('cross_validation',s@replicate)
  s
}
#---------

# Use the same parallel settings for a new fit, a saved setting and prediction.
.parallelOptions <- function(x=NULL,ncore=NULL,previous=NULL,prediction=FALSE) {
  if (inherits(x,'.parallelSetting')) return(x)
  if (is.null(x) && is.null(ncore) && !is.null(previous)) return(previous)
  p <- new('.parallelSetting',method='parallel',strategy='auto',fork=!.is.windows() && Sys.info()[['sysname']]!='Darwin' && !.forkConflict())
  if (!is.null(x)) {
    if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x))))))
      stop('Provide parallelSetting as a named list.')
    names(x) <- .pmatch(names(x),c('ncore','method','cluster','hosts','fork','strategy','type','doParallel',
                                     'schedule','strict','report','cache'))
    if (anyNA(names(x)) || anyDuplicated(names(x))) stop('Unknown or repeated parallel setting.')
  }
  opt <- .workerOptions(p)
  for (flag in c('report','strict')) if (!is.null(x[[flag]])) {
    v <- x[[flag]]
    if (!is.logical(v) || length(v)!=1L || is.na(v)) stop(flag,' must be TRUE or FALSE.')
    opt[[flag]] <- v
  }
  if (!is.null(x$schedule)) {
    if (prediction) stop('schedule applies only to fitting.')
    opt$schedule <- match.arg(tolower(x$schedule),c('auto','dynamic','static'))
  }
  if (!is.null(x$cache)) {
    if (!prediction) stop('cache applies only to prediction.')
    if (!.mValid(x$cache) || !is.finite(x$cache)) stop('cache must be a nonnegative number of MiB.')
    opt$cache <- x$cache
  }
  if (!is.null(x)) attr(p,'execution') <- opt
  if (!is.null(x$method)) {
    p@method <- match.arg(tolower(x$method),c('parallel','foreach','future'))
  }
  if (!is.null(x$strategy)) {
    strategies <- if (prediction) c('data','model','auto') else c('species','method','replicate','simple','auto')
    p@strategy <- match.arg(tolower(x$strategy),strategies)
  }
  if (!is.null(x$fork)) {
    if (!is.logical(x$fork) || length(x$fork)!=1L || is.na(x$fork)) stop('fork must be TRUE or FALSE.')
    if (x$fork && .is.windows()) warning('Fork workers are unavailable on Windows. Using PSOCK workers.')
    p@fork <- x$fork && !.is.windows()
  }
  if (!is.null(x$type)) p@type <- x$type
  if (!is.null(x$doParallel)) {
    warning('Register a foreach backend before calling sdm or predict. The doParallel expression is ignored.')
  }
  if (!is.null(x$ncore)) ncore <- x$ncore
  if (!is.null(x$cluster) || !is.null(x$hosts)) {
    if (!is.null(x$cluster)) {
      if (!inherits(x$cluster,'cluster') || !length(x$cluster)) stop('Provide a parallel cluster.')
      if (!is.null(x$hosts)) stop('Specify either cluster or hosts.')
      p@cl <- x$cluster
      size <- length(p@cl)
    } else {
      if (!is.character(x$hosts) || !length(x$hosts) || anyNA(x$hosts) || any(!nzchar(x$hosts)))
        stop('Provide one host name per worker.')
      p@hosts <- x$hosts
      size <- length(p@hosts)
    }
    if (!is.null(ncore) && !isTRUE(ncore==size)) warning('Using the worker count from cluster or hosts.')
    ncore <- size
    p@fork <- FALSE
  }
  if (is.null(ncore)) {
    if (!is.null(previous) && length(previous@ncore)) ncore <- previous@ncore
    else if (is.null(x)) ncore <- 1
    else ncore <- max(1,floor(parallel::detectCores()/2),na.rm=TRUE)
  }
  if (!is.numeric(ncore) || length(ncore)!=1L || !is.finite(ncore) ||
      ncore < 1 || ncore > .Machine$integer.max || ncore!=floor(ncore))
    stop('ncore must be a positive whole number.')
  p@ncore <- ncore
  p
}
#---------
.fitSeed <- function(seed) {
  if (isTRUE(seed)) return(sample.int(100000L,1L))
  if (is.null(seed) || identical(seed,FALSE)) return(NULL)
  if (!is.numeric(seed) || length(seed)!=1L || !is.finite(seed) || abs(seed) > .Machine$integer.max)
    stop('Use a single finite numeric seed in the integer range, TRUE or FALSE.')
  seed
}
#---------

if (!isGeneric("sdmSetting")) {
  setGeneric("sdmSetting", function(formula,data,methods,interaction.depth=1,n=1,replication=NULL,
                                    cv.folds=NULL,test.percent=NULL,bg=NULL,bg.n=NULL,var.importance=NULL,response.curve=TRUE,
                                    var.selection=FALSE,modelSettings=NULL,seed=NULL,parallelSetting=NULL,distribution=NULL,...)
    standardGeneric("sdmSetting"))
}

setMethod('sdmSetting', signature(formula='ANY','sdmdata','character'), 
          function(formula,data,methods,interaction.depth=1,n=1,replication=NULL,
                   cv.folds=NULL,test.percent=NULL,bg=NULL,bg.n=NULL,var.importance=NULL,response.curve=TRUE,
                   var.selection=FALSE,modelSettings=NULL,seed=NULL,parallelSetting=NULL,distribution=NULL,...) {
            
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            
            dot <- list(...)
            sobj <- NULL
            if (length(dot) > 0) {
              ndot <- names(dot)
              if ('' %in% ndot) {
                for (i in seq_along(which(ndot == ''))) {
                  if (inherits(dot[[i]],'.sdmCorSetting')) {
                    sobj <- dot[[i]]
                    break
                  }
                }
                dot <- dot[-which(ndot == '')]
                ndot <- names(dot)
              }
              
              if ('setting' %in% names(dot) && inherits(dot[['setting']],'.sdmCorSetting')) {
                sobj <- dot[['setting']]
                dot <- dot[-which(ndot == 'setting')]
                ndot <- names(dot)
              }
            }
            #--------
            
            m <- .selectMethods(methods)
            #---------
            s <- new('.sdmCorSetting',methods=m)
            if (missing(formula)) formula <- NULL
            if (inherits(formula,'.sdmCorSetting')) sobj <- formula
            s <- .settingFeatures(s,data,formula,sobj)
            #---------
            if (!is.null(sobj)) s@distribution <- sobj@distribution
            s <- .setDistribution(data,s,distribution)
            #---------
            if (!is.null(test.percent)) s@test.percentage <- test.percent
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@test.percentage)) s@test.percentage <- sobj@test.percentage
              }
            }
            #---------
            s@parallelSetting <- .parallelOptions(parallelSetting,dot[['ncore']],
                                                 if (!is.null(sobj)) sobj@parallelSetting)
            #---------
            if (!is.null(sobj)) {
              s@replicate <- sobj@replicate
              s@cv.folds <- sobj@cv.folds
            }
            s <- .replicationSetting(s,data,replication,cv.folds)
            if (missing(n) && !is.null(sobj) && !is.null(sobj@n.replicates)) n <- sobj@n.replicates
            s@n.replicates <- .replicateCount(n)
            #---------
            if (!is.null(bg)) s@pseudo.absence.methods <- bg
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@pseudo.absence.methods)) s@pseudo.absence.methods <- sobj@pseudo.absence.methods
              }
            }
            if (!is.null(bg.n)) s@n.pseudo.absence <- bg.n
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@n.pseudo.absence)) s@n.pseudo.absence <- sobj@n.pseudo.absence
              }
              if (is.null(s@n.pseudo.absence) && !is.null(s@pseudo.absence.methods)) {
                s@n.pseudo.absence <- 1000
              }
            }
            #---------
            if (!is.null(var.importance)) {
              if (is.logical(var.importance)) {
                if (length(var.importance) != 1L || is.na(var.importance)) stop('var.importance must be TRUE or FALSE.')
                var.importance <- as.character(var.importance)
              }
              s@varImportance.methods <- var.importance
            } else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@varImportance.methods)) s@varImportance.methods <- sobj@varImportance.methods
              }
            }
            #---------
            if (response.curve) s@response.curve <- TRUE
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@response.curve) && sobj@response.curve) s@response.curve <- sobj@response.curve
              } else s@response.curve <- FALSE
            }
            #---------
            if (var.selection) s@var.selection <- TRUE
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@var.selection) && sobj@var.selection) s@var.selection <- sobj@var.selection
              } else s@var.selection <- FALSE
            }
            #---------
            #s@interaction.depth <- interaction.depth
            #if (interaction.depth ==1 && !is.null(sobj) && !is.null(sobj@interaction.depth)) s@interaction.depth <- sobj@interaction.depth
            #---------
            
            if (!is.null(interaction.depth)) s@interaction.depth <- interaction.depth
            else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@interaction.depth)) s@interaction.depth <- sobj@interaction.depth
              }
            }
            #---------
            if (!is.null(modelSettings) && inherits(modelSettings,'list')) {
              .ms <- names(modelSettings)
              if (!is.null(.ms)) {
                .ms <- .methodFix(.ms)
                if (!all(.ms %in% s@methods)) warning(paste('the models in the modelSettings:',paste0(names(modelSettings)[!.ms %in% s@methods],collapse = ', '),'are not selected in the methods, or do not exitst!'))
                w <- which(.ms %in% s@methods)
                if (length(w) > 0) {
                  .ms <- .ms[w]
                  modelSettings <- modelSettings[w]
                  names(modelSettings) <- .ms
                  ww <- c()
                  for (i in seq_along(.ms)) {
                    if(!inherits(modelSettings[[.ms[i]]],'list')) ww <- c(ww,i)
                  }
                  
                  if (length(ww) > 0) {
                    if (length(ww) < length(modelSettings)) {
                      warning(paste('the modelSettings for the items:',paste(.ms[ww],collapse = ','),'are not a list, and so they are ignored!'))
                      modelSettings <- modelSettings[-ww]
                    } else {
                      warning('the arguments for each method in the modelSettings should be introduced using a list; modelSettings is ignored!')
                      modelSetting <- NULL
                    }
                  }
                } else modelSetting <- NULL
                
              } else warning('modelSettings is not in the right structure, so it is ignored!')
              
              if (!is.null(modelSettings)) {
                s@modelSettings <- modelSettings
              }
            } else {
              if (!is.null(sobj)) {
                if (!is.null(sobj@modelSettings)) s@modelSettings <- sobj@modelSettings
              }
            }
            #---------
            if (is.null(seed) && !is.null(sobj)) s@seed <- sobj@seed
            else s@seed <- .fitSeed(seed)
            #-------------
            s
          }
)
