# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 5.19
# Licence GPL v3
#--------


.methodFix <- function(n) {
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  for (i in seq_along(n)) {
    nx <- .sdmMethods$whichMethod(n[i])
    if (!is.null(nx)) n[i] <- nx
    else n[i] <- NA
  }
  n
}
#----------
.selectMethods <- function(methods) {
  m <- .methodFix(methods)
  if (anyNA(m)) {
    missing <- methods[is.na(m)]
    unavailable <- .sdmOptions$getOption('unavailableMethods')
    known <- !is.na(pmatch(tolower(missing),unavailable,duplicates.ok=TRUE))
    if (any(!known)) stop(paste('methods',paste(missing[!known],collapse=', '),'do not exist!'))
    warning(paste('excluded because required packages are unavailable -',paste(missing,collapse=', ')),call.=FALSE)
    m <- m[!is.na(m)]
  }
  if (!length(m)) stop('no modelling method is available')
  unique(m)
}
#----------
.replicate.methodFix <- function(n) {
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  for (i in seq_along(n)) {
    nx <- .replicateMethods$whichMethod(n[i])
    if (!is.null(nx)) n[i] <- nx
    else n[i] <- NA
  }
  n
}
#----------
.getSpeciesDistribution <- function(data,sp=NULL) {
  if (!is.null(sp)) sp <- data@species[sp]
  else sp <- data@species
  
  o <- lapply(sp,function(x) {
    if (!is.null(x@presence)) return('binomial')
    else if (!is.null(x@abundance)) return('poisson')
    else if (!is.null(.getNumericalRecords(x))) return('gaussian')
    else if (!is.null(x@Multinomial)) return('multinomial')
    else return(NA)
  })
  n <- names(o)
  o <- as.character(o)
  names(o) <- n
  o
}
#-------------

.distributionNames <- function(x) {
  if (!is.character(x) || !length(x) || anyNA(x)) stop('distribution should be a character vector')
  x <- tolower(x)
  x[x == 'normal'] <- 'gaussian'
  if (any(!x %in% c('binomial','poisson','gaussian'))) stop('distribution should be binomial, poisson or gaussian')
  x
}
#-------------
.setDistribution <- function(data,s,distribution=NULL) {
  sp <- s@sdmFormula@vars@species
  if (!all(sp %in% names(data@species))) stop('the selected responses are missing from the data')
  auto <- .getSpeciesDistribution(data,sp)
  d <- auto
  if (is.null(distribution)) {
    # Preserve the selected family when a saved setting is used again.
    w <- intersect(sp,names(s@distribution))
    w <- w[s@distribution[w] %in% c('binomial','poisson','gaussian')]
    d[w] <- s@distribution[w]
  } else {
    distribution <- .distributionNames(distribution)
    n <- names(distribution)
    if (is.null(n)) {
      if (length(distribution) != 1L) stop('name each distribution by response')
      d[] <- distribution
    } else {
      if (anyDuplicated(n) || !all(n %in% sp)) stop('distribution names should be unique response names from the formula')
      d[n] <- distribution
    }
  }
  keep <- character()
  for (i in sp) {
    f <- d[[i]]
    if (!auto[[i]] %in% c('binomial','poisson','gaussian','multinomial'))
      stop(paste('cannot determine the distribution of',i))
    allowed <- switch(auto[[i]],binomial=c('binomial','poisson','gaussian'),
                      poisson=c('poisson','gaussian'),gaussian='gaussian',multinomial='multinomial')
    if (!f %in% allowed)
      stop(paste('incompatible distribution for',i,'-',f,'requested for',data@species[[i]]@type,'data'))
    m <- .methodsForDistribution(s@methods,f)
    if (!length(m)) stop(paste('no compatible method for',i,paste0('(',f,') among'),paste(s@methods,collapse=', ')))
    if (length(m) < length(s@methods)) {
      warning(paste('excluded for',i,paste0('(',f,') -'),paste(setdiff(s@methods,m),collapse=', ')),call.=FALSE)
    }
    keep <- union(keep,m)
  }
  s@distribution <- d
  s@methods <- s@methods[s@methods %in% keep]
  s
}
#-------------

.checkFitDistribution <- function(settings,mo,sp,distribution) {
  # Check the final settings, after both the method rules and user overrides.
  f <- settings[['family']]
  if (mo == 'mars') f <- settings[['glm']][['family']]
  if (mo == 'brt') {
    f <- settings[['distribution']]
    if (is.list(f)) f <- f[['name']]
    if (identical(f,'bernoulli')) f <- 'binomial'
  }
  if (inherits(f,'family')) f <- f$family
  if (is.function(f)) {
    if (identical(f,stats::gaussian)) f <- 'gaussian'
    else if (identical(f,stats::poisson)) f <- 'poisson'
    else if (identical(f,stats::binomial)) f <- 'binomial'
  }
  conflict <- is.character(f) && length(f) == 1L && f != distribution &&
    (f %in% c('binomial','gaussian','poisson') ||
     (mo %in% c('glm','glmpoly','gam','glmnet','brt','mars') && distribution %in% c('gaussian','poisson')))
  if (mo %in% c('cart','rf') && !is.null(settings[['poissonCV']])) {
    cv <- settings[['poissonCV']]
    if (!is.numeric(cv) || length(cv)!=1L || is.na(cv) || cv<=0 ||
        (is.finite(cv) && (!is.finite(cv^2) || !is.finite(1/cv^2))))
      stop('poissonCV should be a positive coefficient of variation or Inf.')
    if (distribution!='poisson' && is.finite(cv)) conflict <- TRUE
  }
  if (mo == 'ranger' && distribution %in% c('gaussian','poisson') && isTRUE(settings[['probability']])) conflict <- TRUE
  if (mo == 'rpart' && distribution %in% c('gaussian','poisson') &&
      !identical(settings[['method']],if (distribution == 'poisson') 'poisson' else 'anova')) conflict <- TRUE
  if (conflict) stop(paste('fit settings for',mo,'conflict with the',distribution,'distribution for',sp))
}
#-------------

.getFormula.rhs <- function(n,env=parent.frame()) {
  as.formula(paste('~',paste(n,collapse='+'),sep=''),env = env)
}

.getFormula <- function(n,env=parent.frame()) {
  as.formula(paste(n[1],'~',paste(n[-1],collapse='+'),sep=''),env = env)
}

.getFormula.glmPoly <- function(n,nFact=NULL,degree=3,env=parent.frame()) {
  if (!is.null(nFact)) as.formula(paste(n[1],'~',paste(c(paste(paste0('poly(',n[-1],sep=''),', degree = ',degree,')',sep=''),nFact),collapse='+'),sep=''),env = env)
  else as.formula(paste(n[1],'~',paste(paste(paste('poly(',n[-1],sep=''),', degree = ',degree,')',sep=''),collapse='+'),sep=''),env = env)
}


.getFormula.gammgcv.rhs <- function(n,nFact=NULL,k=-1,bs='tp',env=parent.frame()) {
  # if (!is.null(nFact)) as.formula(paste('~',paste(c(paste(paste('s(',n,sep=''),')',sep=''),nFact),collapse='+'),sep=''),env = env)
  # else as.formula(paste('~',paste(paste(paste('s(',n,sep=''),')',sep=''),collapse='+'),sep=''),env = env)
  
  if (length(k) > 1) {
    if (length(k) != length(n)) stop('the number of items in k (smothing parameter for the GAM formula) should be either one or equal to the number of continuous variables!')
  } 
  
  if (!is.null(nFact)) as.formula(paste('~',paste(c(paste(paste0('s(',n,sep=''),', k = ',k,', bs = "',bs,'")',sep=''),nFact),collapse='+'),sep=''),env = env)
  else as.formula(paste('~',paste(paste(paste('s(',n,sep=''),', k = ',k,', bs = "',bs,'")',sep=''),collapse='+'),sep=''),env = env)
  
}

.getFormula.gammgcv <- function(n,nFact=NULL,k=-1,bs='tp',env=parent.frame()) {
  if (length(k) > 1) {
    if (length(k) != length(n[-1])) stop('the number of items in k (smothing parameter for the GAM formula) should be either one or equal to the number of continuous variables!')
  } 
  
  if (!is.null(nFact)) as.formula(paste(n[1],'~',paste(c(paste(paste0('s(',n[-1],sep=''),', k = ',k,', bs = "',bs,'")',sep=''),nFact),collapse='+'),sep=''),env = env)
  else as.formula(paste(n[1],'~',paste(paste(paste('s(',n[-1],sep=''),', k = ',k,', bs = "',bs,'")',sep=''),collapse='+'),sep=''),env = env)
  
}
#----------

.addLHSformula <- function(f,lhs,env=parent.frame()) {
  # ~ x1 + x2; add lhs to such formula
  as.formula(paste(lhs,'~',as.character(f)[2]),env = env )
} 


#----------------

.mahal <- function(d1,d2) {
  co <- solve(cov(d1))
  mahalanobis(d2,colMeans(d1,na.rm=TRUE),co,inverted=TRUE)
}
#----------
.checkFactor <- function(f1,f2) {
  f2 <- factor(f2)
  f1 <- factor(f1)
  l <- levels(f2)[!levels(f2) %in% levels(f1)]
  ww <- NULL
  if (length(l) > 0) {
    w1 <- w2 <- ww <- list()
    for (i in seq_along(l)) w1[[l[i]]] <- which(f2 == l[i])
    l2 <- levels(f2)[levels(f2) %in% levels(f1)]
    for (i in seq_along(l2)) w2[[l2[i]]] <- which(f2 == l2[i])
    ww[['p']] <- w1
    ww[['np']] <- w2
  }
  ww
}


#----------------
.eqFactLevel <- function(data1,data2) {
  nFact <- colnames(data2)[.where(is.factor,data2)]
  for (i in seq_along(nFact)) data2[,nFact[i]] <- factor(data2[,nFact[i]],levels = levels(data1[,nFact[i]]))
  data2
}
#-------------


.is.windows <- function() {
  s <- Sys.info()
  if (!is.null(s)) s[['sysname']] == 'Windows'
  else FALSE
}
#---------
.getRunID <- function(ri,sp,m) {
  # from sdmModels, extract the modelID and runID (replicates) to be assigned to the model objects generated through fitting
  w1 <- ri[,2] == sp
  w2 <- ri[,3] == m
  w1 <- w1 & w2
  list(mID=ri[w1,1],rID=ri[w1,5])
}

#-----------

.getRecordID <- function(x,sp,id,train) {
  # x is recordID list
  # it finds the record ID of observation by the rowID used to generate train or dependent test, or in independent test
  # train = FALSE means id belongs to independent test
  if (train) {
    x[[sp]]$train$rID[x[[sp]]$train$rowID %in% id]
  } else {
    x[[sp]]$test$rID[x[[sp]]$test$rowID %in% id]
  }
}
#--------------
# convert a character vector to a list and use the values as the names of the list item unless the names are specified through n
.charVector2List <- function(x,n=NULL) {
      xx <- as.list(x)
      if (!is.null(n) && length(n) == length(x)) names(xx) <- n
      else names(xx) <- x
      xx
}
#------------
.methodPackages <- function(m) {
  # .temp marks registered functions and is not a package
  lapply(.sdmMethods$getPackageNames(m),function(x) x[x != '.temp'])
}
#------------
.pkgLoad <- function(m) {
  # load the packages required for the methods on workers
  all(.loadLib(.methodPackages(m)))
}

#----------
.splitFeatureFrame <- function(s,train,effort=NULL) {
  f <- s@sdmFormula
  nf <- f@vars@numeric$names
  if (length(nf)) f@vars@numeric <- .getDataParams(train,nf=nf)
  # Retain the declared indicator columns but count only the sampled records.
  for (v in names(f@vars@categorical)) {
    lev <- f@vars@categorical[[v]]$levels
    f@vars@categorical[[v]]$count <- as.numeric(table(factor(train[[v]],levels=lev)))
  }
  ff <- .getFeatureFrame(f,train)
  if (!is.null(effort)) ff@featureGenerator <- .offsetFrame(ff@featureGenerator,effort)
  ff
}
#---------
.frameArgs <- function(args,ff,columns) {
  for (j in seq_along(args)) {
    v <- args[[j]]
    if (is(v,'.sdmVariables')) {
      v@varInfo <- list(numeric=ff@numeric,categorical=ff@categorical)
      v@features.numeric <- columns[-1]
      args[[j]] <- v
    } else if (inherits(v,'formula') && identical(names(args)[j],'formula') &&
               !identical(all.vars(v),columns)) {
      args[[j]] <- .getFormula(columns,env=environment(v))
    }
  }
  args
}
#---------
.generateWL <- function(d,s,filename=NULL) {
  pkgs <- .methodPackages(s@methods)
  ww <- .loadLib(pkgs)
  if (!all(ww)) {
    if (!any(ww)) {
      cat('Some methods are ignored as they depend on package(s) which is/are not installed on your machine!\n')
      cat('you can use the installAll() function to  install all packages required by methods in sdm\n')
      stop(paste('The packages rquired by the selected methods are not installed -> package names:',paste(unlist(pkgs),collapse=', ')))
    } else {
      cat('Some methods are ignored as they depend on package(s) which is/are not installed on your machine!\n')
      cat('you can use the installAll() function to  install all packages required by methods in sdm\n')
      warning(paste('The packages rquired by the following methods are not installed:',paste(s@methods[!ww],collapse=', '),'; These methods are excluded! The packages need to be installed for these methods:',paste(unlist(pkgs[!ww]),collapse=', ')))
      s@methods <- s@methods[ww]
    }
  }
  #------------
  if (!is.null(s@seed)) {
    if (is.numeric(s@seed)) set.seed(s@seed[1])
    else if (is.logical(s@seed) && s@seed) {
      s@seed <- sample(1000000,1)
      set.seed(s@seed)
    }
  }
  #-----------
  if (length(s@parallelSetting@ncore) == 0) s@parallelSetting@ncore <- 1
  
  effort <- .offsetName(s@sdmFormula@formula)
  if (!is.null(.offsetName(d@sdmFormula@formula)) && is.null(effort))
    stop('Repeat offset(log(effort)) in the fitting formula or use the stored formula.')
  if (!is.null(effort)) {
    if (any(s@methods!='glm') || any(s@distribution!='poisson'))
      stop('Formula effort offsets currently require Poisson GLMs.')
    if (!is.null(s@featureFrame@transformers)) stop('Use untransformed predictors with an effort offset.')
    s@featureFrame@featureGenerator <- .offsetFrame(s@featureFrame@featureGenerator,effort)
  }
  w <- new('.workload',ncore=s@parallelSetting@ncore,data=d,setting=s,frame=s@featureFrame,filename=filename)
  #-----
  w$arguments$effort <- effort
  hasTest <- 'test' %in% d@groups$training@values[,2]
  nFact <- NULL
  if (!is.null(d@factors) > 0 && any(d@factors %in% s@sdmFormula@vars@names)) nFact <- d@factors[d@factors %in% s@sdmFormula@vars@names]
  nf <- .excludeVector(d@features.name,nFact)
  nf <- nf[nf %in% s@sdmFormula@vars@names]
  nFact <- nFact[nFact %in% s@sdmFormula@vars@names]
  #---------
  for (sp in s@sdmFormula@vars@species) {
    dt <- as.data.frame(d,sp=sp,grp='train')
    w$recordIDs[[sp]]$train <- data.frame(rID=dt[,1],rowID=1:nrow(dt))
    f <- w$frame@featureGenerator(dt)
    w$train[[sp]]$sdmDataFrame  <- cbind(dt[,sp,drop=FALSE],f)
    
    if (hasTest) {
      dt <- as.data.frame(d,sp=sp,grp='test')
      w$recordIDs[[sp]]$test <- data.frame(rID=dt[,1],rowID=1:nrow(dt))
      f <- w$frame@featureGenerator(dt)
      w$test[[sp]]$sdmDataFrame <- cbind(dt[,sp,drop=FALSE],f)
    }
    #--------
    w$getSdmVariables(sp=sp,nf=nf,nFact = nFact)
  }
  #------------
  # Issue a single diagnostic before scheduling any Maxlike replicates.
  if ('maxlike' %in% s@methods) {
    selected <- names(w$train)
    check <- vapply(selected,function(sp) {
      y <- d@species[[sp]]
      s@distribution[[sp]]=='binomial' && (identical(y@type,'Presence-Absence') ||
        isTRUE(attr(y,'mixedBackground',exact=TRUE)))
    },logical(1))
    if (any(check)) warning('Maxlike treats all zero-coded training rows for ',
      paste(selected[check],collapse=', '),' as background. Surveyed absences alone can give misleading probabilities. ',
      'Use presence records with a representative background sample supplied via bg in sdmData().',call.=FALSE)
  }
  w$funs[['fit']] <- .sdmMethods$getFitFunctions(s@methods)
  w$arguments[['fit']] <- .sdmMethods$getFitArguments(s@methods)
  w$funs[['predict']] <- .sdmMethods$getPredictFunctions(s@methods)
  w$arguments[['predict']] <- .sdmMethods$getPredictArguments(s@methods)
  #---
  mo <- s@methods
  names(mo) <- mo
  w$dataObject.names <- lapply(mo, .sdmMethods$getDataArgumentNames)
  w$settingRules <- lapply(mo,function(x) .sdmMethods$Methods[[x]]@settingRules)
  #------ applying the setting rules & overriding the user settings:
  for (mo in w$setting@methods) {
    for (sp in names(w$train)) {
      if (!length(.methodsForDistribution(mo,s@distribution[[sp]]))) next
      .u <- w$setting@modelSettings[[mo]]
      w$arguments[['overriden_settings']][['fit']][[mo]][[sp]] <- w$arguments$fit[[mo]]$settings
      w$arguments[['overriden_settings']][['predict']][[mo]][[sp]] <- w$arguments$predict[[mo]]$settings
      #-------
      .set <- w$setRules(mo,sp)
      if (!is.null(.set)) {
        if ('fitSettings' %in% names(.set)) {
          w$arguments[['overriden_settings']][['fit']][[mo]][[sp]][names(.set[['fitSettings']])] <- .set[['fitSettings']]
        }
        
        if ('predictSettings' %in% names(.set)) {
          w$arguments[['overriden_settings']][['predict']][[mo]][[sp]][names(.set[['predictSettings']])] <- .set[['predictSettings']]
        }
      }
      #-------
      if (!is.null(.u)) {
        if (any(names(.u) %in% c('fitSettings','fitSetting','fitsetting','fitset','FitSetting','FitSettings','predictSettings','predictSetting','predictsetting','predictset','PredictSetting','PredictSettings'))) {
          .w <- which(names(.u) %in% c('fitSettings','fitSetting','fitsetting','fitset','FitSetting','FitSettings'))
          if (length(.w) == 1) {
            if (is.list(.u[[.w]])) {
              .ww <- names(.u[[.w]]) %in% names(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]])
              if (any(.ww)) {
                w$arguments[['overriden_settings']][['fit']][[mo]][[sp]][names(.u[[.w]])[.ww]] <- .u[[.w]][.ww]
                if (any(!.ww)) w$arguments[['overriden_settings']][['fit']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]],.u[[.w]][!.ww])
              } else w$arguments[['overriden_settings']][['fit']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]],.u[[.w]])
            }
            .u <- .u[-.w]
          }
          #------
          .w <- which(names(.u) %in% c('predictSettings','predictSetting','predictsetting','predictset','PredictSetting','PredictSettings'))
          if (length(.w) == 1) {
            if (is.list(.u[[.w]])) {
              .ww <- names(.u[[.w]]) %in% names(w$arguments[['overriden_settings']][['predict']][[mo]][[sp]])
              if (any(.ww)) {
                w$arguments[['overriden_settings']][['predict']][[mo]][[sp]][names(.u[[.w]])[.ww]] <- .u[[.w]][.ww]
                if (any(!.ww)) w$arguments[['overriden_settings']][['predict']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['predict']][[mo]][[sp]],.u[[.w]][!.ww])
              } else w$arguments[['overriden_settings']][['predict']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['predict']][[mo]][[sp]],.u[[.w]])
            }
            .u <- .u[-.w]
          }
        }
        #------
        if (length(.u) > 0) {
          
          .ww <- names(.u) %in% names(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]])
          if (any(.ww)) {
            w$arguments[['overriden_settings']][['fit']][[mo]][[sp]][names(.u)[.ww]] <- .u[.ww]
            if (any(!.ww)) w$arguments[['overriden_settings']][['fit']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]],.u[!.ww])
          } else w$arguments[['overriden_settings']][['fit']][[mo]][[sp]] <- c(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]],.u)
        }
      }
      opts <- w$arguments$overriden_settings$fit[[mo]][[sp]]
      if (mo=='enfa') {
        opts <- .enfaSettings(opts,d@species[[sp]],sp)
        w$arguments$overriden_settings$fit[[mo]][[sp]] <- opts
      }
      for (key in c('weights','case.weights','offset')) {
        v <- opts[[key]]
        if (is.null(v)) next
        if (!is.numeric(v) || !is.null(dim(v)) || length(v)!=nrow(w$train[[sp]]$sdmDataFrame) ||
            any(!is.finite(v))) stop(paste(key,'must contain one finite number per training row for',sp))
        if (key!='offset' && (any(v<0) || !any(v>0))) stop('Case weights must be non-negative with positive total weight.')
      }
      if (!is.null(effort) && inherits(opts$family,'family') && opts$family$link!='log')
        stop('Survey effort requires a log link.')
      if (!is.null(opts$offset)) {
        if (!is.null(effort)) stop('Specify only one offset.')
        if (mo!='glm' || hasTest || s@distribution[[sp]]=='binomial')
          stop('A training offset vector requires a numeric GLM without independent data. For survey effort use offset(log(effort)).')
        if ('.sdmOffset' %in% names(w$train[[sp]]$sdmDataFrame)) stop('Rename the reserved column .sdmOffset.')
      }
      .checkFitDistribution(w$arguments[['overriden_settings']][['fit']][[mo]][[sp]],mo,sp,s@distribution[[sp]])
    }
  }
  
  #-------------
  
 
  for (mo in s@methods) {
    for (stage in c('fit','predict')) {
      a <- .methodParams(w$funs[[stage]][[mo]],w$arguments[[stage]][[mo]]$params,
                         w$dataObject.names[[mo]][[stage]],predict=stage=='predict')
      w$funs[[stage]][[mo]] <- a$fun
      w$arguments[[stage]][[mo]]$params <- a$params
    }
  }
  #-----------------

  if (!is.null(s@replicate)) {
    f <- .replicateMethods$getFunctions(s@replicate)
    for (sp in names(w$train)) {
      family <- s@distribution[[sp]]
      y <- w$train[[sp]]$sdmDataFrame[,sp]
      # There is no second class to stratify in presence-only data.
      if (family=='binomial' && all(y==1)) family <- 'presence'
      k <- s@cv.folds
      if (length(k)>1L) {
        k <- unname(k[as.character(w$recordIDs[[sp]]$train$rID)])
        if (anyNA(k) || length(unique(k))<2L)
          stop('cv.folds must cover all training records and at least two folds for ',sp,'.')
      }
      for (ff in f) {
        w$replicates[[sp]] <- c(w$replicates[[sp]],ff(x=y,family=family,stratify=TRUE,
          test.percent=s@test.percentage,nfolds=k,replicates=s@n.replicates))
      }
    }
  }
  # Learn numeric transformations only from the actual training draws.
  # Ordinary linear terms can still use the shared frame.
  learned <- !is.null(s@featureFrame@transformers) || 'maxlike' %in% s@methods ||
    any(vapply(s@sdmFormula@model.terms,function(z)
      is(z,'.hinge') || is(z,'.threshold') || (is(z,'.poly') && !z@raw),logical(1)))
  if (learned && length(w$replicates)) {
    for (sp in names(w$replicates)) {
      rows <- w$getDataFrame(sp=sp)
      w$arguments$frames[[sp]] <- lapply(w$replicates[[sp]],function(part) {
        try(.splitFeatureFrame(s,rows[part$train,,drop=FALSE],effort),silent=TRUE)
      })
    }
  }
  # Numeric fits must not share random draws with permutation importance.
  if (any(s@distribution %in% c('poisson','gaussian'))) {
    w$arguments$taskSeed <- if (is.numeric(s@seed)) s@seed[1] else sample.int(2147483646L,1)
  }
  #-----
  w
}
#----------------
if (!isGeneric("sdm")) {
  setGeneric("sdm", function(formula,data,methods,...)
    standardGeneric("sdm"))
}

setMethod('sdm', signature(formula='ANY',data='sdmdata',methods='character'), 
          function(formula,data,methods,...) {
            a <- c('interaction.depth','n','replication','cv.folds','test.percent','bg','bg.n','var.importance','response.curve','var.selection','setting','ncore','modelSettings','seed','parallelSetting','filename','distribution')
            dot <- list(...)
            ndot <- names(dot)
            if (length(ndot) > 0) {
              ndot <- .pmatch(ndot,a)
              w <- !is.na(ndot)
              ndot <- ndot[w]
              dot <- dot[w]
              names(dot) <- ndot
            }
            
            if ('filename' %in% ndot) {
              w <- which(ndot == 'filename')
              filename <- dot[[w]]
              ndot <- ndot[-w]
              dot <- dot[-w]
            } else filename <- NULL
            
            if (missing(formula)) formula <- NULL
            
            dot$data <- data
            dot$formula <- formula
            dot$methods <- methods
            
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            
            s <- do.call('sdmSetting',dot)
            w <- .generateWL(data,s,filename = filename)
            w <- w$fit()
            w
          }
)

setMethod('sdm', signature(formula='ANY',data='sdmdata',methods='.sdmCorSetting'), 
          function(formula,data,methods,...) {
            a <- c('interaction.depth','n','replication','cv.folds','test.percent','bg','bg.n','var.importance','response.curve','var.selection','setting','ncore','modelSettings','seed','parallelSetting','filename','distribution')
            dot <- list(...)
            ndot <- names(dot)
            if (length(ndot) > 0) {
              ndot <- .pmatch(ndot,a)
              w <- !is.na(ndot)
              ndot <- ndot[w]
              dot <- dot[w]
              names(dot) <- ndot
            }
            
            if ('filename' %in% ndot) {
              w <- which(ndot == 'filename')
              filename <- dot[[w]]
              ndot <- ndot[-w]
              dot <- dot[-w]
            } else filename <- NULL
            
            if (missing(formula)) formula <- NULL
            s <- .settingFeatures(methods,data,formula,sobj=methods)

            if (length(dot) > 0) {
                if (length(ndot) > 0) {
                  for (nd in ndot) {
                    if (nd == 'interaction.depth') interaction.depth <- dot[[nd]]
                    else if (nd == 'n') s@n.replicates <- .replicateCount(dot[[nd]])
                    else if (nd == 'test.percent') s@test.percentage <- dot[[nd]]
                    else if (nd == 'bg') s@pseudo.absence.methods <- dot[[nd]]
                    else if (nd == 'bg.n') s@n.pseudo.absence <- dot[[nd]]
                    else if (nd == 'var.importance') s@varImportance.methods <- as.character(dot[[nd]])
                    else if (nd == 'response.curve'&& is.logical(dot[[nd]])) s@response.curve <- dot[[nd]]
                    else if (nd == 'var.selection' && is.logical(dot[[nd]])) s@var.selection <- dot[[nd]]
                    else if (nd == 'modelSettings') s@modelSettings <- dot[[nd]]
                    else if (nd == 'seed' && !is.null(dot[[nd]])) s@seed <- .fitSeed(dot[[nd]])
                  }
                  s@parallelSetting <- .parallelOptions(dot[['parallelSetting']],dot[['ncore']],s@parallelSetting)
                }
              }
            
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            
            s <- .replicationSetting(s,data,dot[['replication']],dot[['cv.folds']])
            s <- .setDistribution(data,s,dot[['distribution']])
            w <- .generateWL(data,s, filename = filename)
            w <- w$fit(woL=w)
            w
          }
)


setMethod('sdm', signature(formula='sdmdata',data='.sdmCorSetting',methods='ANY'), 
          function(formula,data,methods,...) {
            a <- c('interaction.depth','n','replication','cv.folds','test.percent','bg','bg.n','var.importance','response.curve','var.selection','setting','ncore','modelSettings','seed','parallelSetting','filename','distribution')
            dot <- list(...)
            ndot <- names(dot)
            if (length(ndot) > 0) {
              ndot <- .pmatch(ndot,a)
              w <- !is.na(ndot)
              ndot <- ndot[w]
              dot <- dot[w]
              names(dot) <- ndot
            }
            
            if ('filename' %in% ndot) {
              w <- which(ndot == 'filename')
              filename <- dot[[w]]
              ndot <- ndot[-w]
              dot <- dot[-w]
            } else filename <- NULL
            
            d <- formula
            s <- .settingFeatures(data,d,sobj=data)
            
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            
            if (!missing(methods) && is.character(methods)) {
              s@methods <- .selectMethods(methods)
            }
            #-----------
            if (length(dot) > 0) {
                if (length(ndot) > 0) {
                  for (nd in ndot) {
                    if (nd == 'interaction.depth') interaction.depth <- dot[[nd]]
                    else if (nd == 'n') s@n.replicates <- .replicateCount(dot[[nd]])
                    else if (nd == 'test.percent') s@test.percentage <- dot[[nd]]
                    else if (nd == 'bg') s@pseudo.absence.methods <- dot[[nd]]
                    else if (nd == 'bg.n') s@n.pseudo.absence <- dot[[nd]]
                    else if (nd == 'var.importance') s@varImportance.methods <- as.character(dot[[nd]])
                    else if (nd == 'response.curve'&& is.logical(dot[[nd]])) s@response.curve <- dot[[nd]]
                    else if (nd == 'var.selection' && is.logical(dot[[nd]])) s@var.selection <- dot[[nd]]
                    else if (nd == 'modelSettings') s@modelSettings <- dot[[nd]]
                    else if (nd == 'seed' && !is.null(dot[[nd]])) s@seed <- .fitSeed(dot[[nd]])
                  }
                  s@parallelSetting <- .parallelOptions(dot[['parallelSetting']],dot[['ncore']],s@parallelSetting)
                }
              }
            
            s <- .replicationSetting(s,d,dot[['replication']],dot[['cv.folds']])
            s <- .setDistribution(d,s,dot[['distribution']])
            w <- .generateWL(d,s,filename = filename)
            w <- w$fit()
            w
          }
)

#-------------
###########################
#####################################################################






# Partition only the valid model IDs. A species may have fewer folds or a
# different set of methods from the next species in the same workload.
.fitGroups <- function(tasks,strategy,ncore) {
  if (is.null(strategy)) strategy <- 'auto'
  if (strategy=='replicate' && all(is.na(tasks$replicationID))) {
    warning('No replications were requested. Scheduling individual fits.')
    strategy <- 'simple'
  }
  if (strategy=='auto') {
    sizes <- c(species=length(unique(tasks$species)),method=length(unique(tasks$method)),
               replicate=length(unique(stats::na.omit(tasks$replicationID))))
    if (max(sizes)<ncore) strategy <- 'simple'
    else strategy <- names(sizes)[which.max(sizes)]
  }
  key <- switch(strategy,species=tasks$species,method=tasks$method,
                replicate=tasks$replicationID,simple=tasks$modelID,
                stop('Unknown fitting strategy.'))
  split(tasks$modelID,factor(key,levels=unique(key)))
}
#---------
.modelSeed <- function(seed,sp,method,run,stage) {
  if (is.null(seed)) return(invisible(NULL))
  key <- paste(sp,method,run,stage,sep='\r')
  for (i in utf8ToInt(enc2utf8(key))) seed <- (131 * as.numeric(seed) + i) %% 2147483647
  set.seed(as.integer(seed))
}
#----
# A model and its partitions share a fitted object, never row-specific arguments.
.fitModel <- function(mID,method,sp,fit,fit.par,pred,pred.par,rID,n,dt,w) {
  .old <- options(warn=-1)
  on.exit(options(.old),add=TRUE)
  mo <- new('.sdmCorModel',method=method,mID=mID,response=sp)
  attr(mo,'predictSettings') <- w$arguments$overriden_settings$predict[[method]][[sp]]
  dist <- w$setting@distribution[[sp]]
  seed <- w$arguments$taskSeed
  if (!is.null(seed) || !is.null(w$arguments$singleSeed)) {
    old <- get0('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
    kind <- RNGkind()
    on.exit({
      if (!identical(kind,RNGkind())) do.call(RNGkind,as.list(kind))
      if (is.null(old)) rm(list='.Random.seed',envir=.GlobalEnv)
      else assign('.Random.seed',old,envir=.GlobalEnv)
    },add=TRUE)
    if (!identical(kind,w$arguments$rngKind)) do.call(RNGkind,as.list(w$arguments$rngKind))
    if (!is.null(w$arguments$singleSeed)) assign('.Random.seed',w$arguments$singleSeed,envir=.GlobalEnv)
  }
  split <- length(w$replicates[[sp]]) > 0L
  hasTest <- !is.null(w$test[[sp]])
  if (split) {
    part <- w$replicates[[sp]][[rID]]
    index <- part$train
    run <- rID
  } else {
    index <- seq_len(nrow(dt))
    run <- 0L
  }
  effort <- w$arguments$effort
  ff <- w$frame
  localFrame <- split && length(w$arguments$frames[[sp]]) > 0L
  if (localFrame) {
    ff <- w$arguments$frames[[sp]][[rID]]
    if (inherits(ff,'try-error')) {
      mo@errorLog[['fit']] <- ff
      mo@object <- ff
      return(mo)
    }
    attr(mo,'featureFrame') <- ff
    rows <- w$getDataFrame(sp=sp)
    dt <- cbind(rows[,sp,drop=FALSE],ff@featureGenerator(rows))
    fit.par <- .frameArgs(fit.par,ff,names(dt))
    pred.par <- .frameArgs(pred.par,ff,names(dt))
  }
  raw <- fit.par[['offset']]
  if (!is.null(raw)) {
    # Give glm a real offset column. Each split now predicts at its own row offsets.
    dt$.sdmOffset <- raw
    fit.par$offset <- NULL
    attr(mo,'trainingOffset') <- TRUE
  }
  if (!is.null(effort) || !is.null(raw)) {
    rhs <- setdiff(names(dt),c(sp,effort,'.sdmOffset'))
    term <- if (is.null(raw)) paste0('offset(log(',effort,'))') else 'offset(.sdmOffset)'
    fit.par$formula <- stats::reformulate(c(rhs,term),response=sp,env=asNamespace('stats'))
  }
  for (key in c('weights','case.weights')) {
    if (!is.null(fit.par[[key]])) fit.par[[key]] <- fit.par[[key]][index]
  }
  fit.par[[n]] <- dt[index,,drop=FALSE]
  .modelSeed(seed,sp,method,run,'fit')
  mo@object <- try(fit(fit.par),silent=TRUE)
  if (inherits(mo@object,'try-error')) {
    mo@errorLog[['fit']] <- mo@object
    return(mo)
  }
  if (method=='ranger' && dist=='binomial') attr(mo,'presenceClass') <- '1'
  dtype <- pred.par[[2]]
  pred.par[[1]] <- mo@object
  # Scoring requires response-scale estimates even when the user requests link predictions.
  if (identical(pred.par[['type']],'link') && method %in% c('glm','glmpoly','gam','glmnet','brt','mars'))
    pred.par$type <- 'response'
  sets <- list(training=index)
  if (split) sets$test.dep <- part$test
  if (hasTest) sets$test.indep <- seq_len(nrow(w$test[[sp]]$sdmDataFrame))
  importance <- !any(tolower(w$setting@varImportance.methods) %in% c('false','none'))
  vn <- setdiff(w$frame@predictors,effort)
  nsim <- if (split && hasTest) 5 else 10
  for (label in names(sets)) {
    ii <- sets[[label]]
    independent <- label == 'test.indep'
    if (independent && localFrame) {
      rows <- w$getDataFrame(train=FALSE,sp=sp,grp='test')
      pred.par[[2]] <- cbind(rows[,sp,drop=FALSE],ff@featureGenerator(rows))
    } else if (independent) pred.par[[2]] <- w$generateParams(list(dtype),sp,train=FALSE)[[1]]
    else pred.par[[2]] <- dt[ii,,drop=FALSE]
    ev <- try(evaluates(pred.par[[2]][,sp],pred(pred.par),distribution=dist),silent=TRUE)
    if (inherits(ev,'try-error')) mo@errorLog[['evaluation']][[label]] <- ev
    else mo@evaluation[[label]] <- ev
  }
  # One descriptive importance calculation per fit. Keep split evaluations
  # separate and calculate partition-specific importance only on request.
  if (importance && length(vn)) {
    df <- w$getDataFrame(train=FALSE,sp=sp)
    frame <- ff@featureGenerator
    if (!is.null(raw)) frame <- function(x) {
      z <- ff@featureGenerator(x)
      z$.sdmOffset <- raw
      z
    }
    # Keep the existing permutation stream for binomial and unsplit fits.
    .modelSeed(seed,sp,method,run,'training')
    vi <- try(._varImp(pred.par,pred=pred,sp=sp,nsim=nsim,.df=df,vn=vn,
                      frame=frame,distribution=dist),silent=TRUE)
    if (inherits(vi,'try-error')) mo@errorLog[['varImportance']][['pooled']] <- vi
    else {
      attr(vi,'partition') <- 'pooled'
      mo@varImportance[['pooled']] <- vi
    }
  }
  mo
}
# Retain the internal entry points used by existing workloads.
.fit_and_1eval <- .fit_and_2evals_dep <- .fit_and_2evals_indep <- .fit_and_3evals <- .fitModel
#------------

# Keep a separate directory for each call. Numeric names do not depend on
# species labels, and immutable keys travel with subsets and renumbered fits.
.modelDirectory <- function(filename) {
  if (!is.character(filename) || length(filename)!=1L || is.na(filename) ||
      !nzchar(trimws(filename)) || !dir.exists(filename))
    stop('For disk-backed fitting, filename must be an existing directory. Use write.sdm to save a single file.')
  store <- tempfile('sdm-',tmpdir=normalizePath(filename,mustWork=TRUE))
  if (!dir.create(store,showWarnings=FALSE)) stop('Cannot create a model directory in ',filename)
  store
}
#---------
.storeModel <- function(model,store,compress) {
  if (is.null(model@object) || inherits(model@object,'try-error')) return(model)
  file <- file.path(store,paste0('m_',model@mID,'.rds'))
  key <- paste(basename(store),model@mID,sep='/')
  saveRDS(list(key=key,fit=model@object),file,compress=compress)
  model@object <- structure(list(file=file,key=key),class='.sdmDiskModel')
  model
}
#---------
# Reuse arguments while successive models in a group share the same inputs.
.fitGroup <- function(ids,w,store=NULL,compress=TRUE) {
  out <- vector('list',length(ids))
  sp <- method <- NULL
  for (j in seq_along(ids)) {
    i <- ids[j]
    if (!identical(sp,w$tasks$species[i]) || !identical(method,w$tasks$method[i])) {
      sp <- w$tasks$species[i]
      method <- w$tasks$method[i]
      f <- w$getFitArgs(sp,method)
      n <- w$dataObject.names[[method]][['fit']]
      dt <- w$generateParams(f[n],sp)[[1]]
      p <- w$getPredictArgs(sp,method)
    }
    out[[j]] <- .fitModel(i,method,sp,w$funs$fit[[method]],f,w$funs$predict[[method]],p,
                          w$tasks$replicationID[i],n,dt,w)
    if (!is.null(store) && dir.exists(store))
      out[[j]] <- .storeModel(out[[j]],store,compress)
  }
  out
}
#---------
# Resolve packages on the controller. A custom method's closures travel with
# the workload and need not be registered by name in a fresh R process.
.workerLoad <- function(pkgs) {
  if (!all(.loadLib(pkgs))) stop('Some method dependencies could not be loaded on the worker.')
  TRUE
}
#---------
.workerPool <- function(p,methods) {
  if (is.null(p) || (p@ncore<=1 && is.null(p@cl) && is.null(p@hosts))) return(NULL)
  pkgs <- .methodPackages(methods)
  opt <- .workerOptions(p)
  engine <- p@method
  if (engine=='foreach') {
    if (requireNamespace('foreach',quietly=TRUE) && foreach::getDoParRegistered() &&
        is.null(p@cl) && is.null(p@hosts)) {
      n <- foreach::getDoParWorkers()
      if (n!=p@ncore) warning('Using the ',n,' workers of the registered foreach backend.')
      return(list(method='foreach',ncore=n,pkgs=pkgs,options=opt,close=function() NULL))
    }
    warning('Use a registered foreach backend without cluster or hosts. Using parallel workers instead.')
    engine <- 'parallel'
  }
  if (engine=='future') {
    if (!requireNamespace('future',quietly=TRUE)) {
      warning('The future package is unavailable. Using parallel workers instead.')
      engine <- 'parallel'
    } else if (!inherits(future::plan(),'sequential')) {
      # Replacing a running multisession plan can stop its existing workers.
      if (is.null(p@cl) && is.null(p@hosts)) {
        n <- min(p@ncore,future::nbrOfWorkers())
        if (n<p@ncore) warning('The active future plan provides only ',n,' workers.')
        return(list(method='future',ncore=n,pkgs=pkgs,options=opt,close=function() NULL))
      }
      warning('Keeping the active future plan and using parallel on the supplied cluster or hosts.')
      engine <- 'parallel'
    }
  }
  cl <- p@cl
  own <- is.null(cl)
  old <- NULL
  close <- function() {
    if (own && !is.null(cl)) on.exit(stopCluster(cl),add=TRUE)
    if (!is.null(old)) future::plan(old)
  }
  # Handle failures during setup as well as later failures in a worker.
  on.exit(close())
  fork <- own && is.null(p@hosts) && isTRUE(p@fork) && !.is.windows() && !'maxent' %in% methods
  if (fork && .forkConflict()) {
    warning('Using PSOCK because this session is interactive, embedded or has loaded rJava.',call.=FALSE)
    fork <- FALSE
  }
  if (own) {
    if (!is.null(p@hosts)) cl <- makePSOCKcluster(p@hosts)
    else if (fork) cl <- makeForkCluster(p@ncore)
    else cl <- makePSOCKcluster(p@ncore)
  }
  if (opt$report) message('Using ',length(cl),if (!own) ' supplied' else if (fork) ' fork' else ' PSOCK',' workers.')
  info <- .checkPool(cl,pkgs,opt,own)
  if (engine=='future') {
    old <- future::plan('list')
    future::plan(future::cluster,workers=cl,persistent=TRUE,.cleanup=FALSE)
  }
  out <- list(method=engine,ncore=length(cl),cl=cl,close=close,pkgs=NULL,
              fork=fork,info=info,options=opt,allowance=.workerAllowance(info))
  on.exit(NULL)
  out
}
#---------
.futureGroup <- function(values,fn,args,pkgs) {
  if (length(pkgs)) .workerLoad(pkgs)
  do.call(lapply,c(list(values,fn),args))
}
#---------
.workerApply <- function(pool,X,FUN,...) {
  if (is.null(pool) || !length(X)) return(lapply(X,FUN,...))
  args <- list(...)
  pkgs <- pool$pkgs
  values <- fn <- NULL
  if (pool$method=='future') {
    # Persist the caller's worker workspace. Resolve outstanding tasks even
    # if one task fails, before a cluster is released or handed back.
    parts <- parallel::splitIndices(length(X),min(pool$ncore,length(X)))
    jobs <- list()
    on.exit(for (job in jobs) try(future::value(job),silent=TRUE))
    for (j in seq_along(parts)) {
      inputs <- list(.workerLoad=.workerLoad,pkgs=pkgs,values=X[parts[[j]]],fn=FUN,args=args)
      jobs[[j]] <- future::future(.futureGroup(values,fn,args,pkgs),
                                  globals=c(inputs,list(.futureGroup=.futureGroup)),seed=TRUE,persistent=TRUE)
    }
    out <- vector('list',length(X))
    for (j in seq_along(parts)) out[parts[[j]]] <- future::value(jobs[[j]])
    on.exit(NULL)
    return(out)
  }
  if (pool$method=='foreach') {
    i <- NULL
    return(foreach::'%dopar%'(foreach::foreach(i=X),{
      .workerLoad(pkgs)
      do.call(FUN,c(list(i),args))
    }))
  }
  parLapply(pool$cl,X,FUN,...)
}
#---------
.memory_used <- function () {
  # report the memory used by R objects in the session (based on the mem_used function in pryr)
  sum(gc()[, 1] * c(8L * .Machine$sizeof.pointer, 8))  / (1024*1024)
}
#----------


.fit=function(woL,species,models,runs,hasTest,.parMethod='parallel',.hostnames=NULL,.fork=TRUE,filename=NULL,compress=TRUE) {
  if (missing(species)) {
    if (length(woL$train) > 0) species <- names(woL$train)
    else stop('no species is available!')
  }
  
  if (missing(models)) models <- names(woL$funs$fit)
  names(models) <- models
  if (missing(runs)) {
    if (length(woL$replicates) == 0) {
      runs <- NULL
      n.total <- length(models)*length(species)
    } else {
      runs <- seq_len(max(lengths(woL$replicates[species])))
      n.total <- length(models)*length(species)*length(runs)
    }
  } else {
    if (is.null(runs)) n.total <- length(models)*length(species)
    else {
      runs <- intersect(runs,seq_len(max(lengths(woL$replicates[species]))))
      if (length(runs) == 0) stop('all the specified runs index do not exist in the replications')
      n.total <- length(models)*length(species)*length(runs)
    }
  }
  
  if (missing(hasTest)) hasTest <- !is.null(woL$test)
  
  if (is.null(woL$ncore)) nc <- 1L
  else {
    #.require('parallel')
    #nc <- detectCores()
    #if (woL$ncore < nc) nc <- woL$ncore
    nc <- woL$ncore
    if (.is.windows() || 'maxent' %in% models) .fork <- FALSE
  }
  #----####################
  .run.info <- data.frame(matrix(NA,ncol=9,nrow=n.total))
  colnames(.run.info) <- c('modelID','species','method','replication','replicationID','success','training','test.dep','test.indep')
  .run.info[,1] <- 1:n.total
  
  
  if (!is.null(runs)) {
    .run.info[,c(5,3,2)] <- expand.grid(runs,models,species)
    # A rare species can have fewer viable folds than the other species.
    for (sp in species) {
      rows <- which(.run.info$species == sp)
      types <- vapply(woL$replicates[[sp]],function(x) x$method,character(1))
      .run.info$replication[rows] <- types[.run.info$replicationID[rows]]
    }
    .run.info <- .run.info[!is.na(.run.info$replication),,drop=FALSE]
    n.total <- nrow(.run.info)
    rownames(.run.info) <- NULL
    .run.info$modelID <- seq_len(n.total)
  } else {
    .run.info[,3:2] <- expand.grid(models,species)
  }
  # A method may be appropriate for only some of the responses.
  if (length(unique(woL$setting@distribution[species])) > 1L) {
    keep <- rep(TRUE,n.total)
    for (sp in species) {
      m <- .methodsForDistribution(models,woL$setting@distribution[[sp]])
      keep[.run.info$species == sp & !.run.info$method %in% m] <- FALSE
    }
    if (any(!keep)) {
      .run.info <- .run.info[keep,,drop=FALSE]
      rownames(.run.info) <- NULL
      n.total <- nrow(.run.info)
      .run.info$modelID <- seq_len(n.total)
    }
  }
  p <- woL$setting@parallelSetting
  p@ncore <- nc
  if (length(.parMethod)) p@method <- .parMethod
  if (length(.fork)) p@fork <- .fork
  p@hosts <- .hostnames
  # Live connections belong to the caller, never to the saved models.
  woL$setting@parallelSetting@cl <- NULL
  sm <- new('sdmModels',replicates=woL$replicates,data=woL$data,setting=woL$setting,
            recordIDs=woL$recordIDs,run.info=.run.info)

  woL$tasks <- .run.info
  woL$tasks$species <- as.character(.run.info$species)
  woL$tasks$method <- as.character(.run.info$method)
  groups <- .fitGroups(woL$tasks,p@strategy,nc)
  # Keep the original one-fit stream. Seed multiple fits independently of
  # their order, including when a worker uses a different RNG kind.
  if (is.numeric(woL$setting@seed)) {
    if (n.total>1) woL$arguments$taskSeed <- woL$setting@seed[1]
    else if (is.null(woL$arguments$taskSeed) && (nc>1 || !is.null(p@cl) || !is.null(p@hosts)))
      woL$arguments$singleSeed <- get('.Random.seed',envir=.GlobalEnv)
  } else if (nc>1 && is.null(woL$arguments$taskSeed)) woL$arguments$taskSeed <- sample.int(2147483646L,1)
  woL$arguments$rngKind <- RNGkind()

  store <- NULL
  if (!is.null(filename)) {
    store <- .modelDirectory(filename)
    complete <- FALSE
    on.exit(if (!complete) unlink(store,recursive=TRUE,expand=FALSE),add=TRUE)
  }
  pool <- .workerPool(p,models)
  if (!is.null(pool)) on.exit(pool$close(),add=TRUE)
  results <- .fitTasks(pool,groups,woL,store,compress)
  # Reassemble by model ID, regardless of task partition or completion order.
  fits <- vector('list',n.total)
  for (j in seq_along(groups)) fits[groups[[j]]] <- results[[j]]
  .mo <- vector('list',length(species))
  names(.mo) <- species
  for (sp in species) {
    .mo[[sp]] <- vector('list',length(models))
    names(.mo[[sp]]) <- models
    for (m in models) {
      ids <- which(woL$tasks$species==sp & woL$tasks$method==m)
      z <- fits[ids]
      names(z) <- as.character(ids)
      .mo[[sp]][[m]] <- z
    }
  }

  sm@models <- .mo
  
  #---- update the run.info with whether the fitting and evaluations were successfully done!
  for (i in sm@run.info[,1]) {
    o <- sm@models[[sm@run.info[i,2]]][[sm@run.info[i,3]]][[as.character(i)]]
    # Workers without access to the destination return their fits in memory.
    if (!is.null(store)) {
      if (inherits(o@object,'.sdmDiskModel')) {
        if (!file.exists(o@object$file)) stop('Cannot access the worker model file ',o@object$file)
      } else {
        sm@models[[sm@run.info[i,2]]][[sm@run.info[i,3]]][[as.character(i)]] <- .storeModel(o,store,compress)
      }
    }
    sm@run.info[i,6:9] <- c(!is.null(o@object) && !inherits(o@object,"try-error"),inherits(o@evaluation[['training']],"sdmEvaluate"),inherits(o@evaluation[['test.dep']],"sdmEvaluate"),inherits(o@evaluation[['test.indep']],"sdmEvaluate"))
  }
  sm <- .newDiagnostics(sm)
  if (!is.null(store)) {
    attr(sm,'modelFile') <- file.path(store,'models.sdm')
    saveRDS(sm,attr(sm,'modelFile'),compress=compress)
    complete <- TRUE
  }
  sm
}
#----------
