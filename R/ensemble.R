# Author: Babak Naimi, naimi.b@gmail.com
# Date :  Oct. 2016
# Date (last update):  Dec. 2026
# Version 3.17
# Licence GPL v3
#-------------------


# Count votes by model within a block. A missing prediction casts no vote.
.ensembleVotes <- function(x,w,method) {
  yes <- n <- numeric(nrow(x))
  for (j in seq_len(ncol(x))) {
    p <- x[,j]
    ok <- is.finite(p)
    n <- n + ok
    yes <- yes + (ok & p >= w[j])
  }
  n[n==0] <- NA_real_
  p <- yes / n
  if (method=='pa') return(p)
  h <- rep(NA_real_,length(p))
  h[p %in% c(0,1)] <- 0
  i <- which(p>0 & p<1)
  v <- p[i]
  h[i] <- -v*log2(v) - (1-v)*log2(1-v)
  h
}



#--------

.getWeights <- function(x, mi, wtest, id, stat, opt) {
  weight <- rep(NA_real_,length(id))
  pending <- rep(TRUE,length(id))
  for (group in wtest) {
    ix <- which(pending & mi[[group]])
    if (length(ix)) {
      d <- getEvaluation(x,id=id[ix],wtest=group,stat=stat,opt=opt)
      if (!stat %in% names(d)) stop(paste(stat,'is unavailable for these models.'))
      weight[ix] <- d[[stat]][match(id[ix],d$modelID)]
      pending[ix] <- FALSE
    }
  }
  if (any(!is.finite(weight))) stop(paste('No finite',stat,'for model ID',paste(id[!is.finite(weight)],collapse=', ')))
  weight
}
#-------

.Ensemble_Method <- function(method) {
  method <- tolower(method)
  .m <- c()
  for (i in seq_along(method)) {
    if (method[i] %in% c('weighted','unweighted','median','mad','pa','mean-weighted','mean-unweighted','median-weighted','median-unweighted','entropy','uncertainty','cv','ci','stdev')) {
      if (method[i] =='uncertainty') .m <- c(.m,'entropy')
      else .m <- c(.m,method[i])
    } else {
      if (method[i] %in% c('weight','weighted','weited','w','wei','weig','weigh','wait','waited')) .m <- c(.m,'weighted')
      else if (method[i] %in% c('unweight','unweighted','unweited','unw','unwaited','unwait','unweigh','u','uw','mean')) .m <- c(.m,'unweighted')
      else if (method[i] %in% c('median','med','meidan','medean','medan')) .m <- c(.m,'median')
      else if (method[i] %in% c('mad')) .m <- c(.m,'mad')
      else if (method[i] %in% c('pamean','pa','pa_mean','pa-mean')) .m <- c(.m,'pa')
      else if (method[i] %in% c('mean-weighted','mean_weighted','m-w','mean-w','u-w','unweighted-weighted','unweighted_weighted')) .m <- c(.m,'mean-weighted')
      else if (method[i] %in% c('mean-unweighted','mean_unweighted','m-u','mean-u','u-u','unweighted-unweighted','unweighted_unweighted','mean-mean','m-m','m_u')) .m <- c(.m,'mean-unweighted')
      else if (method[i] %in% c('median-weighted','median_weighted','med-w','median-w','med-weighted','med_w','med_weighted','median-weited','med-weited')) .m <- c(.m,'median-weighted')
      else if (method[i] %in% c('median-unweighted','median_unweighted','med-u','median-u','median-mean')) .m <- c(.m,'median-unweighted')
      else if (method[i] %in% c('cv','cvar','covar','coef.var','c.v')) .m <- c(.m,'cv')
      else if (method[i] %in% c('ci','c.i','confidence.interval','confidence')) .m <- c(.m,'ci')
      else if (method[i] %in% c('sd','sdev','stdev','s.d','s.dev','st.dev')) .m <- c(.m,'stdev')
      else if (method[i] %in% c('uncertainty','entropy','uncert','uncertain')) .m <- c(.m,'entropy')
      else {
        method[i] <- .pmatch(method[i],c('weighted','unweighted','median','pa','mean-weighted','mean-unweighted','median-weighted','median-unweighted','entropy','uncertainty','cv','ci','stdev'))
        if (!is.na(method[i]) && method[i] =='uncertainty') .m <- c(.m,'entropy')
        else .m <- c(.m,method[i])
      }
    }
  }
  #----
  .m <- .m[!is.na(.m)]
  
  .m
}
#===
.getID_From_ModelNames <- function(n) {
  o <- rep(NA,length(n))
  for (i in seq_along(n)) {
    a <- regexpr('([[:digit:]]+)',n[i])
    
    if (a > 0) {
      o[i] <- substr(n[i],a[[1]],a[[1]]-1+attributes(a)[[1]])
    }
  }
  as.numeric(o)
  
}
#---
# remove space from the beginning of items in a character vector
.removeSpace <- function(x) {
  sapply(x,function(x) {
    if (substr(x,1,1) == " ") substr(x,2,9999) 
    else x
  })
}

#-------
# To evaluate the expr argument in setting of ensemble and get modelIDs match condition specified by user:
.evalExpr <- function(x,m,opt=2,wtest=NULL) {
  if (is.character(x)) a <- str2lang(x)
  else if (is.expression(x)) a <- as.call(x)[[1]]
  else a <- x
  
  stopifnot("expr in setting should be a chatater, or expression, or call (created by quote)"=is.call(a))
  
  b <- deparse(a)
  b <- paste(b,collapse = '')
  b <- gsub('\"',"'",b)
  #---
  
  .distribution <- m@setting@distribution[1]
  
  if (.distribution == 'binomial') .metrics <- c('AUC','COR','Deviance','sensitivity','specificity','TSS','Kappa','NMI','phi','ppv','npv','ccr','threshold')
  else .metrics <- c('RMSE','COR','MAE','Deviance')
  
  .st <- strsplit(b,' ')[[1]]
  .stw <- .pmatch(.st,.metrics)
  .w <- which(.stw %in% .metrics)
  if (length(.w) > 0) {
    ev <- getEvaluation(m,stat = .st[.w],wtest=if (length(wtest)==1) wtest else NULL,opt = opt)
    for (i in .w) {
      colnames(ev)[which(colnames(ev) == .stw[i])] <- .st[i]
    }
    ev[eval(str2lang(b),ev),"modelID"]
  }
  
}
#----
# Keep positional and named weights paired with their model IDs after selection.
.alignEnsembleWeights <- function(weight,weight.ids,id) {
  if (!is.numeric(weight)) stop('weight should be numeric!')
  if (length(weight) != length(weight.ids)) stop('Provide one weight per selected model ID.')
  if (!is.null(names(weight))) {
    if (anyDuplicated(names(weight)) || !setequal(names(weight),as.character(weight.ids)))
      stop('Names of weight must match the selected model IDs.')
    weight <- weight[as.character(weight.ids)]
  }
  if (any(!is.finite(weight))) stop('Provide finite weights for all selected models.')
  weight[match(id,weight.ids)]
}
#---------
# Apply the shift once to the models available for this species. Shifting
# before power keeps fractional powers defined for signed scores such as TSS.
.ensembleWeights <- function(w,power=1) {
  if (!is.numeric(w) || !length(w) || any(!is.finite(w))) stop('Provide finite weights for all selected models.')
  if (!is.numeric(power) || length(power)!=1L || !is.finite(power)) stop('power must be one finite number.')
  low <- as.double(min(w))
  if (low<=0) {
    # Subtract first so that even a large negative minimum becomes 0.1.
    shifted <- (w-low)+0.1
    # The range of two finite scores can overflow. Halving all shifted
    # weights has no effect on their normalised proportions.
    if (any(!is.finite(shifted))) shifted <- (w/2-low/2)+0.05
    w <- shifted
  }
  # Scale before exponentiation, with the largest contribution equal to 1.
  if (power<0) w <- (min(w)/w)^(-power)
  else w <- (w/max(w))^power
  w/sum(w)
}
#---------
# weighted mean for data.frame (length of w should be equal to ncol(df) and sum(w) == 1)
.wm <- function(df,w) {
  z <- t(df)
  if (length(w) != nrow(z)) stop('There must be one weight per model.')
  if (!anyNA(z)) return(colSums(z*w))
  # Redistribute weight over available predictions only.
  denom <- colSums((!is.na(z))*w)
  denom[denom==0] <- NA_real_
  colSums(z*w,na.rm=TRUE) / denom
}
#----

# terra requires positive weights. A very large power can still round
# small contributions to zero after normalisation.
.weightedRaster <- function(x,w,filename,overwrite,...) {
  use <- which(w > 0)
  if (length(use)==1L) {
    z <- x[[use]]
    if (nzchar(filename)) z <- writeRaster(z,filename,overwrite=overwrite,...)
    return(z)
  }
  weighted.mean(x[[use]],w[use],na.rm=TRUE,filename=filename,overwrite=overwrite,...)
}
#---------
# One row per observation or raster cell. terra::app supplies matrix blocks.
.ensembleSpread <- function(x,method,alpha=0.05,bounds=FALSE) {
  ok <- is.finite(x)
  n <- rowSums(ok)
  x[!ok] <- NA_real_
  n[n < 2] <- NA_real_
  m <- rowMeans(x,na.rm=TRUE)
  s <- sqrt(rowSums((x-m)^2,na.rm=TRUE) / (n-1))
  if (method == 'stdev') return(s)
  if (method == 'cv') {
    m[m == 0] <- NA_real_
    return(s / m)
  }
  # The number of available models may vary within a block.
  u <- unique(n)
  tcrit <- qt(alpha/2,df=u-1,lower.tail=FALSE)
  half <- tcrit[match(n,u)] * s / sqrt(n)
  if (bounds) data.frame(ci_lower=m-half,ci_upper=m+half)
  else 2 * half
}
#---------
# One column or layer per modelling method. Keep the grouping order
# identical for the summary, the second-stage weights and both interfaces.
.ensembleGroups <- function(x,index,fun) {
  if (inherits(x,'SpatRaster')) return(tapp(x,index=index,fun=fun,na.rm=TRUE))
  groups <- split(seq_along(index),index)
  z <- matrix(NA_real_,nrow=nrow(x),ncol=length(groups))
  for (i in seq_along(groups)) {
    v <- x[,groups[[i]],drop=FALSE]
    if (fun=='mean') z[,i] <- rowMeans(v,na.rm=TRUE)
    else z[,i] <- apply(v,1,median,na.rm=TRUE)
  }
  z
}
#---------
.getEnsembleR <- function(x,w=NULL,alpha=0.05,method,filename='',overwrite=FALSE,...) {
  
  n <- list(...)
  if (method == 'weighted') {
    .weightedRaster(x,w,filename,overwrite,...)
  } else if (method == 'unweighted') {
    if (length(n) > 0 && 'wopt' %in% names(n)) mean(x,na.rm=TRUE,filename=filename,overwrite=overwrite,wopt=n[['wopt']])
    else mean(x,na.rm=TRUE,filename=filename,overwrite=overwrite)
  } else if (method == 'median') {
    if (length(n) > 0 && 'wopt' %in% names(n)) median(x,na.rm=TRUE,filename=filename,overwrite=overwrite,wopt=n[['wopt']])
    else median(x,na.rm=TRUE,filename=filename,overwrite=overwrite)
  } else if (method %in% c('pa','entropy')) {
    if ('wopt' %in% names(n)) n <- c(n[['wopt']],n[names(n)!='wopt'])
    app(x,fun=.ensembleVotes,w=w,method=method,filename=filename,overwrite=overwrite,wopt=n)
  } else if (method %in% c('stdev','cv','ci')) {
    if ('wopt' %in% names(n)) n <- c(n[['wopt']],n[names(n)!='wopt'])
    app(x,fun=.ensembleSpread,method=method,alpha=alpha,
        filename=filename,overwrite=overwrite,wopt=n)
  } else if (method == 'mad') {
    if (length(n) > 0 && 'wopt' %in% names(n)) app(x,fun='mad',filename=filename,overwrite=overwrite,wopt=n[['wopt']])
    else app(x,fun='mad',filename=filename,overwrite=overwrite)
  }
  
}
#-------
# w: weight (for weighted) or threshold (for pa, entropy)
.getEnsembleDF <- function(x,w=NULL,alpha=0.05,method) {
  
  if (method == 'weighted') {
    .wm(x,w)
  } else if (method == 'unweighted') {
    rowMeans(x,na.rm=TRUE)
  } else if (method == 'median') {
    apply(x,1,'median',na.rm=TRUE)
  } else if (method %in% c('pa','entropy')) {
    .ensembleVotes(x,w,method)
  } else if (method %in% c('stdev','cv','ci')) {
    .ensembleSpread(as.matrix(x),method,alpha,bounds=TRUE)
  } else if (method == 'mad') {
    apply(x,1,'mad',na.rm=TRUE)
  }
  
}
#-------
.ensSetting <- function(x, newdata,setting) {
  if (missing(setting) || is.null(setting)) setting <- list(method='weighted')
  if (!is.list(setting)) stop('setting should be defined as a list object!')
  
  n <- names(setting)
  if (is.null(n) || '' %in% n) stop('one (or more) argument in "setting" has no name!')
  
  n <- .pmatch(n,c('method','stat','opt','id','wtest','weight','power','expr','alpha'))
  if (any(is.na(n))) stop('At least one argument in setting is unknown!')
  names(setting) <- n
  #------------
  
  mi <- getModelInfo(x)
  mi <- mi[mi$success,]
  #-----------id:
  if ('id' %in% n) {
    id <- setting[['id']]
    if (!is.numeric(id)) {
      warning('id (in setting) should be numeric; it is ignored')
      id <- mi$modelID
    } else {
      w <- which(mi$modelID %in% id)
      if (length(w) < length(id)) {
        if (length(w) < 2) stop('At least 2 models are required for ensemble; (is the "id" in setting correct?)!')
        warning(paste(length(id) - length(w),'of the specified IDs (id) are not available in the model object, and are excluded'))
      }
      
      mi <- mi[w,]
      id <- mi$modelID
    }
  } else id <- mi$modelID
  
  weight.ids <- if (is.numeric(setting$id)) setting$id else id
  if (anyDuplicated(weight.ids)) stop('Duplicate model IDs in the ensemble setting.')
  #---------- opt
  if ('opt' %in% n) {
    opt <- setting[['opt']][1]
    if (!is.null(opt)) {
      if (is.numeric(opt)) {
        if (!opt %in% 1:15) {
          opt <- 2
          warning('opt (the criteria for optimum threshold) should be a number between 1:15; opt=2 is considered (i.e., max(se+sp))')
        }
      } else {
        th.criteria <- c("sp=se","max(se+sp)","min(cost)","minROCdist","max(kappa)","max(ppv+npv)","ppv=npv","max(NMI)","max(ccr)","prevalence","max(MCC)","P10","P5","P1","P0")
        opt <- .pmatch(opt,th.criteria)
        opt <- opt[!is.na(opt)]
        if (length(opt) == 0) {
          warning('opt (the criteria for optimum threshold) is not understood! "max(se+sp)" is considered...')
          opt <- 2
        } else {
          opt <- which(th.criteria == opt)
        }
      } 
    } else opt <- 2
  } else opt <- 2
  #--------- wtest:
  if ('wtest' %in% n) {
    wtest <- setting[[which(n == 'wtest')]]
    
    if (!is.null(wtest)) {
      wtest <- tolower(wtest)
      wtest <- .pmatch(wtest,c('training','test.dep','test.indep'))[1]
    }
    if (is.null(wtest) || is.na(wtest) || length(wtest) == 0) {
      wtest <- colnames(mi)[9:7][which(c(length(which(mi[,9])),length(which(mi[,8])),length(which(mi[,7]))) > 0)]
    }
  } else wtest <- colnames(mi)[9:7][which(c(length(which(mi[,9])),length(which(mi[,8])),length(which(mi[,7]))) > 0)]
  
  #------
  
  if ('expr' %in% n && !is.null(setting[['expr']])) {
    if (is.character(setting[['expr']]) || is.expression(setting[['expr']]) || is.call(setting[['expr']])) {
      w <- try(.evalExpr(setting[['expr']],m=x,wtest = wtest,opt=opt),silent = TRUE)
      if (!inherits(w,'try-error')) {
        if (is.null(w)) warning('expr in setting seems not right (ignored)..!')
        else if (length(w) == 0) warning('expr issue: none of models are selected by evaluating the expr condition in setting so it is ignored...!')
        else if (length(w) == 1) warning('expr issue: only 1 model is selected by evaluating the expr condition in setting which is not enough for ensemble, so it is ignored...!')
        else {
          id <- w[w %in% id]
          mi <- mi[mi$modelID %in% id,]
        }
      } else warning('expr in setting is not correct (ignored)..!')
    } else warning('expr in setting should be either a character, an expression, or a call (created by the quote function), so it is ignored..!')
  }
  #-------
  
  .species <- as.character(unique(mi[,2]))
  .mi <- NULL
  if (length(.species) > 1) {
    .mi <- list()
    for (.sp in .species) {
      w <- mi[mi$species == .sp,]
      if (nrow(w) > 1) .mi[[.sp]] <- w
      else {
        mi <- mi[-which(mi$species == .sp),]
        .species <- .excludeVector(.species,.sp)
        warning(paste0('The model corresponding to species ',.sp,' is excluded because only one model was available for the species!'))
      }
    }
    #---
    if (length(.mi) == 0) stop('Not enough models (at least 2) are available for none of species!')
    else {
      if (length(.mi) == 1) .mi <- NULL
      id <- mi$modelID
    }
  } else {
    if (nrow(mi) == 0) stop('There is no successfully fitted model in the input object!')
    if (nrow(mi) < 2) stop('sdmModels object contains 1 model but ensemble requires at least 2 models...!')
  }
  #-------- method:
  
  if ('method' %in% n) {
    method <- .Ensemble_Method(setting[['method']])
    if (length(method) == 0) {
      warning('the specified method is not recognised; default ("weighted") is considered')
      method <- 'weighted'
    }
  } else method <- 'weighted'
  
  #---- alpha:
  
  if ('ci' %in% method && 'alpha' %in% n) {
    .alpha <- setting[['alpha']]
    if (!is.numeric(.alpha) || length(.alpha)!=1L || !is.finite(.alpha) ||
        .alpha<=0 || .alpha==1 || .alpha>=100)
      stop('Provide one alpha between 0 and 1 or a percentage between 1 and 100.')
    # Preserve the accepted confidence-level forms such as 0.95 and 95.
    if (.alpha > 1) .alpha <- .alpha / 100
    if (.alpha > 0.8) .alpha <- 1 - .alpha
  } else .alpha <- 0.05
  #--------- stat:
  binary <- x@setting@distribution[.species] %in% c('binomial','bernoulli','bernouli')
  stat <- NULL
  if ('stat' %in% n && length(setting$stat)) {
    if (length(setting$stat)>1) warning('Only the first statistic is used.')
    choices <- c('AUC','COR','Deviance','sensitivity','specificity','TSS','Kappa','NMI','phi','ppv','npv','ccr','RMSE','MAE')
    stat <- .pmatch(setting$stat[1],choices)
    if (is.na(stat)) stop('stat is unknown!')
    if (any(!binary) && !stat %in% c('RMSE','MAE','COR','Deviance')) stop(paste(stat,'weights require a binomial response.'))
    if (any(binary) && stat %in% c('RMSE','MAE')) stop(paste(stat,'weights require a numeric response.'))
  } else if (all(binary)) stat <- 'AUC'
  else if (!any(binary)) stat <- 'RMSE'

  #---------- weight
  if ('weight' %in% n) {
    weight <- .alignEnsembleWeights(setting[['weight']],weight.ids,id)
  } else weight <- NULL
  #--------------
  if ('power' %in% n) {
    .power <- setting[['power']]
    if (!is.numeric(.power) && any(method %in% c('weighted','mean-weighted','median-weighted'))) {
      warning('power should be numeric. It is ignored, and the default (1) is considered!')
      .power <- 1
    }
  } else .power <- 1
  #---------
  list(id=id,mi=mi,.mi=.mi,method=method,stat=stat,weight=weight,.species=.species,wtest=wtest,.power=.power,opt=opt,.alpha=.alpha)
  
}

#--------
if (!isGeneric("ensemble")) {
  setGeneric("ensemble", function(x,newdata,filename,setting,overwrite=FALSE,pFilename="",...)
    standardGeneric("ensemble"))
}	




# Use the model IDs in the prediction names to align tables and raster layers.
# Model selection, weighting and classification must agree for both interfaces.
.ensemble <- function(x,newdata,filename='',setting=NULL,overwrite=FALSE,pFilename='',...,
                      parallelSetting=NULL,parallelSettings=NULL,ncore=NULL,nc=NULL,
                      batchSize=NULL,memoryLimit=NULL,report=FALSE) {
  if (missing(filename)) filename <- ''
  if (missing(setting)) setting <- NULL
  if (filename != '' && !overwrite && file.exists(filename)) stop('The specified filename already exists.')
  parallelSetting <- .predictionParallel(parallelSetting,parallelSettings,ncore,nc)
  # Older examples place the worker count inside the ensemble settings.
  workers <- names(setting) %in% c('nc','ncore','parallelSetting','parallelSettings')
  if (is.list(setting) && any(workers)) {
    if (sum(workers)>1L || !is.null(parallelSetting)) stop('Specify only one parallel setting or worker count.')
    parallelSetting <- setting[[which(workers)]]
    if (names(setting)[workers] %in% c('nc','ncore')) parallelSetting <- list(ncore=parallelSetting)
    setting <- setting[!workers]
    if (!length(setting)) setting <- NULL
  }
  s <- .ensSetting(x,newdata,setting)
  spatial <- inherits(newdata,'SpatRaster')
  if (all(x@setting@featureFrame@predictors %in% names(newdata))) {
    p <- predict(x,newdata,id=s$id,filename=pFilename,overwrite=overwrite,
                 parallelSetting=parallelSetting,batchSize=batchSize,memoryLimit=memoryLimit,report=report)
  } else p <- newdata
  cols <- which(grepl('id_([[:digit:]]+)__sp',names(p)))
  if (!length(cols)) stop('newdata must contain the predictors or named model predictions.')
  available <- .getID_From_ModelNames(names(p)[cols])
  if (anyDuplicated(available)) stop('Duplicate model IDs in the supplied predictions.')
  j <- cols[match(s$id,available)]
  if (anyNA(j)) warning('Selected models without a prediction are excluded from the ensemble.')
  out <- list()
  one <- length(s$.species)==1 && length(s$method)==1
  checkScale <- any(!s$method %in% c('pa','entropy'))
  for (sp in s$.species) {
    keep <- which(s$mi$species == sp & !is.na(j))
    if (length(keep) < 2) {
      warning(paste('Too few predictions for',sp))
      next
    }
    mi <- s$mi[keep,,drop=FALSE]
    ids <- mi$modelID
    if (checkScale && 'mahal.dismo' %in% mi$method && length(unique(mi$method))>1L) {
      for (id in ids[mi$method=='mahal.dismo']) {
        fit <- try(getModelObject(x,id=id),silent=TRUE)
        if (!identical(attr(fit,'sdmScore',exact=TRUE),'chisq')) {
          warning('Native mahal.dismo scores can be negative and use a different scale from probabilities. ',
                  'Check the scales before combining methods or refit with score="chisq".',call.=FALSE)
          checkScale <- FALSE
          break
        }
      }
    }
    if (spatial) a <- p[[j[keep]]]
    else if (length(keep)==ncol(p) && identical(j[keep],seq_len(ncol(p)))) a <- p
    else a <- p[,j[keep],drop=FALSE]
    binary <- x@setting@distribution[[sp]] %in% c('binomial','bernoulli','bernouli')
    if (!binary && any(s$method %in% c('pa','entropy'))) stop('Classification requires a binomial response.')

    weight <- threshold <- NULL
    if (any(s$method %in% c('weighted','mean-weighted','median-weighted'))) {
      if (is.null(s$weight)) {
        stat <- s$stat
        if (is.null(stat)) stat <- if (binary) 'AUC' else 'RMSE'
        weight <- .getWeights(x,mi,s$wtest,ids,stat,s$opt)
        if (stat %in% c('Deviance','RMSE','MAE')) {
          w <- max(weight)
          if (w == 0) weight <- rep(1,length(weight))
          else weight <- (w + 0.01*w) - weight
        }
      } else weight <- s$weight[keep]
      weight <- .ensembleWeights(weight,s$.power)
    }
    if (any(s$method %in% c('pa','entropy'))) threshold <- .getWeights(x,mi,s$wtest,ids,'threshold',s$opt)

    # Save the first-stage result only while another requested statistic
    # needs it. Never share summaries between species or ensemble calls.
    grouped <- c('mean-weighted','mean-unweighted','median-weighted','median-unweighted')
    summaries <- list()
    if (any(s$method %in% grouped)) {
      index <- match(mi$method,unique(mi$method))
      if (any(s$method %in% c('mean-weighted','median-weighted'))) {
        v <- tapply(weight,index,mean)
        groupWeight <- as.numeric(v/sum(v))
      }
    }
    methods <- unique(s$method)
    for (i in seq_along(methods)) {
      method <- methods[i]
      last <- method
      data <- a
      w <- NULL
      if (method == 'weighted') w <- weight
      else if (method %in% c('pa','entropy')) w <- threshold
      else if (method %in% grouped) {
        fun <- if (method %in% c('mean-weighted','mean-unweighted')) 'mean' else 'median'
        last <- 'unweighted'
        if (method %in% c('mean-weighted','median-weighted')) {
          w <- groupWeight
          last <- 'weighted'
        }
        if (spatial && last=='weighted' && length(w)==1L) {
          last <- if (fun=='mean') 'unweighted' else 'median'
        } else if (!is.null(summaries[[fun]])) {
          data <- summaries[[fun]]
          summaries[[fun]] <- NULL
        } else {
          data <- .ensembleGroups(a,index,fun)
          if (any(startsWith(methods[-seq_len(i)],paste0(fun,'-')))) summaries[[fun]] <- data
        }
      }

      if (one) nm <- paste0('ensemble_',method)
      else nm <- paste0('ensemble_',sp,'_',method)
      if (spatial) {
        if (one && nzchar(filename)) z <- .getEnsembleR(data,w,s$.alpha,last,filename,overwrite,...)
        else z <- .getEnsembleR(data,w,s$.alpha,last)
        names(z) <- nm
        out[[nm]] <- z
      } else {
        z <- .getEnsembleDF(data,w,s$.alpha,last)
        if (method == 'ci') {
          for (n in names(z)) out[[paste0('ensemble_',sp,'_',n)]] <- z[[n]]
        } else out[[nm]] <- z
      }
    }
  }
  if (!length(out)) stop('At least two model predictions for one species are required.')
  if (spatial) {
    if (one) return(out[[1]])
    z <- do.call(c,unname(out))
    if (nzchar(filename)) z <- writeRaster(z,filename,overwrite=overwrite,...)
  } else {
    z <- as.data.frame(out,check.names=FALSE)
    if (nzchar(filename)) write.csv(z,filename,row.names=FALSE)
  }
  z
}

setMethod('ensemble', signature(x='sdmModels',newdata='Raster'),
          function(x,newdata,filename,setting,overwrite=FALSE,pFilename="",...) {
            z <- .ensemble(x,rast(newdata),filename,setting,overwrite,pFilename,...)
            as(z,'Raster')
          }
)

setMethod('ensemble', signature(x='sdmModels',newdata='data.frame'),
          function(x,newdata,filename,setting,overwrite=FALSE,pFilename="",...) {
            .ensemble(x,newdata,filename,setting,overwrite,pFilename,...)
          }
)

setMethod('ensemble', signature(x='sdmModels',newdata='SpatRaster'),
          function(x,newdata,filename,setting,overwrite=FALSE,pFilename="",...) {
            .ensemble(x,newdata,filename,setting,overwrite,pFilename,...)
          }
)
