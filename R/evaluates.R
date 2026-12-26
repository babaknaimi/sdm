# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 3.4
# Licence GPL v3
#--------



.statFix <- function(x) {
  if (is.numeric(x)) {
    x <- ifelse(x > 17,17,x)
    x <- ifelse(x < 1,1,x)
    x <- unique(x)
    x <- c('sensitivity','specificity','TSS','MCC','F1','Kappa','NMI','phi','ppv','npv','ccr','mcr','or','ommission','commission','predicted.prevalence')[x]
  } else {
    x <- tolower(x)
    for (i in seq_along(x)) {
      if (any(!is.na(pmatch(c("se"),x[i])))) x[i] <- 'sensitivity'
      else if (any(!is.na(pmatch(c("sp"),x[i])))) x[i] <- 'specificity'
      else if (any(!is.na(pmatch(c("ts"),x[i])))) x[i] <- 'TSS'
      else if (any(!is.na(pmatch(c("ka"),x[i])))) x[i] <- 'kappa'
      else if (any(!is.na(pmatch(c("nm"),x[i])))) x[i] <- 'NMI'
      else if (any(!is.na(pmatch(c("pp"),x[i])))) x[i] <- 'ppv'
      else if (any(!is.na(pmatch(c("np"),x[i])))) x[i] <- 'npv'
      else if (any(!is.na(pmatch(c("ccr"),x[i])))) x[i] <- 'ccr'
      else if (any(!is.na(pmatch(c("mcr"),x[i])))) x[i] <- 'mcr'
      else if (any(!is.na(pmatch(c("mcc"),x[i])))) x[i] <- 'MCC'
      else if (any(!is.na(pmatch(c("f1"),x[i])))) x[i] <- 'F1'
      else if (any(!is.na(pmatch(c("or"),x[i])))) x[i] <- 'or'
      else if (any(!is.na(pmatch(c("om"),x[i])))) x[i] <- 'ommission'
      else if (any(!is.na(pmatch(c("com"),x[i])))) x[i] <- 'commission'
      else if (any(!is.na(pmatch(c("pr"),x[i])))) x[i] <- 'predicted.prevalence'
      else if (any(!is.na(pmatch(c("ph"),x[i])))) x[i] <- 'phi'
    }
    x <- unique(x)
    w <- which(x %in% c('sensitivity','specificity','TSS','MCC','F1','Kappa','NMI','phi','ppv','npv','ccr','mcr','or','ommission','commission','predicted.prevalence'))
    x <- x[w]
  }
  x
}


# Count scores strictly below each cutoff. Ties belong to the positive class.
# Sorting the scores within each class also handles arbitrary quantile cutoffs.
.thresholdCounts <- function(o,p,th) {
  below <- function(x) {
    missing <- sum(is.na(x))
    # Products of counts in MCC and Kappa can exceed the integer range.
    n <- as.double(missing) + findInterval(th,sort(x),left.open=TRUE)
    # With no presences the quantiles are NA and no prediction passes.
    n[is.na(th)] <- length(x)
    n
  }
  pos <- p[which(o==1)]
  neg <- p[which(o==0)]
  FN <- below(pos)
  TN <- below(neg)
  list(TP=length(pos)-FN,FP=length(neg)-TN,TN=TN,FN=FN)
}
#---------
.thresholdStats <- function(o,p,th) {
  x <- .thresholdCounts(o,p,th)
  .evaluateCounts(x$TP,x$FP,x$TN,x$FN)
}
#---------
.threshold <- function(o,p,th,stat=0) {
  if (missing(th)) th <- sort(unique(p))
  else th <- sort(unique(th))
  e <- matrix(nrow=length(th),ncol=18)
  colnames(e) <- c('threshold','sensitivity','specificity','TSS','MCC','F1','Kappa','NMI','phi','ppv','npv','ccr',
                   'mcr','or','ommission','commission','prevalence','obsPrevalence')
  
  e[,1] <- th
  q <- quantile(p[which(o==1)],probs=c(0.1,0.05,0.01,0),na.rm=TRUE)
  scores <- .thresholdStats(o,p,c(th,q))
  e[,2:18] <- scores[seq_along(th),,drop=FALSE]
  
  w <- which(is.na(e[,"ppv"]) | is.na(e[,'npv']))
  if (length(w) > 0) e <- e[-w,,drop=FALSE]
  
  # 1: Se=SP
  w1 <- which.min(abs(e[,"sensitivity"] - e[,"specificity"]))
  # 2: Max(Se+Sp)
  w2 <- which.max(e[,"sensitivity"]+e[,"specificity"])
  # 3: Min.cost:
  w3 <- which.min((1 - e[,"sensitivity"])*e[,"prevalence"] + (1 - e[,"specificity"] )*(1 - e[,"prevalence"]))
  # 4: ROC:
  w4 <- which.min(((1 - e[,"sensitivity"])^2) + ((e[,"specificity"] -1)^2))
  # 5: Max(Kappa):
  w5 <- which.max(e[,"Kappa"])
  # 6: Max(npv+ppv) 
  w6 <- which.max(e[,"ppv"] + e[,"npv"])
  # 7: ppv=npv
  w7 <- which.min(abs(e[,"ppv"] - e[,"npv"]))
  # 8: Max(NMI):
  w8 <- which.max(e[,"NMI"])
  # 9: Max(CCR):
  w9 <- which.max(e[,"ccr"])
  # 10: PredictedPrevalence=ObservedPrevalence
  w10 <- which.min(abs(e[,"prevalence"] - e[,"obsPrevalence"]))
  # 11: Fixed_sensitivity:
  #w11 <- which.min(e[,"sensitivity"] > se)
  # Max(MCC):
  w11 <- which.max(e[,"MCC"])
  
  e2 <-matrix(nrow=length(q),ncol=18)
  colnames(e2) <- c('threshold','sensitivity','specificity','TSS','MCC','F1','Kappa','NMI','phi','ppv','npv','ccr',
                    'mcr','or','ommission','commission','prevalence','obsPrevalence')
  e2[,1] <- q
  e2[,2:18] <- scores[length(th)+seq_along(q),,drop=FALSE]
  
  th.criteria <- c("sp=se","max(se+sp)","min(cost)","minROCdist","max(kappa)","max(ppv+npv)","ppv=npv","max(NMI)","max(ccr)","prevalence","max(MCC)","P10","P5","P1","P0")
  
  # Retain row positions when an optimum is undefined, e.g. constant predictions.
  ix <- vapply(list(w1,w2,w3,w4,w5,w6,w7,w8,w9,w10,w11),function(i) i[1],integer(1))
  th <- e[ix,unique(c(1,stat+1)),drop=FALSE]
  th2 <- e2[,unique(c(1,stat+1)),drop=FALSE]
  data.frame(criteria=th.criteria,round(rbind(th,th2),5))
}


.getEvalThresholds <- function(o,p,stat) {
  th <- sort(unique(p))
  e <- matrix(nrow=length(th),ncol=2)
  colnames(e) <- c('threshold',stat)
  
  e[,1] <- th
  z <- .thresholdStats(o,p,th)
  j <- match(stat,colnames(z))
  if (!is.na(j)) e[,2] <- z[,j]
  if (stat == 'ppv' | stat == 'npv') e <- e[which(!is.na(e[,stat])),]
  e
}


#-----------------
#######################

.occurrence <- function(x) {
  if (is.logical(x)) {
    xx <- rep(0,length(x))
    xx[which(x)] <- 1
    return(xx)
  } else if (is.character(x) | is.factor(x)) {
    return(as.numeric(as.character(x)))
  } else return(x)
}
#--------
.deviance_binomial <- function(obs,pr,w=NULL) {
  pr <- ifelse(pr <= 0,0.001,pr)
  pr <- ifelse(pr >= 1,0.999,pr)
  o <- log( pr*obs + (1-pr)*(1-obs) )
  o <- o[o != -Inf]
  if (!is.null(w) && length(w) == length(o)) {
    w <- w / sum(w,na.rm=FALSE)
    o <- o * w
  }
  (-2 * sum(o)) / length(o)
}
#-------
.deviance_poisson <- function(obs,pr,w=NULL) {
  if (length(obs) != length(pr)) stop('observed and predicted vectors should have the same length')
  if (any(!is.finite(obs) | obs < 0)) stop('Poisson observations must be finite and non-negative.')
  if (any(!is.finite(pr) | pr < 0)) {
    warning('Poisson deviance is undefined for negative or non-finite predicted means.')
    return(NA_real_)
  }
  # Zero observations contribute 2 * pr. Positive observations at pr=0 give Inf.
  o <- pr - obs
  w1 <- which(obs > 0)
  o[w1] <- o[w1] + obs[w1] * log(obs[w1]/pr[w1])
  if (!is.null(w)) return(2 * stats::weighted.mean(o,w))
  2 * mean(o)
}
#---------
.deviance_gaussian <- function(obs,pr,w=NULL) {
  o <- (obs - pr) * (obs - pr)
  if (!is.null(w) && length(w) == length(o)) {
    w <- w / sum(w,na.rm=FALSE)
    o <- o * w
  }
  sum(o) / length(o)
}
#----------

.deviance_laplace <- function(obs,pr,w=NULL) {
  o <- abs(obs - pr)
  if (!is.null(w) && length(w) == length(o)) {
    w <- w / sum(w,na.rm=FALSE)
    o <- o * w
  }
  sum(o) / length(o)
}
#------------
.cmx <- function(o,p) {
  cmx<-matrix(nrow=2,ncol=2)
  colnames(cmx) <- rownames(cmx) <- c('P','A')
  cmx[1,1] <- length(which(o == 1 & p == 1))
  cmx[2,2] <- length(which(o == 0 & p == 0))
  cmx[1,2] <- length(which(o == 0 & p == 1))
  cmx[2,1] <- length(which(o == 1 & p == 0))
  cmx[] <- as.numeric(cmx)
  cmx
}
#-------------

.evaluate.cmx <- function(cmx) {
  .evaluateCounts(cmx[1,1],cmx[1,2],cmx[2,2],cmx[2,1])[1,]
}
#---------
.evaluateCounts <- function(TP,FP,TN,FN) {
  N <- TP + FP + TN + FN
  prev <- (TP+FN) / N
  pred.prev <- (TP + FP) / N
  ccr <- (TP + TN) / N
  sens <- TP / (TP + FN)
  spec <- TN / (FP + TN)
  ppv <- TP / (TP + FP)
  npv <- TN / (TN + FN)
  or <- (TP * TN) / (FP * FN)
  commission = FP/(FP + TN)
  ommission = FN/(TP + FN)
  mcr = (FP + FN) / N
  phi <- (TP*TN - FP*FN)/(sqrt((TP+FN)*(TN+FP)*(TP+FP)*(TN+FN)))
  
  Kappa <- ((TN + TP) - ((((TP + FN)*(TP + FP)) + ((FP + TN)*(FN + TN))) /N)) / 
    (N-((((TP+FN)*(TP+FP))+((FP+TN)*(FN+TN)))/N))
  
  mcc <- ((TP * TN) - (FP * FN)) / sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  f1s <- (2 * TP) / ((2*TP) + FP + FN)
  # Preserve the zero correction and summation order of the 2 by 2 table.
  entropy <- function(x) {
    x[x==0] <- 0.00001
    rowSums(x*log(x))
  }
  v <- entropy(cbind(TP,FN,FP,TN))
  pp <- entropy(cbind(TP+FP,FN+TN))
  op <- entropy(cbind(TP+FN,FP+TN))
  NMI <- 1-((-v+pp)/(N*log(N)-op))
  TSS <- sens+spec-1
  
  return(round(cbind(sensitivity=sens,specificity=spec,TSS=TSS,MCC=mcc,F1=f1s,Kappa=Kappa,NMI=NMI,phi=phi,ppv=ppv,npv=npv,ccr=ccr,
                 mcr=mcr,or=or,ommission=ommission,commission=commission,predicted.prevalence=pred.prev,prevalence=prev),4))
}
#---- 
#-----------
.auc <- function(o,p) {
  # Use the same complete pairs for the rank sum and the denominator.
  w1 <- which(o == 1 & !is.na(p))
  w0 <- which(o == 0 & !is.na(p))
  if (!length(w1) || !length(w0)) return(NA_real_)
  n <- as.double(length(w1))
  r <- rank(p[c(w1,w0)],ties.method='average')
  u <- sum(r[seq_along(w1)]) - n*(n+1)/2
  round(u/(as.double(length(w1))*length(w0)),3)
}
#-----

.cor <- function(o,p,method='pearson') {
  if (length(o) < 2 || all(o == o[1]) || all(p == p[1])) return(NA_real_)
  co <- try(cor(p, o, method=method), silent = TRUE)
  co.t <- try(cor.test(p, o, method=method), silent = TRUE)
  if (!inherits(co,"try-error")) {
    co <- round(co,3)
    if (!inherits(co.t,"try-error")) return(c(cor=co,p.value=co.t$p.value))
    else return(co)
  } else return(as.numeric(NA))
}
#-------
.rmse <- function(o,p) {
  o <- o - p
  sqrt(mean(o * o))
}

.mae <- function(o,p) {
  o <- o - p
  mean(abs(o))
}
#-----------


# computation part of CBI (continuous boyce index):
.cbi <- function(x,pr,wi,wh,method='spearman') {
  
  .nx <- length(x) # number of presence points
  .ny <- length(pr) # number of background points
  
  Fi <- rep(NA,length(wi))
  
  for (i in seq_along(wi)) {
    pi <- sum(as.numeric(x >= wi[i] & x <= wh[i])) / .nx
    ei <- sum(as.numeric(pr >= wi[i] & pr <= wh[i])) / .ny
    Fi[i] <- pi / ei
  }
  #-------
  .msuit <- (wi + wh) / 2 # mean suitability for each bin!
  
  
  .keep <- which(Fi != "NaN" & !is.na(Fi) & !is.infinite(Fi))
  #Fi <- Fi[.keep]
  .keep <- .keep[which(Fi[.keep] != c(Fi[.keep][-1],TRUE))]
  .stat <- NA_real_
  if (length(.keep) > 1) .stat <- cor(.msuit[.keep],Fi[.keep],method=method,use='complete.obs')
  
  list(CBI=.stat,Fi=Fi[.keep],suitability=.msuit)
}
#-----------
.boyce <- function(obs, pr, win=NULL,n=101,method='spearman') {
  # continuous boyce index
  # obs: presence-background data (background should represent the whole study area)
  # pr: predicted suitability corresponding to obs
  # win: windows width (default: NULL -> 10% of range)
  # n: number of bins (default: 101 )
  # correlation method (default: "spearman")
  #-------------
  
  
  if (length(obs) != length(pr)) stop('lengths of obs and pr are not the same!')
  
  if (length(which(pr > 0 & pr < 1)) == 0) stop('"pr" should be a vector of predicted probabilities!')
  
  
  
  .min <- min(pr,na.rm = TRUE)
  .max <- max(pr, na.rm = TRUE)
  
  if (is.null(win)) {
    win <- (.max - .min) / 10
  }
  #------
  if (length(win) > 1 || win > 0.9 || win < 0) {
    win <- (.max - .min) / 10
    warning(paste0('the selected value for "win" seems not reasonable and it is ignored; default (',round(win,4),') is replaced!'))
  }
  #--------
  wi <- seq(.min, .max - win, length.out = n)
  wh <- wi + win
  #----------------
  .x <- pr[obs == 1] # probability of presence locations
  
  .cbi(.x,pr,wi,wh,method=method)
}



#-----------
# 
# if (!isGeneric("sdmEvaluate")) {
#   setGeneric("sdmEvaluate", function(data,model,...)
#     standardGeneric("sdmEvaluate"))
# }  
# 
# 
# setMethod('sdmEvaluate', signature(model='sdmModel'),
#           function(data, model,...) {
#             #
#           }
# )


.evaluate.binomial <- function(o,p) {
  e <- new('sdmEvaluate')
  e@observed <- o
  e@predicted <- p
  e@statistics[['Prevalence']] <- round(length(which(o == 1)) / length(o),3)
  e@statistics[['AUC']] <- .auc(o,p)
  e@statistics[['cBoyce']] <- if (any(p>0 & p<1) && any(o==1) && !all(p==p[1])) .boyce(o,p)$CBI else NA_real_
  e@statistics[['COR']] <- .cor(o,p)
  e@statistics[['Deviance']] <- .deviance_binomial(o,p)
  e@threshold_based <- .threshold(o,p,stat = c(1:12,14:16))
  e
}
#-------

.evaluate.numerical <- function(o,p,distribution='gaussian') {
  e <- new('sdmEvaluate')
  e@observed <- o
  e@predicted <- p
  e@statistics[['COR']] <- .cor(o,p)
  if (distribution %in% c('gaussian','normal')) e@statistics[['Deviance']] <- .deviance_gaussian(o,p)
  else if (distribution == 'poisson') e@statistics[['Deviance']] <- .deviance_poisson(o,p)
  else if (distribution == 'laplase') e@statistics[['Deviance']] <- .deviance_laplace(o,p)
  e@statistics[['RMSE']] <- .rmse(o,p)
  e@statistics[['MAE']] <- .mae(o,p)
  e
}
#--------

#--------
if (!isGeneric("evaluates")) {
  setGeneric("evaluates", function(x,p,...)
    standardGeneric("evaluates"))
}  

setMethod('evaluates', signature(x='vector',p='vector'),
          function(x, p,distribution) {
            if (length(x) != length(p)) stop('observed and predicted vectors should have the same length')
            w <- which(!is.na(x) & !is.na(p))
            if (!length(w)) stop('No complete observation and prediction pairs.')
            p <- p[w]
            x <- x[w]
            if (missing(distribution) || is.null(distribution)) {
              if (.isBinomial(x)) distribution <- 'binomial'
              else {
                if (all(x >= 0 & x == round(x))) distribution <- 'poisson'
                else distribution <- 'gaussian'
              }
            }
            
            if (distribution %in% c('binomial','bernouli')) {
              x <- .occurrence(x)
              .evaluate.binomial(x,p)
            } else {
              .evaluate.numerical(x,p,distribution = distribution)
            }
          }
)


.evaluationPartition <- function(mi,wtest=NULL) {
  groups <- c('training','test.dep','test.indep')
  if (!is.null(wtest)) {
    if (is.numeric(wtest) && all(wtest %in% 1:3)) wtest <- groups[wtest]
    if (!is.character(wtest) || length(wtest)!=1L) stop('Select one evaluation partition.')
    if (is.na(wtest)) stop('Unknown evaluation partition.')
    wtest <- tolower(wtest)
    if (wtest=='dep') wtest <- 'test.dep'
    if (wtest=='indep') wtest <- 'test.indep'
    groups <- groups[pmatch(wtest,groups)]
    if (is.na(groups)) stop('Unknown evaluation partition.')
  }
  selected <- rep(NA_character_,nrow(mi))
  for (g in groups) selected[which(mi[[g]])] <- g
  if (anyNA(selected)) warning(paste('No requested evaluation for model ID',
                                   paste(mi$modelID[is.na(selected)],collapse=', ')),call.=FALSE)
  selected
}
#---------
.extractEvaluation <- function(x,id,wtest=NULL,stat=NULL,opt=NULL) {
  mi <- x@run.info
  mi <- mi[mi$success,]
  if (missing(id) || is.null(id)) id <- mi$modelID
  mi <- mi[mi$modelID %in% id,,drop=FALSE]
  mi$partition <- .evaluationPartition(mi,wtest)
  mi <- mi[!is.na(mi$partition),,drop=FALSE]
  if (!nrow(mi)) return(list())
  sp <- as.character(mi$species)
  dist <- x@setting@distribution[sp]
  s1 <- s2 <- default <- NULL
  if (any(dist == 'binomial')) {
    s1 <- c('AUC','cBoyce','COR','Deviance','obs.prevalence')
    s2 <- c('threshold','sensitivity','specificity','TSS','MCC','F1','Kappa','NMI','phi','ppv','npv','ccr','mcr','ommission', 'commission', 'prevalence')
    default <- c('AUC','cBoyce','COR','Deviance','TSS','MCC','F1')
  }
  if (any(dist != 'binomial')) {
    numeric.stats <- c('RMSE','COR','MAE','Deviance')
    s1 <- union(s1,numeric.stats)
    default <- union(default,numeric.stats)
  }
  if (!is.null(stat)) {
    stat <- .pmatch(stat,c(s1,s2))
    stat <- stat[!is.na(stat)]
  }
  if (!length(stat)) stat <- default

  s1 <- stat[stat %in% s1]
  if (length(s1) == 0) s1 <- NULL
  else if ('obs.prevalence' %in% s1) s1[s1 == 'obs.prevalence'] <- 'Prevalence'
  
  if (!is.null(s2)) {
    s2 <- stat[stat %in% s2]
    if (length(s2) == 0) s2 <- NULL
  }
  
  th.criteria <- c("sp=se","max(se+sp)","min(cost)","minROCdist","max(kappa)","max(ppv+npv)","ppv=npv","max(NMI)","max(ccr)","prevalence","max(MCC)","P10","P5","P1","P0")
  if (!is.null(opt)) {
    if (is.numeric(opt)) {
      if (!opt %in% 1:15) {
        opt <- 2
        warning('opt (the criteria for optimum threshold) should be a number between 1:15; opt=2 is considered (i.e., max(se+sp))')
      }
    } else {
      opt <- .pmatch(opt,th.criteria)
      opt <- opt[!is.na(opt)]
      if (length(opt) == 0) {
        warning('opt (the criteria for optimum threshold) is not understood! max(se+sp) is considered...')
        opt <- 2
      } else {
        opt <- opt[1]
        opt <- which(th.criteria == opt)
      }
    } 
  } else opt <- 2
  
  id <- as.character(mi$modelID)
  rownames(mi) <- id
  
  for (i in c(2,3,4)) mi[,i] <- as.character(mi[,i])
  
  o <- list()
  names(s1) <- s1
  names(s2) <- s2
  
  for (i in id) {
    sp <- mi[i,2]
    mo <- mi[i,3]
    r <- mi[i,4]
    ev <- x@models[[sp]][[mo]][[i]]@evaluation[[mi[i,'partition']]]
    if (!is.null(s1)) {
      o[[i]] <- lapply(s1,function(j) {
        if (is.null(ev@statistics[[j]])) NA_real_ else ev@statistics[[j]][[1]]
      })
    }
    if (!is.null(s2)) {
      o[[i]] <- c(o[[i]],lapply(s2,function(j) {
        if (x@setting@distribution[[sp]] == 'binomial') ev@threshold_based[opt,j] else NA_real_
      }))
    }
  }
  o
}

._getPerformance <- function(x,id,wtest=NULL,s1=NULL,s2=NULL,opt=2) {
  #internal function: given the exact parameters, the stat values are extracted from a model
  
  mi <- x@run.info
  w <- mi$modelID %in% id
  mi <- mi[w,]
  
  id <- as.character(mi$modelID)
  rownames(mi) <- id
  
  mi$partition <- .evaluationPartition(mi,wtest)
  for (i in c(2,3,4)) mi[,i] <- as.character(mi[,i])
  
  o <- list()
  names(s1) <- s1
  names(s2) <- s2
  
  ws <- vector('list',length(c(s1,s2))) # for the case of NA in the evaluation
  names(ws) <- c(s1,s2)
  ws[] <- NA
  for (i in id) {
    sp <- mi[i,2]
    mo <- mi[i,3]
    wtest <- mi[i,'partition']
    if (!is.na(wtest) && !is.null(x@models[[sp]][[mo]][[i]]@evaluation[[wtest]])) {
      if (!is.null(s1)) {
        o[[i]] <- lapply(s1,function(j) x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@statistics[[j]][[1]])
      }
      if (!is.null(s2)) {
        o[[i]] <- c(o[[i]],lapply(s2,function(j) x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@threshold_based[opt,j]))
      }
    } else {
      o[[i]] <- c(o[[i]],ws)
    }
  }
  o
}
###############
.getEvalTable <- function(x,id,wtest,stat=NULL) {
  # This is to get evaluation table for a single model!
  # stat can be 1 (threshold-independent) OR 2 (threshold-dependent)
  mi <- x@run.info
  w <- which(mi$modelID == id)
  if (length(w) == 1) {
    
    wtest <- .evaluationPartition(mi[w,,drop=FALSE],wtest)
    if (is.na(wtest)) return(NULL)
    sp <- as.character(mi$species)[w]
    mo <- as.character(mi$method)[w]
    i <- as.character(mi$modelID)[w]
    if (is.null(stat)) list(threhsold_independent=x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@statistics,
           threshold_based=x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@threshold_based)
    else if (stat == 1) x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@statistics
    else if (stat == 2) x@models[[sp]][[mo]][[i]]@evaluation[[wtest]]@threshold_based
    
  } 
  
}

#--------
if (!isGeneric("getEvaluation")) {
  setGeneric("getEvaluation", function(x,id,wtest,stat,opt,...)
    standardGeneric("getEvaluation"))
}  

setMethod('getEvaluation', signature(x='sdmModels'),
          function(x, id, wtest,stat,opt,...) {
            if (missing(id)) id <- NULL
            .checkRangerScores(x,id)
            if (missing(wtest)) wtest <- NULL
            if (missing(stat)) stat <- NULL
            if (missing(opt)) opt <- 2
            
            if (!is.null(id) && length(id) == 1 && length(stat) && all(stat %in% 1:2)) {
              .getEvalTable(x,id = id,wtest=wtest,stat=stat)
            } else {
              e <- .extractEvaluation(x,id=id,wtest=wtest,stat=stat,opt=opt)
              if (length(e) > 0) {
                stat <- names(e[[1]])
                o <- data.frame(matrix(ncol=length(stat)+1,nrow=length(e)))
                colnames(o) <- c('modelID',stat)
                if (length(stat) > 1) o[,2:ncol(o)] <- t(sapply(e,function(x) unlist(x)))
                else o[,2] <- sapply(e,function(x) unlist(x))
                o[,1] <- as.numeric(names(e))
                o
              } else stop('No evaluation results for the specified models!')
            }
          }
)
#--------------------------------
# evaluation of predicted raster (e.g., ensemble) dataset:
setMethod('evaluates', signature(x='sdmdata',p='RasterLayer'),
          function(x, p,distribution,wtest=NULL,...) {
            if (is.null(x@info) || is.null(x@info@coords)) stop('sdmdata object does not contain spatial coordintes!')
            
            if (missing(wtest)) wtest <- NULL
            
            if ('test' %in% .getGroupNames(x,levels=TRUE)) {
              if (!is.null(wtest)) {
                if (wtest %in% c('test','test.indep','test.dep')) d <- .getDataFrame(x,grp='test',...)
                else if (wtest %in% c('train','training')) d <- .getDataFrame(x,grp='train',...)
                else {
                  warning('"test" is considered for wtest (it should be either "train" or "test")...!')
                  d <- .getDataFrame(x,grp='test',...)
                } 
              } else d <- .getDataFrame(x,grp='test',...)
            } else d <- .getDataFrame(x,...)
            #--------
            if (length(x@species.names) > 1) {
              sp <- list(...)[['sp']]
              if (is.null(sp)) w <- which(x@species.names %in% colnames(d))
              else if (is.numeric(sp)) w <- sp
              else w <- match(sp,x@species.names)
              if (length(w) > 1) {
                stop('sdmdata object has multiple species. specify the name of species through the sp argument...')
              }
               spn <- x@species.names[w] 
            } else spn <- x@species.names
            
            if (missing(distribution)) distribution <- .getSpeciesDistribution(x,spn)[[1]]
            o <- d[,spn]
            p <- extract(p,d[,colnames(coords(x))])
            
            evaluates(o, p, distribution = distribution)
          }
)
#----
setMethod('evaluates', signature(x='sdmdata',p='SpatRaster'),
          function(x, p,distribution,wtest=NULL,...) {
            if (is.null(x@info) || is.null(x@info@coords)) stop('sdmdata object does not contain spatial coordintes!')
            
            
            if (missing(wtest)) wtest <- NULL
            
            if ('test' %in% .getGroupNames(x,levels=TRUE)) {
              if (!is.null(wtest)) {
                if (wtest %in% c('test','test.indep','test.dep')) d <- .getDataFrame(x,grp='test',...)
                else if (wtest %in% c('train','training')) d <- .getDataFrame(x,grp='train',...)
                else {
                  warning('"test" is considered for wtest (it should be either "train" or "test")...!')
                  d <- .getDataFrame(x,grp='test',...)
                } 
              } else d <- .getDataFrame(x,grp='test',...)
            } else d <- .getDataFrame(x,...)
            #--------
            if (length(x@species.names) > 1) {
              sp <- list(...)[['sp']]
              if (is.null(sp)) w <- which(x@species.names %in% colnames(d))
              else if (is.numeric(sp)) w <- sp
              else w <- match(sp,x@species.names)
              if (length(w) > 1) {
                stop('sdmdata object has multiple species. specify the name of species through the sp argument...')
              }
              spn <- x@species.names[w] 
            } else spn <- x@species.names
            
            if (missing(distribution)) distribution <- .getSpeciesDistribution(x,spn)[[1]]
            o <- d[,spn]
            p <- extract(p,d[,colnames(coords(x))],ID=FALSE)[,1]
            
            evaluates(o, p, distribution = distribution)
          }
)
#------------
setMethod('evaluates', signature(x='sdmModels',p='SpatRaster'),
          function(x, p,distribution,wtest=NULL,...) {
            
            if (missing(wtest)) wtest <- NULL
            
            if (missing(distribution)) {
              sp <- list(...)[['sp']]
              if (is.null(sp)) sp <- 1
              distribution <- x@setting@distribution[[sp]]
            }
            evaluates(x@data,p,distribution=distribution,wtest=wtest,...)
          }
)

#-------------
.ensembleFrame <- function(x,n,ids,wtest) {
  if (is.null(wtest)) {
    if ('test' %in% .getGroupNames(x@data,levels=TRUE)) wtest <- 'test.indep'
    else wtest <- 'training'
  }
  if (wtest %in% c('test','test.indep')) {
    if (!'test' %in% .getGroupNames(x@data,levels=TRUE)) stop('No independent test data.')
    d <- as.data.frame(x@data,sp=n,grp='test')
  } else if (wtest %in% c('train','training','test.dep')) {
    d <- as.data.frame(x@data,sp=n,grp='train')
    if (wtest=='test.dep') {
      # A common held-out sample exists only for a single partition.
      rows <- getReplication(x,id=ids,index=TRUE,test=TRUE)
      d <- d[rows,,drop=FALSE]
    }
  } else stop('wtest must be training, test.dep or test.indep.')
  d
}
#-------------
setMethod('evaluates', signature(x='sdmModels',p='missing'),
          function(x, p,distribution,wtest=NULL,species=NULL,...) {
            
            if (missing(wtest)) wtest <- NULL
            
            
            if (missing(species)) species <- NULL
            
            
            n <- x@data@species.names
            
            if (length(n) > 1) {
              if (is.null(species)) {
                warning('multiple species are available in the model and the species is not specified in the "species" argument. The first species is considered!')
                n <- n[1]
              } else {
                if (length(species) > 1) stop('only one species should be specified in the "species" argument!')
                else {
                  if (is.numeric(species)) {
                    if (length(n) < species) stop('The specified species is not available (species argument)!')
                    else n <- n[species]
                  } else if (is.character(species)) {
                    w <- which(n == species)
                    if (length(w) == 1) n <- n[w]
                    else stop('The specified species (in the "species" argument) is not available!')
                  } else stop('"species" should be a character or numeric!')
                }
              }
            }
            #---------
            if (missing(distribution)) distribution <- x@setting@distribution[[n]]
            args <- list(...)
            if (is.null(args$setting)) args$setting <- list(method='weighted')
            ids <- getModelId(x,species=n,success=TRUE)
            if (!is.null(args$setting$id)) ids <- intersect(args$setting$id,ids)
            args$setting$id <- ids
            d <- .ensembleFrame(x,n,ids,wtest)
            obs <- d[,n]
            en <- do.call(ensemble,c(list(x=x,newdata=d),args))
            if (ncol(en) != 1L) stop('Select a single ensemble method for evaluation.')
            en <- en[,1]
            evaluates(obs,en, distribution = distribution)
            
          }
)

#-------------

if (!isGeneric("getReplication")) {
  setGeneric("getReplication", function(x,id,replication,species,run,index=FALSE,test=TRUE)
    standardGeneric("getReplication"))
}


setMethod('getReplication', signature(x='sdmModels'), 
          function(x,id,replication=NULL,species=NULL,run=NULL,index=FALSE,test=TRUE) {
            
            if (missing(species)) species <- NULL
            if (missing(replication)) replication <- NULL
            if (missing(id)) id <- NULL
            if (missing(run)) run <- NULL
            
            if (missing(index)) index <- FALSE
            if (missing(test)) test <- TRUE
            
            mi <- .getModel.info(x,w=id,species=species,method=NULL,replication=replication,run=run)
            
            if (nrow(mi) == 0) stop('No model is selected...')
            if (all(is.na(mi$replication))) stop('There is no data partitioning (no replications...)!')
            if (length(unique(mi$species)) > 1) stop('Select a single species!')
            id <- unique(mi$replicationID)
            if (length(id) > 1 || length(unique(mi$replication)) > 1) stop('Multiple replications are selected...!')
            
            # replicationID indexes the complete list of partitions for this species.
            sp <- as.character(mi$species[1])
            .r <- x@replicates[[sp]]
            
            if (test) indx <- .r[[id]]$test
            else indx <- .r[[id]]$train
            
            if (index) {
              indx
            } else {
              .df <- as.data.frame(x@data,sp=sp,grp='train')
              # Bootstrap samples can contain repeated draws of the same row.
              if (identical(.r[[id]]$method,'bootstrap')) .df[indx,sp]
              else .df[seq_len(nrow(.df)) %in% indx,sp]
            }
          }
)

