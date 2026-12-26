# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.9
# Licence GPL v3
#-------

.getFeature.linear <- function(x) {
  x
}


.getFeature.quad <- function(x) {
  x * x
}

.getFeature.cubic <- function(x) {
  x * x * x
}

.getFeature.poly <- function(x,degree=3,raw=TRUE,coefs=NULL) {
  d <- as.data.frame(poly(x,degree=degree,raw=raw,coefs=coefs))
  colnames(d) <- paste0('poly',1:degree)
  d
}
#-----
.getFeature.poly.SpatRaster <- function(x,degree=3,raw=TRUE) {
  .xx <- values(x)
  .xf <- rast(x[[1]])
  n <- names(x)
  for (i in 1:ncol(.xx)) {
    .tmp <- .getFeature.poly(.xx[,i,drop=TRUE],degree = degree, raw = raw)
    colnames(.tmp) <- paste0(n[i],'_',colnames(.tmp))
    .p <- rast(x,nlyrs=ncol(.tmp),names=colnames(.tmp))
    .p <- setValues(.p,.tmp)
    if (hasValues(.xf)) .xf <- c(.xf,.p)
    else .xf <- .p
  }
  .xf
}
#----

.getFeature.poly.Raster <- function(x,degree=3,raw=TRUE) {
  x <- rast(x)
  .xx <- values(x)
  .xf <- rast(x[[1]])
  n <- names(x)
  for (i in 1:ncol(.xx)) {
    .tmp <- .getFeature.poly(.xx[,i,drop=TRUE],degree = degree, raw = raw)
    colnames(.tmp) <- paste0(n[i],'_',colnames(.tmp))
    .p <- rast(x,nlyrs=ncol(.tmp),names=colnames(.tmp))
    .p <- setValues(.p,.tmp)
    if (hasValues(.xf)) .xf <- c(.xf,.p)
    else .xf <- .p
  }
  as(.xf,'Raster')
}

#----
.hinge <- function(x,th,upper) {
  if (upper == th) return(ifelse(is.na(x),NA_real_,0))
  pmax(0,(x - th) / (upper - th))
}

.invhinge <- function(x,th,lower) {
  if (lower == th) return(ifelse(is.na(x),NA_real_,0))
  pmax(0,(th - x) / (th - lower))
}
#---------

.thresh <- function(x,th) {
  ifelse(x <= th,0,1)
}

#-------
.getHinge <- function(x,k,clamp=FALSE) {
  # The first and last fitted knots bound the training range.
  if (clamp) x <- pmin(pmax(x,k[1]),k[length(k)])
  h1 <- as.data.frame(lapply(k[-length(k)],function(th,x,...) {
    .hinge(x,th,k[length(k)])
  },x=x))
  colnames(h1) <- paste0('hi_',k[-length(k)])
  #----
  h2 <- as.data.frame(lapply(k[-1],function(th,x,...) {
    .invhinge(x,th,k[1])
  },x=x))
  colnames(h2) <- paste0('hd_',k[-1])
  cbind(h1,h2)
}
#-------
.getThreshold <- function(x,k) {
  # k is the sequence of knots breaks!
  t1 <- as.data.frame(lapply(k,function(th,x,...) {
    .thresh(x,th)
  },x=x))
  colnames(t1) <- paste0('thr_',k)
  
  t1
}
############
# scale of data as function factory form (works for data.frame and raster)
.getScaleFunction <- function(v,scl='minmax') {
  
  force(v)
  switch(scl,
         minmax=function(x) {
           n <- v$names
           if (inherits(x,'data.frame')) {
             
             if (!all(n %in% colnames(x))) stop('The variables required by the scale function are not available in data!')
             
             if (!any(n %in% colnames(x))) {
               warning('Some of the variables required by the scale function are not available in data (they are ignored)!')
               n <- n[n %in% colnames(x)]
             }
             
             for (nn in n) {
               x[,nn] <- (x[,nn] - v[nn,'min']) / (v[nn,'max'] - v[nn,'min'])
             }
             x 
           } else {
             
             if (!all(n %in% names(x))) stop('The variables required by the scale function are not available in data!')
             
             if (!any(n %in% names(x))) {
               warning('Some of the variables required by the scale function are not available in data (they are ignored)!')
               n <- n[n %in% names(x)]
             }
             
             for (nn in n) {
               x[[nn]] <- (x[[nn]] - v[nn,'min']) / (v[nn,'max'] - v[nn,'min'])
             }
             x
           }
           
         },
         center=function(x) {
           n <- v$names
           if (inherits(x,'data.frame')) {
             if (!all(n %in% colnames(x))) stop('The variables required by the scale function are not available in data!')
             
             if (!any(n %in% colnames(x))) {
               warning('Some of the variables required by the scale function are not available in data (they are ignored)!')
               n <- n[n %in% colnames(x)]
             }
             for (nn in n) {
               x[,nn] <- (x[,nn] - v[nn,'mean']) / v[nn,'sd']
             }
             x 
           } else {
             if (!all(n %in% names(x))) stop('The variables required by the scale function are not available in data!')
             
             if (!any(n %in% names(x))) {
               warning('Some of the variables required by the scale function are not available in data (they are ignored)!')
               n <- n[n %in% names(x)]
             }
             for (nn in n) {
               x[[nn]] <- (x[[nn]] - v[nn,'mean']) / v[nn,'sd']
             }
             x
           }
         }
  )
}
#--------
# A numeric 1 requests one component. The string "100%" requests all of them.
.pcaCount <- function(n,variance) {
  if (identical(n,'auto')) n <- 0.85
  if (is.character(n) && length(n)==1L && !is.na(n) && grepl('^[0-9.]+%$',n)) {
    n <- suppressWarnings(as.numeric(sub('%$','',n)))/100
    if (isTRUE(n==1)) return(length(variance))
    if (isTRUE(n>1)) stop('The PCA percentage cannot exceed 100%.')
  }
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) || n<=0 ||
      (n>=1 && (n!=floor(n) || n>length(variance))))
    stop('Use a valid component count, a fraction, a percentage or "auto" for n in pca().')
  if (n<1) n <- which(cumsum(variance)>=n)[1]
  as.integer(n)
}
#-------
# Keep the fitted projection, without training tables, in each saved model.
.pcaProjection <- function(.pr,.scale) {
  force(.pr)
  force(.scale)
  function(x) {
    if (!is.null(.scale)) x <- .scale(x)
    vars <- rownames(.pr$loadings)
    other <- setdiff(names(x),vars)
    if (inherits(x,'data.frame')) {
      pc <- as.data.frame(stats::predict(.pr,x))
      if (length(other)) pc <- cbind(pc,x[,other,drop=FALSE])
    } else {
      pc <- predict(x[[vars]],.pr)
      names(pc) <- colnames(.pr$loadings)
      if (length(other)) pc <- c(pc,x[[other]])
    }
    pc
  }
}
#-------
.getPCAfunction <- function(x,v,pc,.scale=NULL,method=NULL) {
  if (length(v)<2) stop('PCA requires at least 2 numeric predictors.')
  if (!is.null(.scale)) x <- .scale(x)
  # A separate scale() term can request a particular preprocessing method.
  standard <- pc@term$scale
  if (is.null(standard)) standard <- is.null(method)
  if (is.null(method)) method <- if (standard) 'standardized' else 'centered'
  else if (standard) method <- paste(method,'then standardized')
  d <- as.matrix(x[,v,drop=FALSE])
  if (any(!is.finite(d))) stop('PCA requires finite training values. Check missing data and constant scaled predictors.')
  .pr <- .pcaTableFit(d,scale=standard)
  variance <- .pr$sdev^2/sum(.pr$sdev^2)
  n <- pc@n
  # The historical default of three switches to automatic selection for two inputs.
  if (is.null(pc@term$n) && length(v)<3 && identical(n,3)) n <- 'auto'
  keep <- seq_len(.pcaCount(n,variance))
  nm <- colnames(.pr$loadings)[keep]
  if (any(nm %in% setdiff(names(x),v))) stop('Rename columns that conflict with generated PCA component names.')
  info <- list(variables=v,components=nm,scale=method,variance=sum(variance[keep]),requested=n)
  summary <- .getDataParams(as.data.frame(.pr$scores[,keep,drop=FALSE]),nf=nm)
  .pr$scores <- NULL
  .pr$loadings <- .pr$loadings[,keep,drop=FALSE]
  .pr$sdev <- .pr$sdev[keep]
  tr <- .pcaProjection(.pr,.scale)
  attr(tr,'pca') <- info
  list(transformers=tr,numeric=summary)
}
#------
.getFeature.product <- function(data) {
  x <- data[[1]]
  for (i in 2:ncol(data)) {
    x <- x * data[[i]]
  }
  x
}


#---- Linear, Quandratic, Cubic, and Polynomial:
.getFeatLQCP <- function(nv,model.terms,data) {
  .mcls <- sapply(model.terms, class)
  #----
  .featList <- list()
  
  w <- which(.mcls == '.var')
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@name)
    .featList[['linear']] <- .v[.v %in% nv]
  } else .featList[['linear']] <- NULL
  #----
  w <- which(.mcls == '.quad')
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) .featList[['quad']] <- nv
    else {
      .v <- .v[.v %in% nv]
      if (length(.v) > 0) .featList[['quad']] <- .v
    }
  }
  #---
  w <- which(.mcls == '.cubic')
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) .featList[['cubic']] <- nv
    else {
      .v <- .v[.v %in% nv]
      if (length(.v) > 0) .featList[['cubic']] <- .v
    }
  }
  #---
  w <- which(.mcls == '.poly')
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) {
      .o <- model.terms[[w[which(.v == '.')[1]]]]
      if (.o@degree >= 3) {
        .featList[['linear']] <- NULL
        if (!is.null(.featList[['quad']])) .featList <- .featList[-which(names(.featList) == 'quad')]
        if (!is.null(.featList[['cubic']])) .featList <- .featList[-which(names(.featList) == 'cubic')]
      } else if (.o@degree == 2) {
        .featList[['linear']] <- NULL
        if (!is.null(.featList[['quad']])) .featList <- .featList[-which(names(.featList) == 'quad')]
      } else if (.o@degree == 1) {
        .featList[['linear']] <- nv
        warning('The order of a polynomial function in the formula cannot be 1; linear feature(s) is considered instead!')
      }
      #----
      .featList[['poly']][['.']] <- list(x=nv,degree=.o@degree,raw=.o@raw)
    } else {
      for (n in .v) {
        if (n %in% nv) {
          .o <- model.terms[[w[which(.v == n)]]]
          
          if (.o@degree >= 3) {
            if (.o@x %in% .featList[['linear']]) .featList[['linear']] <- .excludeVector(.featList[['linear']],.o@x)
            if (.o@x %in% .featList[['quad']]) .featList[['quad']] <- .excludeVector(.featList[['quad']],.o@x)
            if (.o@x %in% .featList[['cubic']]) .featList[['cubic']] <- .excludeVector(.featList[['cubic']],.o@x)
          } else if (.o@degree == 2) {
            if (.o@x %in% .featList[['linear']]) .featList[['linear']] <- .excludeVector(.featList[['linear']],.o@x)
            if (.o@x %in% .featList[['quad']]) .featList[['quad']] <- .excludeVector(.featList[['quad']],.o@x)
          } else if (.o@degree == 1) {
            if (!.o@x %in% .featList[['linear']]) .featList[['linear']] <- c(.featList[['linear']],.o@x)
          }
          .featList[['poly']][[n]] <- list(x=.o@x,degree=.o@degree,raw=.o@raw)
        }
      }
    }
    # Keep only the coefficients needed to evaluate each fitted basis.
    for (n in names(.featList$poly)) {
      .p <- .featList$poly[[n]]
      if (!.p$raw) {
        for (j in .p$x) {
          .basis <- poly(data[[j]],degree=.p$degree,raw=FALSE)
          .featList$poly[[n]]$coefs[[j]] <- attr(.basis,'coefs')
        }
      }
    }
  }
  #----
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[.ls != '.featList']
  rm(list=.ls);rm(.ls)
  ##########
  function(x) {
    ft <- names(.featList)
    .xf <- x[,0]
    for (.type in ft) {
      if (.type == 'linear') {
        n <- .featList[[.type]]
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,x[,n])',env=environment())
        else .xf <- cbind(.xf,x[,n,drop=FALSE])
      } else if (.type == 'quad') {
        n <- .featList[[.type]]
        .tmp <- .getFeature.quad(x[,n,drop=FALSE])
        colnames(.tmp) <- paste0('q_',n)
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
        else .xf <- cbind(.xf,.tmp)
      } else if (.type == 'cubic') {
        n <- .featList[[.type]]
        .tmp <- .getFeature.cubic(x[,n,drop=FALSE])
        colnames(.tmp) <- paste0('c_',n)
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
        else .xf <- cbind(.xf,.tmp)
      } else if (.type == 'poly') {
        for (.p in .featList$poly) {
          for (j in .p$x) {
            .tmp <- .getFeature.poly(x[[j]],.p$degree,.p$raw,.p$coefs[[j]])
            colnames(.tmp) <- paste0(j,'_',colnames(.tmp))
            if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
            else .xf <- cbind(.xf,.tmp)
          }
        }
      }
    }
    .xf
  }
}
##########
#---- Func (exp, log, log10, simp.func):
.getFeatFunc <- function(nv, model.terms) {
  .mcls <- sapply(model.terms, class)
  
  .featList <- list()
  
  for (i in which(.mcls %in% c('.log','.log10','.exp'))) {
    if (!model.terms[[i]]@x %in% c(nv,'.')) stop('Logarithms and exponentials require numeric predictors.')
  }
  w <- which(.mcls == '.log')
  
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) .featList[['log']] <- nv
    else {
      .v <- .v[.v %in% nv]
      if (length(.v) > 0) .featList[['log']] <- .v
    }
  }
  #---
  w <- which(.mcls == '.log10')
  
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) .featList[['log10']] <- nv
    else {
      .v <- .v[.v %in% nv]
      if (length(.v) > 0) .featList[['log10']] <- .v
    }
  }
  #---
  w <- which(.mcls == '.exp')
  
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) .featList[['exp']] <- nv
    else {
      .v <- .v[.v %in% nv]
      if (length(.v) > 0) .featList[['exp']] <- .v
    }
  }
  #---
  w <- which(.mcls %in% c('.func','.simple.func'))
  
  if (length(w) > 0) {
    .featList[['func']] <- lapply(model.terms[w],function(x) {
      # A reused formula can contain expressions parsed by earlier versions.
      .checkFormulaCalls(x@term)
      x@term
    })
  }
  #---
  #----
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[.ls != '.featList']
  rm(list=.ls);rm(.ls)
  ##########
  function(x) {
    ft <- names(.featList)
    .xf <- x[,0]
    for (.type in ft) {
      if (.type == 'log') {
        n <- .featList[[.type]]
        .tmp <- log(x[,n,drop=FALSE])
        colnames(.tmp) <- paste0('log_',n)
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
        else .xf <- cbind(.xf,.tmp)
      } else if (.type == 'exp') {
        n <- .featList[[.type]]
        .tmp <- exp(x[,n,drop=FALSE])
        colnames(.tmp) <- paste0('exp_',n)
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
        else .xf <- cbind(.xf,.tmp)
      } else if (.type == 'log10') {
        n <- .featList[[.type]]
        .tmp <- log10(x[,n,drop=FALSE])
        colnames(.tmp) <- paste0('log10_',n)
        if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
        else .xf <- cbind(.xf,.tmp)
      } else if (.type == 'func') {
        n <- .featList[[.type]]
        for (j in 1:length(n)) {
          .tmp <- model.frame(as.formula(call('~',n[[j]])),data=x,na.action=stats::na.pass)
          if (nrow(.tmp)!=nrow(x) || ncol(.tmp)!=1L || NCOL(.tmp[[1]])!=1L)
            stop('A formula expression must return one value per input row.')
          colnames(.tmp) <- make.names(colnames(.tmp))
          if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
          else .xf <- cbind(.xf,.tmp)
        }
      }
      
    }
    .xf
  }
}



#---- Factor:
.dummy <- function(x,levels,name='factor') {
  extra <- unique(as.character(x[!is.na(x) & !x %in% levels]))
  if (length(extra)) stop(paste('Unknown level for',name,'outside training data:',paste(extra,collapse=', ')))
  .xf <- data.frame(matrix(0,nrow=length(x),ncol=length(levels)))
  colnames(.xf) <- levels
  .xf[is.na(x),] <- NA_real_
  for (.l in levels) {
    w <- which(x == .l)
    if (length(w) > 0)
      .xf[w,.l] <- 1
  }
  .xf
}

.getFeatFactor <- function(fv,model.terms) {
  .mcls <- sapply(model.terms, class)
  w <- which(.mcls == '.factor')
  
  .featList <- list()
  
  if (length(w) > 0) {
    for (i in w) {
      .tmp <- model.terms[[i]]
      .v <- .tmp@x
      .v <- .v[.v %in% names(fv)]
      if (length(.v) > 0) {
        .featList[['factor']][[.v]] <- fv[[.v]]
      }
    }
  }
  #------
  # if (any(!names(fv) %in% names(.featList[['factor']]))) {
  #   
  # }
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[.ls != '.featList']
  rm(list=.ls);rm(.ls)
  ########
  function(x) {
    .w <- names(.featList$factor) %in% colnames(x)
    if (!any(.w)) {
      .w <- names(.featList$factor)[!.w]
      stop(paste0('The required categorical (factor) variables are not available: ',paste(.w,collapse = ', ')))
    }
    #--------
    .xf <- x[,0]
    for (n in names(.featList$factor)) {
      .tmp <- .dummy(x[[n]],levels=.featList$factor[[n]]$levels,name=n)
      colnames(.tmp) <- paste0(n,'__',colnames(.tmp))
      if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
      else .xf <- cbind(.xf,.tmp)
    }
    .xf
  }
}
#---------
############
#----- Interaction and product:
.getInteraction <- function(nv,model.terms) {
  .mcls <- sapply(model.terms, class)
  #----
  .featList <- list()
  # Each int() expands its own set of variables. A product specifies just
  # one combination, even when there is no int() term in the formula.
  for (i in which(.mcls %in% c('.interaction','.product'))) {
    .o <- model.terms[[i]]
    .v <- unique(.o@x)
    .all <- '.' %in% .v
    if (.all) .v <- nv
    if (!all(.v %in% nv)) stop('Interactions require numeric predictors.')
    if (length(.v) < 2) {
      if (.all) next
      stop('A product or interaction requires at least two distinct predictors.')
    }
    if (.mcls[i] == '.interaction' || .all) {
      k <- if (.mcls[i] == '.interaction') min(.o@depth + 1,length(.v)) else 2
      for (j in 2:k) .featList <- c(.featList,combn(.v,j,simplify=FALSE))
    } else .featList <- c(.featList,list(.v))
  }
  # Repeated or reversed interactions should not create duplicate columns.
  .featList <- .featList[!duplicated(lapply(.featList,sort))]
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[.ls != '.featList']
  rm(list=.ls);rm(.ls)
  #-------
  function(x) {
    .xf <- x[,0]
    for (.v in .featList) {
      .tmp <- data.frame(a=.getFeature.product(x[,.v,drop=FALSE]))
      colnames(.tmp) <- paste(.v,collapse='__')
      if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
      else .xf <- cbind(.xf,.tmp)
    }
    .xf
  }
}
#---------
.getFeatHingeThreshold <- function(nT,model.terms) {
  .mcls <- sapply(model.terms, class)
  
  .featList <- list()
  
  w <- which(.mcls == '.hinge')
  
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    n <- if ('.' %in% .v) nT$names else intersect(.v,nT$names)
    for (.n in n) {
      # A named term overrides the wildcard for that predictor.
      i <- match(.n,.v,nomatch=match('.',.v))
      .o <- model.terms[[w[i]]]
      j <- match(.n,nT$names)
      .featList[['hinge']][[.n]] <- list(k=seq(nT$min[j],nT$max[j],length.out=.o@k),
                                        clamp=isTRUE(.o@term$clamp))
    }
  }
  #==========
  w <- which(.mcls == '.threshold')
  
  if (length(w) > 0) {
    .v <- sapply(model.terms[w],function(x) x@x)
    if ('.' %in% .v) {
      .o <- model.terms[[w[which(.v == '.')[1]]]]
      n <- nT$names
      
      for (.n in n) {
        j <- which(nT$names == .n)
        .featList[['threshold']][[.n]] <- seq(nT$min[j],nT$max[j],length.out = .o@k)[-c(1,.o@k)]
      }
    } else {
      n <- .v[.v %in% nT$names]
      if (length(n) > 0) {
        for (.n in n) {
          .o <- model.terms[[w[which(.v == .n)[1]]]]
          j <- which(nT$names == .n)
          .featList[['threshold']][[.n]] <- seq(nT$min[j],nT$max[j],length.out = .o@k)[-c(1,.o@k)]
        }
      }
    }
  }
  ############
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[.ls != '.featList']
  rm(list=.ls);rm(.ls)
  #############
  function(x) {
    ft <- names(.featList)
    .xf <- x[,0]
    for (.type in ft) {
      if (.type == 'hinge') {
        for (n in names(.featList$hinge)) {
          .h <- .featList$hinge[[n]]
          .tmp <- .getHinge(x[[n]],k=.h$k,clamp=.h$clamp)
          colnames(.tmp) <- paste0(n,'_hinge_',1:ncol(.tmp))
          if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
          else .xf <- cbind(.xf,.tmp)
        }
      } else if (.type == 'threshold') {
        for (n in names(.featList$threshold)) {
          .tmp <- .getThreshold(x[[n]],k = .featList$threshold[[n]])
          colnames(.tmp) <- paste0(n,'_thr_',1:ncol(.tmp))
          if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
          else .xf <- cbind(.xf,.tmp)
        }
      }
    }
    .xf
  }
}
########

.getFeatureType <- function(.mcls) {
  ft <- c()
  if (any(c('.var','.quad','.cubic','.poly') %in% .mcls)) ft <- 'L'
  if (c('.factor') %in% .mcls) ft <- c(ft,'F')
  if (c('.hinge') %in% .mcls) ft <- c(ft,'H')
  if (any(c('.interaction','.product') %in% .mcls)) ft <- c(ft,'P')
  if (c('.threshold') %in% .mcls) ft <- c(ft,'T')
  if (any(c('.func','.exp','.log','.log10','.simple.func') %in% .mcls)) ft <- c(ft,'Fu')
  # Older saved formulas may still contain terms without a generator.
  if ('.nestedModel' %in% .mcls) stop('Nested models are unsupported. Replace m() with explicit predictor terms.')
  if ('.auto' %in% .mcls) stop('Automatic feature selection with auto() is unsupported. Specify the predictor terms explicitly.')
  
  ft
}
#----
.getFeatureGenerator <- function(ff,mT,data) {
  .mcls <- sapply(mT, class)
  .tr <- ff@transformers
  nv <- ff@numeric
  ft <- .getFeatureType(.mcls)
  
  # Fit in the same predictor space used when applying the generator.
  if (!is.null(.tr) && any(.mcls %in% c('.poly','.hinge','.threshold'))) {
    data <- .tr(data)
    if (any(c('H','T') %in% ft)) nv <- .getDataParams(data,nf=nv$names)
  }
  .f <- list()
  if ('L' %in% ft) {
    .f[['L']] <- .getFeatLQCP(nv$names,mT,data)
  }
  
  if (any(c('H','T') %in% ft)) {
    .f[['HT']] <- .getFeatHingeThreshold(nv,mT)
  }
  
  if ('F' %in% ft || !is.null(ff@categorical)) {
    .f[['F']] <- .getFeatFactor(ff@categorical,mT)
  }
  
  if ('P' %in% ft) {
    .f[['P']] <- .getInteraction(nv$names,mT)
  }
  
  if ('Fu' %in% ft) {
    .f[['Fu']] <- .getFeatFunc(nv$names,mT)
  }
  #----
  .ls <- ls(all.names=TRUE)
  .ls <- .ls[!.ls %in% c('.f','.tr')]
  rm(list=.ls);rm(.ls)
  #----
  
  function(x) {
    if (!is.null(.tr)) x <- .tr(x)
    #----
    if (length(.f) > 0) {
      .xf <- x[,0]
      for (f in .f) {
        .tmp <- f(x)
        if (ncol(.tmp) > 0) {
          if (inherits(x,'tbl')) .xf <- .eval('tibble::add_column(.xf,.tmp)',env=environment())
          else .xf <- cbind(.xf,.tmp)
        }
      }
    }
    
    .xf
  }
}
#--------

# Recognise the actual package generators, including those in saved models.
# The constructors return a function as their last expression.
# A different body or a private binding must retain the fitted behaviour.
.isFeatureGenerator <- function(g,constructor,vars) {
  if (typeof(g)!='closure') return(FALSE)
  e <- environment(g)
  if (identical(e,emptyenv()) || !identical(parent.env(e),environment(constructor)) ||
      !identical(ls(e,all.names=TRUE),vars) ||
      any(vapply(vars,bindingIsActive,logical(1),env=e))) return(FALSE)
  b <- body(constructor)
  f <- b[[length(b)]]
  is.call(f) && identical(f[[1]],as.name('function')) &&
    identical(formals(g),f[[2]]) && identical(body(g),f[[3]])
}
#--------
.linearPrediction <- function(g,n) {
  force(g)
  force(n)
  function(x) {
    # Avoid binding to empty frames twice. That can repeatedly inspect all
    # explicit row labels after incomplete raster cells have been removed.
    # Preserve the labels themselves, also for user-defined methods.
    if (identical(class(x),'data.frame') && length(attributes(x))==3L &&
        !anyDuplicated(names(x)) && all(n %in% names(x))) {
      d <- x[,n,drop=FALSE]
      if (all(vapply(d,function(v) is.null(attributes(v)) &&
                     (is.double(v) || is.integer(v)),logical(1)))) return(d)
    }
    g(x)
  }
}
#--------
.plainPredictionFrame <- function(ff) {
  .isFeatureGenerator(ff@featureGenerator,.linearPrediction,c('g','n'))
}
#--------
.predictionFeatureFrame <- function(ff) {
  g <- ff@featureGenerator
  if (!.isFeatureGenerator(g,.getFeatureGenerator,c('.f','.tr'))) return(ff)
  e <- environment(g)
  if (!is.null(e$.tr) || !is.list(e$.f) || is.object(e$.f) || !identical(names(e$.f),'L')) return(ff)
  f <- e$.f[['L']]
  if (!.isFeatureGenerator(f,.getFeatLQCP,'.featList')) return(ff)
  ft <- environment(f)$.featList
  if (!is.list(ft) || is.object(ft) || !identical(names(ft),'linear')) return(ff)
  n <- ft[['linear']]
  if (!is.character(n) || is.object(n) || !is.null(dim(n)) || !length(n) ||
      anyNA(n) || anyDuplicated(n)) return(ff)
  # Only the prediction workload is changed. Leave the saved generator intact.
  ff@featureGenerator <- .linearPrediction(g,n)
  ff
}
#--------
.getFeatureFrame <- function(sF, data) {
  ff <- new('.featureFrame',responses=sF@vars@species,predictors=c(sF@vars@numeric$names,names(sF@vars@categorical)),numeric=sF@vars@numeric,categorical=sF@vars@categorical)
  .dcls <- sapply(sF@data.terms, class)
  .mcls <- sapply(sF@model.terms, class)
  
  if (length(.dcls) > 0) {
    if (".scaleSetting" %in% .dcls) {
      .sc <- sF@data.terms[.dcls == '.scaleSetting'][[1]]
      
      if ('.' %in% .sc@vars) {
        .v <- ff@numeric
      } else {
        if (!any(.sc@vars %in% ff@numeric$names)) {
          warning('The variables specified in the scale function in the formula are not available in dataset, so the default (all numeric variables) are considered for scale! ')
          .v <- ff@numeric
        } else {
          if (!all(.sc@vars %in% ff@numeric$names)) warning(paste0('The variables: ',paste(.sc@vars[!.sc@vars %in% ff@numeric$names],collapse = ', '),' specified in the scale function in the formula is not available in the data, and so ignored!'))
          .v <- ff@numeric[ff@numeric$names %in% .sc@vars,]
        }
      }
      #--------
      
      ff@transformers <- .getScaleFunction(.v,scl = .sc@method)
      
    }
    #-----
    if (".pcaSetting" %in% .dcls) {
      if (sum(.dcls=='.pcaSetting')>1L) stop('Use one PCA term in the formula.')
      .pc <- sF@data.terms[.dcls=='.pcaSetting'][[1]]
      v <- .pc@vars
      if ('.' %in% v) v <- ff@numeric$names
      if (!all(v %in% ff@numeric$names))
        stop('PCA requires numeric predictors. Check ',paste(setdiff(v,ff@numeric$names),collapse=', '),'.')
      method <- NULL
      if ('.scaleSetting' %in% .dcls && any(v %in% .v$names)) method <- .sc@method
      out <- .getPCAfunction(data,v,.pc,ff@transformers,method)
      ff@transformers <- out$transformers
      ff@numeric <- rbind(ff@numeric[!ff@numeric$names %in% v,,drop=FALSE],out$numeric)
      # Resolve the selected components here, once per training set. A separate
      # polynomial or indicator must not silently replace the PCA term.
      linear <- character()
      wildcard <- FALSE
      for (term in sF@model.terms) {
        if (is(term,'.var')) linear <- c(linear,term@name)
        else if (.hasSlot(term,'x')) {
          vars <- term@x
          if (is.language(vars)) vars <- all.vars(vars)
          if (any(vars %in% v))
            stop('A transformed term refers to an input already replaced by PCA. Use a separate predictor or a wildcard.')
          if ('.' %in% vars) wildcard <- TRUE
        }
      }
      if (length(linear) || !wildcard) {
        for (z in setdiff(out$numeric$names,linear))
          sF@model.terms <- c(sF@model.terms,new('.var',name=z))
      }
      .mcls <- sapply(sF@model.terms,class)
    }
  }
  #######################
  #--- Features:
  if (length(.mcls) > 0) {
    ff@featureGenerator <- .getFeatureGenerator(ff,sF@model.terms,data)
  }
  ff
}
