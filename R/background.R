# Author: Babak Naimi, naimi.b@gmail.com
# Date of last update :  Dec. 2026
# Version 1.12
# Licence GPL v3
#--------------

# Functions for different methods of generating background:

.bgSize <- function(n,available,replace=FALSE) {
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 1 || n != floor(n))
    stop('n should be a positive whole number!')
  if (!available) stop('No eligible background cells are available!')
  if (n > available && !replace) {
    warning('The requested background size exceeds the number of eligible cells. Setting n to ',available)
    n <- available
  }
  n
}
#----
.bgValues <- function(preds,s) {
  .d <- as.data.frame(preds[s])
  names(.d) <- names(preds)
  .d
}
#----
.bgFinite <- function(.d) {
  Reduce('&',lapply(.d,function(x) if (is.factor(x)) !is.na(x) else is.finite(x)))
}
#----
.bgWeighted <- function(w,n,prob) {
  i <- which(is.finite(prob) & prob > 0)
  n <- .bgSize(n,length(i))
  # sample(w,...) treats a single cell number as the upper limit of a sequence.
  w[i[sample.int(length(i),n,prob=prob[i])]]
}
#----
.bgGeographic <- function(preds,n,bias) {
  if (inherits(bias,'SpatRaster')) {
    if (nlyr(bias) != 1) stop('The bias raster should have a single layer!')
    w <- cells(ifel(bias > 0,bias,NA))
  } else w <- Which(bias > 0,cells=TRUE)
  if (!length(w)) stop('No eligible background cells are available!')
  # Screen the candidate cells in blocks to avoid storing all predictor values.
  prob <- .bgValues(bias,w)[[1]]
  for (first in seq(1,length(w),by=50000)) {
    i <- first:min(first+49999,length(w))
    .c <- cellFromXY(preds,xyFromCell(bias,w[i]))
    prob[i[is.na(.c)]] <- NA
    j <- which(!is.na(.c))
    if (length(j)) {
      ok <- .bgFinite(.bgValues(preds,.c[j]))
      prob[i[j[!ok]]] <- NA
    }
  }
  s <- .bgWeighted(w,n,prob)
  .xy <- xyFromCell(bias,s)
  data.frame(.xy,.bgValues(preds,cellFromXY(preds,.xy)))
}
#----
.bgFlags <- function(setting,method,remove=FALSE) {
  if ('remove' %in% names(setting)) {
    if (!missing(remove) && !identical(remove,setting[['remove']]))
      stop('Conflicting remove arguments!')
    remove <- setting[['remove']]
  }
  replace <- if ('replace' %in% names(setting)) setting[['replace']] else FALSE
  if (!is.logical(remove) || length(remove) != 1L || is.na(remove))
    stop('remove should be TRUE or FALSE!')
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace))
    stop('replace should be TRUE or FALSE!')
  if (remove && !method %in% c('gRandom','gr','grand','gR','random','rnd','geo','georandom','geoRandom'))
    stop('remove=TRUE is only available for gRandom!')
  if (replace && !method %in% c('eRandom','eR','er','erand','eRand','envR'))
    stop('replace=TRUE is only available for eRandom!')
  list(remove=remove,replace=replace)
}
#----
.bgOccupied <- function(preds,p) {
  if (is.null(p)) stop('remove=TRUE requires species presence locations (sp)!')
  if (inherits(p,c('SpatVector','SpatialPoints'))) {
    target <- terra::crs(preds)
    source <- terra::crs(p)
    if (any(is.na(c(target,source)) | !nzchar(c(target,source))))
      stop('Define the CRS of both the predictor raster and the presence points.')
    if (inherits(p,'SpatVector')) {
      if (terra::geomtype(p) != 'points') stop('sp should contain presence points!')
      p <- crds(p)
    } else p <- coordinates(p)
    p <- .alignXY(p,source,target)
  }
  if (!is.data.frame(p) && !is.matrix(p)) stop('sp should contain species presence locations!')
  p <- as.matrix(p)
  if (ncol(p) != 2 || !is.numeric(p) || any(!is.finite(p)))
    stop('sp should contain two columns of finite coordinates!')
  if (!nrow(p)) return(integer())
  s <- unique(cellFromXY(preds,p))
  s[!is.na(s)]
}
#----
.bgUnoccupied <- function(preds,n,p,bias) {
  occupied <- .bgOccupied(preds,p)
  # Draw distinct predictor cells, even when the bias grid is finer.
  if (!is.null(bias) && !terra::same.crs(preds,bias))
    stop('The bias and predictor rasters should use the same CRS!')
  available <- if (is.null(bias)) logical(ncell(preds)) else numeric(ncell(preds))
  for (first in seq(1,ncell(preds),by=50000)) {
    i <- first:min(first+49999,ncell(preds))
    i <- i[!i %in% occupied]
    if (!length(i)) next
    i <- i[.bgFinite(.bgValues(preds,i))]
    if (!length(i)) next
    if (is.null(bias)) available[i] <- TRUE
    else {
      b <- cellFromXY(bias,xyFromCell(preds,i))
      w <- which(!is.na(b))
      if (length(w)) available[i[w]] <- .bgValues(bias,b[w])[[1]]
    }
  }
  if (is.null(bias)) {
    w <- which(available)
    n <- .bgSize(n,length(w))
    s <- w[sample.int(length(w),n)]
  } else s <- .bgWeighted(seq_along(available),n,available)
  data.frame(xyFromCell(preds,s),.bgValues(preds,s))
}
#----
.pseudo_gRandom.Raster <- function(preds,n=500,bias=NULL,p=NULL,remove=FALSE) {
  if (remove) return(.bgUnoccupied(preds,n,p,bias))
  if (!is.null(bias)) return(.bgGeographic(preds,n,bias))
  s <- sampleRandom(preds,n,cells=TRUE,xy=TRUE)
  s[,-1]
}
#----
.pseudo_gRandom.Terra <- function(preds,n=500,bias=NULL,p=NULL,remove=FALSE) {
  if (remove) return(.bgUnoccupied(preds,n,p,bias))
  if (!is.null(bias)) return(.bgGeographic(preds,n,bias))
  s <- spatSample(preds,n,cells=TRUE,xy=TRUE,na.rm=TRUE)
  s[,-1]
}
#----------
.bgContinuous <- function(preds,factors) {
  .n <- names(preds)
  .f <- if (inherits(preds,'SpatRaster')) terra::is.factor(preds) else raster::is.factor(preds)
  if (!is.null(factors)) {
    if (is.numeric(factors)) .f <- .f | seq_along(.n) %in% factors
    else if (is.character(factors)) .f <- .f | .n %in% factors
    else warning('factors in bg setting should be either numeric or character. It is ignored!')
  }
  if (all(.f)) stop('Environmental background generation requires at least one continuous predictor!')
  which(!.f)
}
#----
.bgEnvironment <- function(preds,n,subsample=FALSE) {
  if (inherits(preds,'SpatRaster')) {
    if (subsample && !.canProcessInMemory(preds,2)) {
      size <- min(20000,blocks(preds,n=2)[[2]][1]*ncol(preds) * 0.7)
      .d <- spatSample(preds,max(n,ceiling(size)),na.rm=TRUE,cells=TRUE)
    } else .d <- as.data.frame(preds,na.rm=TRUE,cells=TRUE)
  } else {
    .d <- data.frame(cell=seq_len(ncell(preds)),.bgValues(preds,seq_len(ncell(preds))))
  }
  .d[.bgFinite(.d),,drop=FALSE]
}
#----
.bgClusters <- function(.d,nclass) {
  if (!is.numeric(nclass) || length(nclass) != 1 || !is.finite(nclass) ||
      nclass < 1 || nclass != floor(nclass)) stop('nclass should be a positive whole number!')
  # When there are too few different environments, each can form its own class.
  if (nclass >= nrow(.d)) nclass <- nrow(.d)
  if (nclass == 1) return(rep(1L,nrow(.d)))
  if (nclass == nrow(.d) || anyDuplicated(.d[seq_len(nclass),,drop=FALSE])) {
    nclass <- min(nclass,nrow(unique(.d)))
    if (nclass == nrow(.d)) return(seq_len(nclass))
  }
  kmeans(.d,nclass,iter.max=100)$cluster
}
#----
.bgStrata <- function(group,n,replace=FALSE) {
  if (anyNA(group)) stop('Each candidate cell should belong to an environmental class!')
  .cl <- split(seq_along(group),group,drop=TRUE)
  .nc <- length(.cl)
  .size <- integer(.nc)
  .cap <- if (replace) rep(n,.nc) else lengths(.cl)
  if (n > sum(.cap)) stop('Too few eligible cells to sample without replacement!')
  # Allocate equal shares first. Only draw the remainder once, among classes
  # with spare capacity after any shortfalls have been redistributed.
  while (sum(.size) < n) {
    i <- which(.size < .cap)
    .more <- n-sum(.size)
    if (.more < length(i)) i <- i[sample.int(length(i),.more)]
    .size[i] <- pmin(.cap[i],.size[i]+(.more %/% length(i)))
  }
  unlist(lapply(seq_along(.cl),function(i) {
    w <- .cl[[i]]
    w[sample.int(length(w),.size[i],replace=.size[i] > length(w))]
  }),use.names=FALSE)
}
#----
.pseudo_eRandom.Raster <- function(preds,n=1000,nclass=5,method='kmeans',factors=NULL,replace=FALSE) {
  if (is.null(nclass)) nclass <- 5
  .nl <- .bgContinuous(preds,factors)
  .d <- .bgEnvironment(preds,n)
  n <- .bgSize(n,nrow(.d),replace=replace)
  k <- .bgClusters(.d[,.nl+1,drop=FALSE],nclass)
  s <- .d[[1]][.bgStrata(k,n,replace=replace)]
  out <- data.frame(xyFromCell(preds,s),.bgValues(preds,s))
  if (replace) attr(out,'sdm.bg.replace') <- TRUE
  out
}
#----------
.pseudo_eRandom.Terra <- function(preds,n=1000,nclass=5,method='kmeans',factors=NULL,replace=FALSE) {
  if (is.null(nclass)) nclass <- 5
  if (is.null(method) || method %in% c('km','kmean')) method <- 'kmeans'
  if (method %in% c('binning','bin','categorizing','concat')) {
    if (.require('elsa')) method <- 'binning'
    else {
      method <- 'kmeans'
      warning('The selected algorithm requires elsa. Using kmeans instead.')
    }
  }
  if (!method %in% c('binning','kmeans')) {
    method <- 'kmeans'
    warning('"kmeans" is set for the algorithm to generate background records using the eRandom method')
  }
  .nl <- .bgContinuous(preds,factors)
  .d <- .bgEnvironment(preds,n,subsample=method == 'kmeans')
  n <- .bgSize(n,nrow(.d),replace=replace)
  .x <- .d[,.nl+1,drop=FALSE]
  if (method == 'kmeans') {
    k <- .bgClusters(.x,nclass)
  } else {
    # Bin the first two principal components when there are more than two layers.
    if (ncol(.x) > 2) .x <- as.data.frame(princomp(scale(.x))$scores[,1:2])
    .bins <- lapply(.x,function(z) elsa::categorize(z,nc=nclass))
    k <- do.call(interaction,c(.bins,list(drop=TRUE)))
  }
  s <- .d[[1]][.bgStrata(k,n,replace=replace)]
  out <- data.frame(xyFromCell(preds,s),.bgValues(preds,s))
  if (replace) attr(out,'sdm.bg.replace') <- TRUE
  out
}
#----------
.pseudo_gDist.Terra <- function(preds,n=1000,p=NULL) {
  if (is.null(p) || ncol(p) != 2) stop('gDist requires presence locations to generate background!')
  p.cells <- cellFromXY(preds,p)
  p.cells <- p.cells[!is.na(p.cells)]
  if (!length(p.cells)) stop('No presence locations in the predictor raster!')
  r <- preds[[1]]
  r <- ifel(!is.na(r),1,0)
  r[p.cells] <- 0
  gd <- gridDist(r,target=0)
  .bgGeographic(preds,n,gd)
}
#----------
.pseudo_gDist.Raster <- function(preds,n=1000,p=NULL) {
  if (is.null(p) || ncol(p) != 2) stop('gDist requires presence locations to generate background!')
  p.cells <- cellFromXY(preds,p)
  p.cells <- p.cells[!is.na(p.cells)]
  if (!length(p.cells)) stop('No presence locations in the predictor raster!')
  r <- preds[[1]]
  r[!is.na(r)] <- 1
  r[p.cells] <- 0
  gd <- gridDistance(r,0)
  gd[is.na(r)] <- NA
  .bgGeographic(preds,n,gd)
}
#----------
# A change of only a few last bits in cov() can change how sample.int
# orders tied weights. Use the same complete rows in the same order for
# each covariance. Read groups of columns to bound peak memory.
.bgCovariance <- function(paths,size,budget) {
  k <- length(paths)
  width <- max(1,min(ceiling(k/2),floor(budget/(8*size))))
  groups <- split(seq_len(k),ceiling(seq_len(k)/width))
  read <- function(cols) {
    z <- matrix(0,size,length(cols))
    for (j in seq_along(cols)) {
      d <- readBin(paths[cols[j]],double(),n=size)
      if (length(d)!=size) stop('Incomplete temporary file for environmental covariance.')
      z[,j] <- d
    }
    z
  }
  cv <- matrix(0,k,k)
  for (i in seq_along(groups)) {
    a <- groups[[i]]
    u <- read(a)
    cv[a,a] <- cov(u)
    for (j in seq_len(i-1)) {
      b <- groups[[j]]
      cv[a,b] <- cov(u,read(b))
      cv[b,a] <- t(cv[a,b,drop=FALSE])
    }
  }
  cv
}
#----------
.bgDistance <- function(preds,continuous,center,power,n,rows,budget=16*2^20) {
  opt <- terra::terraOptions(print=FALSE)
  folder <- tempfile('sdm-edist-',tmpdir=opt$tempdir)
  if (!dir.create(folder)) stop('Cannot create temporary files for environmental covariance.')
  on.exit(unlink(folder,recursive=TRUE,expand=FALSE),add=TRUE)
  space <- .sdmDiskSpace(folder)
  paths <- file.path(folder,seq_along(continuous))
  legacy <- inherits(preds,'Raster')
  if (!legacy) {
    readStart(preds)
    on.exit(readStop(preds),add=TRUE)
  }
  offsets <- seq.int(1,nrow(preds),by=rows)
  size <- 0
  for (pass in 1:2) {
    for (row in offsets) {
      nr <- min(rows,nrow(preds)-row+1)
      if (legacy) {
        d <- getValues(preds,row=row,nrows=nr)
        if (is.null(dim(d))) dim(d) <- c(length(d),1L)
        keep <- which(rowSums(!is.finite(d))==0)
      } else {
        d <- readValues(preds,row,nr,dataframe=TRUE)
        keep <- which(.bgFinite(d))
      }
      m <- length(keep)
      if (!m) next
      x <- as.matrix(d[keep,continuous,drop=FALSE])
      if (pass==1L) {
        size <- size+m
        if (isTRUE(space<8*size*length(paths)))
          stop('Not enough temporary space for environmental covariance.')
        for (j in seq_along(paths)) {
          f <- file(paths[j],'ab')
          tryCatch(writeBin(as.double(x[,j]),f),finally=close(f))
        }
      } else {
        w <- mahalanobis(x,center,cov=inverse,inverted=TRUE)^power
        j <- which(is.finite(w) & w>0)
        if (length(j)) {
          i <- used+seq_along(j)
          ids[i] <- (row-1)*ncol(preds)+keep[j]
          prob[i] <- w[j]
          used <- used+length(j)
        }
      }
    }
    if (pass==1L) {
      if (size<2) stop('Too few eligible cells to calculate environmental covariance!')
      if (size>.Machine$integer.max)
        stop('Too many candidate cells for weighted sampling in R. Reduce the study area or resolution.')
      inverse <- solve(.bgCovariance(paths,size,budget))
      unlink(paths,expand=FALSE)
      ids <- prob <- numeric(size)
      used <- 0
    }
  }
  n <- .bgSize(n,used)
  if (used<size) length(prob) <- used
  ids[sample.int(used,n,prob=prob)]
}
#----------
.pseudo_eDist.Terra <- .pseudo_eDist.Raster <- function(preds,n=1000,p=NULL,method='mahal',power=1,factors=NULL) {
  if (is.null(method)) method <- 'mahal'
  if (is.null(power)) power <- 1
  if (method != 'mahal') {
    warning('The eDist method for background generation is changed to "mahal" (mahalanobis)...!')
  }
  .nl <- .bgContinuous(preds,factors)
  if (is.null(p) || ncol(p) != 2) stop('eDist requires presence locations to generate background!')
  cells <- cellFromXY(preds,p)
  cells <- cells[!is.na(cells)]
  if (!length(cells)) stop('No presence locations in the predictor raster!')
  .ex <- .bgValues(preds,cells)[,.nl,drop=FALSE]
  center <- colMeans(.ex,na.rm=TRUE)
  k <- length(names(preds))
  if (ncell(preds)>=1e5 || ncell(preds)*k>=5e5) {
    plan <- .sdmPlan(nrow(preds),ncol(preds),k,file=TRUE,target=5e4,
                     terraOptions=terra::terraOptions(print=FALSE),
                     memory=.sdmMemory(checkHeap=TRUE))
    # Wider groups reduce rereads when many layers share the memory budget.
    budget <- min(max(16,2*length(.nl)),plan$budgetMiB/5)*2^20
    s <- .bgDistance(preds,.nl,center,power,n,plan$rows,budget)
  } else {
    .d <- .bgEnvironment(preds,n)
    if (nrow(.d)<2) stop('Too few eligible cells to calculate environmental covariance!')
    .x <- .d[,.nl+1,drop=FALSE]
    di <- mahalanobis(.x,center,cov=cov(.x))
    s <- .bgWeighted(.d[[1]],n,di^power)
  }
  data.frame(xyFromCell(preds,s),.bgValues(preds,s))
}
#----------
.pseudo.Raster <- function(preds,bg,p=NULL,factors=NULL) {
  
  if (missing(p)) p <- NULL
  
  if (missing(factors)) factors <- NULL
  
  if (missing(bg)) {
    .bg <- list(method='gRandom',n=500,remove=FALSE)
  } else {
    names(bg) <- tolower(names(bg))
    nbg <- names(bg)
    nbg <- .pmatch(nbg,c('n','method','bias','remove','replace','algorithm','power','nclass'))
    names(bg) <- nbg
    .bg <- list()
    if ('n' %in% nbg) .bg[['n']] <- bg[['n']]
    else .bg[['n']] <- 500
    
    if ('method' %in% nbg) {
      if (bg[['method']] %in% c('gRandom','random','rnd','grnd','georandom','gR','gRand','gr','geo')) {
        .bg[['method']] <- 'gRandom'
      } else if (bg[['method']] %in% c('eRandom','envrandom','ernd','eR','eRand','er')) {
        .bg[['method']] <- 'eRandom'
      } else if (bg[['method']] %in% c('gDistance','gd','gD','gDis','gdis','gDist','gdist','geoDist','geoD','geod')) {
        .bg[['method']] <- 'gDist'
      } else if (bg[['method']] %in% c('eDistance','environ','envDist','ed','eD','EDist','eDist','envD','edis','eDis')) {
        .bg[['method']] <- 'eDist'
      }
    } else .bg[['method']] <- 'gRandom'
    
    if ('remove' %in% nbg) .bg[['remove']] <- bg[['remove']]
    if ('replace' %in% nbg) .bg[['replace']] <- bg[['replace']]
    
    if ('bias' %in% nbg && inherits(bg[['bias']],'RasterLayer')) .bg[['bias']] <- bg[['bias']]
    
    if ('algorithm' %in% nbg) .bg[['algorithm']] <- bg[['algorithm']]
    
    if ('power' %in% nbg) .bg[['power']] <- bg[['power']]
    
    if ('nclass' %in% nbg) .bg[['nclass']] <- bg[['nclass']]
  }
  ########################################
  
  method <- .bg[['method']]
  flags <- .bgFlags(.bg,method)
  
  
  if (method == 'gRandom') .pseudo_gRandom.Raster(preds,n=.bg[['n']],bias=.bg[['bias']],p=p,remove=flags$remove)
  else if (method == 'gDist') .pseudo_gDist.Raster(preds,n=.bg[['n']],p=p)
  else if (method == 'eRandom') .pseudo_eRandom.Raster(preds,n=.bg[['n']],method= .bg[['algorithm']],nclass=.bg[['nclass']],factors=factors,replace=flags$replace)
  else if (method == 'eDist') .pseudo_eDist.Raster(preds,n=.bg[['n']],p=p,method=.bg[['algorithm']],power=.bg[['power']],factors=factors)
  
}

#------

.pseudo.terra <- function(preds,bg,p=NULL,factors=NULL) {
  
  if (missing(p)) p <- NULL
  
  if (missing(factors)) factors <- NULL
  
  if (missing(bg)) {
    .bg <- list(method='gRandom',n=500,remove=FALSE)
  } else {
    names(bg) <- tolower(names(bg))
    nbg <- names(bg)
    nbg <- .pmatch(nbg,c('n','method','bias','remove','replace','algorithm','power','nclass'))
    names(bg) <- nbg
    .bg <- list()
    if ('n' %in% nbg) .bg[['n']] <- bg[['n']]
    else .bg[['n']] <- 500
    
    if ('method' %in% nbg) {
      if (bg[['method']] %in% c('gRandom','random','rnd','grnd','georandom','gR','gRand','gr','geo')) {
        .bg[['method']] <- 'gRandom'
      } else if (bg[['method']] %in% c('eRandom','envrandom','ernd','eR','eRand','er')) {
        .bg[['method']] <- 'eRandom'
      } else if (bg[['method']] %in% c('gDistance','gd','gD','gDis','gdis','gDist','gdist','geoDist','geoD','geod')) {
        .bg[['method']] <- 'gDist'
      } else if (bg[['method']] %in% c('eDistance','environ','envDist','ed','eD','EDist','eDist','envD','edis','eDis')) {
        .bg[['method']] <- 'eDist'
      }
    } else .bg[['method']] <- 'gRandom'
    
    if ('remove' %in% nbg) .bg[['remove']] <- bg[['remove']]
    if ('replace' %in% nbg) .bg[['replace']] <- bg[['replace']]
    
    if ('bias' %in% nbg && inherits(bg[['bias']],'SpatRaster')) .bg[['bias']] <- bg[['bias']]
    
    if ('algorithm' %in% nbg) .bg[['algorithm']] <- bg[['algorithm']]
    
    if ('power' %in% nbg) .bg[['power']] <- bg[['power']]
    
    if ('nclass' %in% nbg) .bg[['nclass']] <- bg[['nclass']]
  }
  ########################################
  
  method <- .bg[['method']]
  flags <- .bgFlags(.bg,method)
  
  if (method == 'gRandom') .pseudo_gRandom.Terra(preds,n=.bg[['n']],bias=.bg[['bias']],p=p,remove=flags$remove)
  else if (method == 'gDist') .pseudo_gDist.Terra(preds,n=.bg[['n']],p=p)
  else if (method == 'eRandom') .pseudo_eRandom.Terra(preds,n=.bg[['n']],method= .bg[['algorithm']],nclass=.bg[['nclass']],factors=factors,replace=flags$replace)
  else if (method == 'eDist') .pseudo_eDist.Terra(preds,n=.bg[['n']],p=p,method=.bg[['algorithm']],power=.bg[['power']],factors=factors)
  
}
#----------

#--------
if (!isGeneric("background")) {
  setGeneric("background", function(x,n,method,bias,sp,setting,remove=FALSE)
    standardGeneric("background"))
}	




setMethod('background', signature(x='SpatRaster'), 
          function(x,n,method,bias,sp,setting,remove=FALSE) {
            if (missing(n)) stop('n (size) is not specified...!')
            if (missing(bias)) bias <- NULL
            else {
              if (!inherits(bias,'SpatRaster')) stop('the (optional) bias argument should be a SpatRaster!')
              
              if (nlyr(bias) > 1) stop('the (optional) bias argument should be a SpatRaster with a single layer (nlyr(x) is NOT 1)!')
            }
            if (missing(sp)) sp <- NULL
            
            bg <- list()
            
            if (!missing(setting)) {
              nbg <- names(setting)
              nbg <- .pmatch(nbg,c('algorithm','power','nclass','factors','remove','replace'))
              names(setting) <- nbg
              #----
              
              if ('algorithm' %in% nbg) bg[['algorithm']] <- setting[['algorithm']]
              
              if ('power' %in% nbg) bg[['power']] <- setting[['power']]
              
              if ('nclass' %in% nbg) bg[['nclass']] <- setting[['nclass']]
              
              if ('factors' %in% nbg) bg[['factors']] <- setting[['factors']]
            } else setting <- list()
            flags <- if (missing(remove)) .bgFlags(setting,method) else .bgFlags(setting,method,remove)

            if (method %in% c("gRandom","gr","grand","gR","random","rnd","geo","georandom","geoRandom")) {
              .pseudo_gRandom.Terra(x,n=n,bias=bias,p=sp,remove=flags$remove)
            } else if (method %in% c('eRandom','eR','er','erand','eRand','envR')) {
              .pseudo_eRandom.Terra(x,n=n,method=bg[['algorithm']],nclass=bg[['nclass']],factors=bg[['factors']],replace=flags$replace)
            } else if (method %in% c('eDist','ed','eD','eDis','eDistance','envD','edistance')) {
              if (is.null(sp)) stop('to generate background based on eDist method, species presence locations are required (sp)!')
              
              if (inherits(sp,'SpatVector')) sp <- geom(sp)[,3:4,drop=FALSE]
              else if (inherits(sp,'data.frameORmatrix')) {
                if (ncol(sp) != 2) stop('Species presence locations should be provided either as Spatial points or a 2-columns data.frame/matrix')
                sp <- data.frame(sp)
              }
              
              
              .pseudo_eDist.Terra(x,n=n,p=sp,method=bg[['algorithm']],power=bg[['power']],factors=bg[['factors']])
            } else if (method %in% c('gDist','gd','gD','gDis','gDistance','geoD','gdistance')) {
              if (is.null(sp)) stop('to generate background based on gDist method, species presence locations are required (sp)!')
              
              if (inherits(sp,'SpatVector')) sp <- geom(sp)[,3:4,drop=FALSE]
              else if (inherits(sp,'data.frameORmatrix')) {
                if (ncol(sp) != 2) stop('Species presence locations should be provided either as Spatial points or a 2-columns data.frame/matrix')
                sp <- data.frame(sp)
              }
              
              .pseudo_gDist.Terra(x,n=n,p=sp)
            }
          }
)


setMethod('background', signature(x='Raster'), 
          function(x,n,method,bias,sp,setting,remove=FALSE) {
            if (missing(n)) stop('n (size) is not specified...!')
            if (missing(bias)) bias <- NULL
            else {
              if (!inherits(bias,'RasterLayer')) stop('the (optional) bias argument should be a RasterLayer!')
              
              if (nlayers(bias) > 1) stop('the (optional) bias argument should be a RasterLayer with a single layer (nlayer(x) is NOT 1)!')
            }
            if (missing(sp)) sp <- NULL
            
            bg <- list()
            
            if (!missing(setting)) {
              nbg <- names(setting)
              nbg <- .pmatch(nbg,c('algorithm','power','nclass','factors','remove','replace'))
              names(setting) <- nbg
              #----
              
              if ('algorithm' %in% nbg) bg[['algorithm']] <- setting[['algorithm']]
              
              if ('power' %in% nbg) bg[['power']] <- setting[['power']]
              
              if ('nclass' %in% nbg) bg[['nclass']] <- setting[['nclass']]
              
              if ('factors' %in% nbg) bg[['factors']] <- setting[['factors']]
            } else setting <- list()
            flags <- if (missing(remove)) .bgFlags(setting,method) else .bgFlags(setting,method,remove)

            if (method %in% c("gRandom","gr","grand","gR","random","rnd","geo","georandom","geoRandom")) {
              .pseudo_gRandom.Raster(x,n=n,bias=bias,p=sp,remove=flags$remove)
            } else if (method %in% c('eRandom','eR','er','erand','eRand','envR')) {
              .pseudo_eRandom.Raster(x,n=n,method=bg[['algorithm']],nclass=bg[['nclass']],factors=bg[['factors']],replace=flags$replace)
            } else if (method %in% c('eDist','ed','eD','eDis','eDistance','envD','edistance')) {
              if (is.null(sp)) stop('to generate background based on eDist method, species presence locations are required (sp)!')
              
              if (inherits(sp,'SpatVector')) sp <- geom(sp)[,3:4,drop=FALSE]
              else if (inherits(sp,'data.frameORmatrix')) {
                if (ncol(sp) != 2) stop('Species presence locations should be provided either as Spatial points or a 2-columns data.frame/matrix')
                sp <- data.frame(sp)
              }
              
              
              .pseudo_eDist.Raster(x,n=n,p=sp,method=bg[['algorithm']],power=bg[['power']],factors=bg[['factors']])
            } else if (method %in% c('gDist','gd','gD','gDis','gDistance','geoD','gdistance')) {
              if (is.null(sp)) stop('to generate background based on gDist method, species presence locations are required (sp)!')
              
              if (inherits(sp,'SpatialPoints')) sp <- coordinates(sp)
              else if (inherits(sp,'data.frameORmatrix')) {
                if (ncol(sp) != 2) stop('Species presence locations should be provided either as Spatial points or a 2-columns data.frame/matrix')
                sp <- data.frame(sp)
              }
              
              .pseudo_gDist.Raster(x,n=n,p=sp)
            }
          }
)

