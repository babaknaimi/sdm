# Author: Babak Naimi, naimi.b@gmail.com
# Last Update :  Dec. 2026
# Version 1.4
# Licence GPL v3
#---------------------

if (!isGeneric("pca")) {
  setGeneric("pca", function(x,scale=TRUE,filename="",...)
    standardGeneric("pca"))
}

# Retain a princomp object with centre and scale in the original predictor
# units. Thus predict(fit,newdata) needs no separate standardisation.
.pcaDivisor <- function(ss,n,scale,cor) {
  if (n < length(ss)) stop('PCA needs at least as many complete finite observations as numeric variables.')
  if (any(!is.finite(ss))) stop('Non-finite variation in the PCA inputs. Check the units of the predictors.')
  if (scale || cor) {
    if (any(ss<=0)) stop('Cannot scale constant predictors: ',paste(names(ss)[ss<=0],collapse=', '))
    return(sqrt(ss / if (cor) n else (n-1)))
  }
  if (!any(ss>0)) stop('PCA needs at least one predictor with non-zero variance.')
  stats::setNames(rep(1,length(ss)),names(ss))
}
#-------
.pcaTableFit <- function(x,scale=TRUE,cor=FALSE,fix_sign=TRUE) {
  x <- as.matrix(x)
  if (ncol(x)<2) stop('PCA requires at least 2 numeric variables.')
  if (nrow(x)<ncol(x)) stop('PCA needs at least as many complete finite observations as numeric variables.')
  cen <- colMeans(x)
  x <- sweep(x,2,cen,'-')
  sc <- .pcaDivisor(colSums(x*x),nrow(x),scale,cor)
  if (scale || cor) x <- sweep(x,2,sc,'/')
  # SVD of the centred matrix avoids squaring its condition number.
  fit <- svd(x,nu=0)
  V <- fit$v
  if (fix_sign) V <- sweep(V,2,ifelse(V[1,]<0,-1,1),'*')
  pc <- paste0('PC',seq_len(ncol(x)))
  dimnames(V) <- list(colnames(x),pc)
  sdev <- stats::setNames(fit$d/sqrt(nrow(x)),pc)
  structure(list(sdev=sdev,loadings=structure(V,class='loadings'),center=cen,
                 scale=sc,n.obs=nrow(x),scores=x %*% V,call=match.call()),class='princomp')
}
#-------
.pcaOptions <- function(scale,filename,cor,fix_sign,scores) {
  flag <- function(x) is.logical(x) && length(x)==1L && !is.na(x)
  if (!flag(scale) || !flag(cor) || !flag(fix_sign) || (!is.null(scores) && !flag(scores)))
    stop('Use TRUE or FALSE for scale, cor, fix_sign and scores.')
  if (!is.character(filename) || length(filename)!=1L || is.na(filename))
    stop('Provide one output filename or an empty string.')
}
#-------
.pcaTable <- function(x,scale,filename,cor=FALSE,scores=TRUE,subset=NULL,fix_sign=TRUE) {
  .pcaOptions(scale,filename,cor,fix_sign,scores)
  if (!is.null(subset)) x <- x[subset,,drop=FALSE]
  keep <- vapply(x,is.numeric,logical(1))
  if (sum(keep)<2) stop('The input data, x, should have at least 2 numeric variables...!')
  if (!all(keep)) {
    warning('Non-numeric variables are excluded from the input data.frame (x)...!')
    x <- x[,keep,drop=FALSE]
  }
  if (anyDuplicated(names(x))) stop('Use unique names for the PCA predictors.')
  x <- as.matrix(x)
  ok <- rowSums(!is.finite(x))==0
  fit <- .pcaTableFit(x[ok,,drop=FALSE],scale,cor,fix_sign)
  if (all(ok)) out <- fit$scores
  else {
    out <- matrix(NA_real_,nrow(x),ncol(x),dimnames=list(rownames(x),names(fit$sdev)))
    out[ok,] <- fit$scores
  }
  if (isFALSE(scores)) fit$scores <- NULL
  if (nzchar(filename)) {
    if (grepl('[.]csv$',filename,ignore.case=TRUE)) write.csv(out,file=filename,row.names=FALSE)
    else warning('filename is ignored (it should be a CSV filename, e.g., filename="xxx.csv")')
  }
  new('.pcaObject',data=as.data.frame(out),pcaObject=fit,scaled=scale || cor)
}
#-------
setMethod('pca', signature(x='sdmdata'),
          function(x,scale=TRUE,filename="",...) {
            n <- x@sdmFormula@vars@numeric$names
            .pcaTable(as.data.frame(x)[,n,drop=FALSE],scale,filename,...)
          }
)
#-------
setMethod('pca', signature(x='data.frame'),
          function(x,scale=TRUE,filename="",...) {
            .pcaTable(x,scale,filename,...)
          }
)
#-------
# Merge centred sums of products across stripes. All predictors use exactly
# the same cells, even when their missing values are in different places.
.pcaRasterFit <- function(read,rows,nr,vars,scale,cor,fix_sign) {
  n <- 0
  for (row in rows) {
    d <- read(row,nr)
    ok <- rowSums(!is.finite(d))==0
    if (!any(ok)) next
    if (!all(ok)) d <- d[ok,,drop=FALSE]
    m <- nrow(d)
    u <- colMeans(d)
    v <- crossprod(sweep(d,2,u,'-'))
    if (n==0) {
      cen <- u
      ss <- v
    } else {
      delta <- u-cen
      ss <- ss+v+tcrossprod(delta)*(n*m/(n+m))
      cen <- cen+delta*(m/(n+m))
    }
    n <- n+m
  }
  if (n<length(vars)) stop('PCA needs at least as many complete finite cells as numeric layers.')
  dimnames(ss) <- list(vars,vars)
  names(cen) <- vars
  sc <- .pcaDivisor(diag(ss),n,scale,cor)
  # Match princomp's divisor n, including when standardising by sample SD.
  cv <- (ss/n)/(sc %o% sc)
  fit <- princomp(covmat=list(cov=cv,center=cen,n.obs=n),fix_sign=fix_sign)
  fit$scale <- sc
  colnames(fit$loadings) <- names(fit$sdev) <- paste0('PC',seq_along(vars))
  fit
}
#-------
.pcaRaster <- function(x,scale,filename,cor=FALSE,scores=NULL,fix_sign=TRUE,memoryLimit=NULL) {
  .pcaOptions(scale,filename,cor,fix_sign,scores)
  .checkPredictionOptions(NULL,memoryLimit,FALSE)
  legacy <- inherits(x,'Raster')
  keep <- if (legacy) !raster::is.factor(x) else !terra::is.factor(x)
  k <- sum(keep)
  if (k<2) stop('The input data, x, should have at least 2 numeric layers...!')
  if (!all(keep)) {
    warning('Categorical layers are excluded from PCA.')
    x <- x[[which(keep)]]
  }
  vars <- names(x)
  if (anyDuplicated(vars)) {
    vars <- make.unique(vars)
    warning('Repeated predictor names made unique for PCA: ',paste(vars,collapse=', '))
  }
  # Both backends read only the requested rows. Do not copy a large legacy
  # stack to a SpatRaster solely to read the values.
  ny <- nrow(x)
  if (legacy) {
    out <- rast(rast(raster::raster(x)),nlyrs=k)
    read <- function(row,nr) getValues(x,row=row,nrows=min(nr,ny-row+1))
  } else {
    out <- rast(x,nlyrs=k)
    readStart(x)
    on.exit(readStop(x),add=TRUE)
    read <- function(row,nr) readValues(x,row=row,nrows=min(nr,ny-row+1),mat=TRUE)
  }
  target <- ''
  if (nzchar(filename)) {
    filename <- file.path(normalizePath(dirname(filename),mustWork=TRUE),basename(filename))
    if (file.exists(filename)) stop('The output file already exists.')
    folder <- tempfile('.sdm-pca-',tmpdir=dirname(filename))
    if (!dir.create(folder)) stop('Cannot create a temporary output directory.')
    on.exit(unlink(folder,recursive=TRUE,expand=FALSE),add=TRUE,after=FALSE)
    target <- file.path(folder,basename(filename))
  }
  if (is.null(memoryLimit)) memoryLimit <- Inf
  large <- as.double(ncell(x))*k>=1e6
  plan <- .sdmPlan(ny,ncol(x),k,outputs=k,capMiB=memoryLimit,
                   target=min(1e5,max(1,floor(1e6/k))),
                   memory=.sdmMemory(checkHeap=large,checkPressure=large),
                   terraOptions=terra::terraOptions(print=FALSE),file=nzchar(target))
  rows <- seq.int(1,ny,by=plan$rows)
  fit <- .pcaRasterFit(read,rows,plan$rows,vars,scale,cor,fix_sign)
  # A second full matrix of scores defeats disk processing for large rasters.
  if (is.null(scores)) scores <- !large && fit$n.obs*k*8 < plan$budgetMiB*2^20/8
  if (scores) {
    fit$scores <- matrix(NA_real_,fit$n.obs,k,dimnames=list(NULL,names(fit$sdev)))
    last <- 0
  }
  names(out) <- names(fit$sdev)
  writeStart(out,filename=target,datatype='FLT8S',todisk=plan$storage=='file')
  done <- FALSE
  on.exit(if (!done) try(writeStop(out),silent=TRUE),add=TRUE,after=FALSE)
  for (row in rows) {
    nr <- min(plan$rows,ny-row+1)
    d <- read(row,nr)
    ok <- rowSums(!is.finite(d))==0
    v <- matrix(NA_real_,nrow(d),k)
    if (any(ok)) {
      z <- sweep(d[ok,,drop=FALSE],2,fit$center,'-')
      if (scale || cor) z <- sweep(z,2,fit$scale,'/')
      v[ok,] <- z %*% fit$loadings
      if (scores) {
        fit$scores[last+seq_len(nrow(z)),] <- v[ok,,drop=FALSE]
        last <- last+nrow(z)
      }
    }
    if (isFALSE(writeValues(out,as.vector(v),row,nr))) stop('Failed to write PCA scores at row ',row)
  }
  out <- writeStop(out)
  done <- TRUE
  if (nzchar(target)) out <- suspendInterrupts(.commitPrediction(folder,filename,FALSE,character()))
  names(out) <- names(fit$sdev)
  if (legacy) out <- if (inherits(x,'RasterBrick')) brick(out) else raster::stack(out)
  new('.pcaObject',data=out,pcaObject=fit,scaled=scale || cor)
}
#-------
setMethod('pca', signature(x='RasterStackBrick'),
          function(x,scale=TRUE,filename="",...) {
            .pcaRaster(x,scale,filename,...)
          }
)
#-------
setMethod('pca', signature(x='SpatRaster'),
          function(x,scale=TRUE,filename="",...) {
            .pcaRaster(x,scale,filename,...)
          }
)
