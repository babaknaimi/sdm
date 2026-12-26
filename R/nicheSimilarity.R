# Author: Babak Naimi, naimi.b@gmail.com
# Date :  Feb. 2024
# Last Update :  Dec. 2026
# Version 1.5
# Licence GPL v3
#-------

.fcor <- function(x,y,...) {
  cor(x,y,method='spearman',...)
}
#----
.nicheStats <- function(stat=NULL) {
  # Keep the original default columns. Only return the old BC scale on request.
  all.stats <- c('D','Imod','Icor','R','O','BC','COR')
  if (is.null(stat)) return(all.stats)
  choices <- c('Imod','Icor','D','O','BC','R','COR','BClegacy')
  if (!is.character(stat)) {
    warning('stat should be character. All standard statistics are used.')
    return(all.stats)
  }
  stat <- tolower(stat)
  if ('all' %in% stat) {
    if ('bclegacy' %in% stat) return(c(all.stats,'BClegacy'))
    return(all.stats)
  }
  selected <- choices[tolower(choices) %in% stat]
  if (!length(selected)) {
    warning('No recognised statistics. All standard statistics are used.')
    return(all.stats)
  }
  if (any(!stat %in% tolower(choices))) warning('Unknown statistics are ignored.')
  selected
}
#----
# Use the common memory plan. Limit the size of an in-memory sort even
# on hosts that could hold more than a million pairs.
.nicheRows <- function(x,ranks) {
  if (ncell(x)<1e5) return(NULL)
  opt <- terra::terraOptions(print=FALSE)
  plan <- .sdmPlan(nrow(x),ncol(x),2,file=TRUE,target=1e5,terraOptions=opt,
                   memory=.sdmMemory(checkHeap=TRUE))
  if (!plan$fullBlockFits || isTRUE(opt$todisk) || (ranks && ncell(x)>=1e6))
    return(plan$rows)
  NULL
}
#----
# Use raster reductions for whole maps and the same equations for selected cells.
.nicheSimilarity <- function(x,y,stat=.nicheStats()) {
  out <- rep(NA_real_,length(stat))
  names(out) <- stat
  spatial <- inherits(x,'SpatRaster')
  if (spatial) {
    total <- function(z) global(z,'sum',na.rm=TRUE)[1,1]
    smaller <- function(a,b) min(c(a,b))
  } else {
    total <- function(z) sum(z,na.rm=TRUE)
    smaller <- function(a,b) pmin(a,b)
  }

  # Earlier versions normalised each input before excluding unmatched cells.
  if ('BClegacy' %in% stat) {
    sx <- total(x)
    sy <- total(y)
    if (isTRUE(sx > 0) && isTRUE(sy > 0)) {
      a <- x/sx
      b <- y/sy
      den <- total(a+b)
      if (isTRUE(den > 0)) out['BClegacy'] <- total(smaller(a,b))/den
    }
    if (length(stat)==1L) return(out)
  }

  if (spatial && 'COR' %in% stat) {
    rows <- .nicheRows(x,TRUE)
    if (!is.null(rows)) {
      keep <- setdiff(stat,'BClegacy')
      out[keep] <- unlist(.nicheIntervals(x,y,1,keep,rows),use.names=FALSE)
      return(out)
    }
  }

  # Both normalising sums must refer to the same set of cells.
  if (spatial) {
    pair <- ifel(!is.na(x) & !is.na(y),c(x,y),NA)
    x <- pair[[1]]
    y <- pair[[2]]
    lim <- global(pair,'range',na.rm=TRUE)
    if (anyNA(lim)) return(out)
    sx <- total(x)
    sy <- total(y)
  } else {
    keep <- !is.na(x) & !is.na(y)
    if (!any(keep)) return(out)
    x <- x[keep]
    y <- y[keep]
    lim <- rbind(range(x),range(y))
    sx <- total(x)
    sy <- total(y)
  }
  if (any(!is.finite(as.matrix(lim))) || any(lim[,1] < 0))
    stop('Niche similarity requires finite non-negative suitability values.')
  if (sx <= 0 || sy <= 0) return(out)
  x <- x/sx
  y <- y/sy

  if ('D' %in% stat) out['D'] <- 1 - 0.5*total(abs(x-y))
  if (any(c('Imod','Icor') %in% stat)) {
    sq <- total((sqrt(x)-sqrt(y))^2)
    if ('Imod' %in% stat) out['Imod'] <- 1 - 0.5*sqrt(sq)
    if ('Icor' %in% stat) out['Icor'] <- 1 - 0.5*sq
  }
  if ('R' %in% stat) {
    out['R'] <- (total((x+y)*log(x+y))-total(x*log(x))-total(y*log(y)))/(2*log(2))
  }
  if ('O' %in% stat) out['O'] <- total(x*y)/sqrt(total(x^2)*total(y^2))
  if ('BC' %in% stat) out['BC'] <- 2*total(smaller(x,y))/total(x+y)
  if ('COR' %in% stat && all(lim[,1] < lim[,2])) {
    if (spatial) out['COR'] <- layerCor(c(x,y),.fcor,use='pairwise.complete.obs')[1,2]
    else out['COR'] <- .fcor(x,y)
  }
  out
}
#--------------
.nicheSimilarityV <- function(x,y,stat=.nicheStats()) {
  .nicheSimilarity(x,y,stat)
}
#----
# Large comparisons by suitability interval. Obtain the range and the
# normalising sums on paired cells before accumulating the overlap terms.
# Spearman ranks must span a whole interval, never just one raster block.
.nicheIntervals <- function(x,y,s,stat,rows) {
  out <- matrix(NA_real_,s,length(stat),dimnames=list(NULL,stat))
  ranks <- 'COR' %in% stat
  if (ranks) {
    folder <- tempfile('sdm-niche-',tmpdir=terra::terraOptions(print=FALSE)$tempdir)
    if (!dir.create(folder)) stop('Cannot create temporary files for niche ranks.')
    on.exit(unlink(folder,recursive=TRUE,expand=FALSE),add=TRUE)
    count <- numeric(s)
    xmin <- ymin <- rep(Inf,s)
    xmax <- ymax <- -xmin
    limit <- min(1e5,rows*ncol(x))
  }
  pair <- c(x,y)
  readStart(pair)
  on.exit(readStop(pair),add=TRUE)
  lim <- c(Inf,-Inf)
  paired <- 0
  sx <- sy <- numeric(s)
  sums <- matrix(0,s,9L)
  xlogx <- function(v) sum(v*log(v),na.rm=TRUE)
  # For one interval the first pass already knows group membership.
  passes <- if (s==1) c(1L,3L) else 1:3
  for (pass in passes) {
    for (row in seq.int(1,nrow(pair),by=rows)) {
      d <- readValues(pair,row,min(rows,nrow(pair)-row+1),mat=TRUE)
      keep <- stats::complete.cases(d)
      if (!any(keep)) next
      a <- d[keep,1]
      b <- d[keep,2]
      if (pass==1L) {
        if (any(!is.finite(a))) stop('The range of suitability in x must be finite.')
        if (any(stat!='BClegacy') && (any(!is.finite(b)) || any(a<0) || any(b<0)))
          stop('Niche similarity requires finite non-negative suitability values.')
        lim <- c(min(lim[1],a),max(lim[2],a))
        paired <- paired+length(a)
        if (s==1) {
          sx[1] <- sx[1]+sum(a)
          sy[1] <- sy[1]+sum(b)
        }
        next
      }
      if (s==1 || lim[1]==lim[2]) cells <- list('1'=seq_along(a))
      else cells <- split(seq_along(a),cut(a,breaks,include.lowest=TRUE,right=TRUE,labels=FALSE))
      for (key in names(cells)) {
        j <- as.integer(key)
        i <- cells[[key]]
        if (pass==2L) {
          sx[j] <- sx[j]+sum(a[i])
          sy[j] <- sy[j]+sum(b[i])
        } else if (isTRUE(sx[j]>0 && sy[j]>0)) {
          p <- a[i]/sx[j]
          q <- b[i]/sy[j]
          if (ranks) {
            # Canonicalise negative zero for the byte order used on disk.
            p <- p+0
            q <- q+0
            .nicheAppend(file.path(folder,key),p,q)
            count[j] <- count[j]+length(i)
            xmin[j] <- min(xmin[j],p)
            xmax[j] <- max(xmax[j],p)
            ymin[j] <- min(ymin[j],q)
            ymax[j] <- max(ymax[j],q)
          }
          z <- sums[j,]
          if ('D' %in% stat) z[1] <- z[1]+sum(abs(p-q))
          if (any(c('Imod','Icor') %in% stat)) z[2] <- z[2]+sum((sqrt(p)-sqrt(q))^2)
          if ('O' %in% stat) z[3:5] <- z[3:5]+c(sum(p*q),sum(p*p),sum(q*q))
          if (any(c('BC','BClegacy') %in% stat))
            z[6:7] <- z[6:7]+c(sum(pmin(p,q),na.rm=TRUE),sum(p+q,na.rm=TRUE))
          if ('R' %in% stat) z[8:9] <- z[8:9]+c(xlogx(p+q),xlogx(p)+xlogx(q))
          sums[j,] <- z
        }
      }
    }
    if (pass==1L) {
      if (!is.finite(lim[1])) return(as.data.frame(out))
      if (ranks && isTRUE(.sdmDiskSpace(folder)<32*paired))
        stop('Not enough temporary space for the paired values used to calculate Spearman ranks.')
      breaks <- seq(lim[1],lim[2],length.out=s+1)
    }
  }
  for (j in which(sx>0 & sy>0)) {
    z <- sums[j,]
    bc <- if (isTRUE(z[7]>0)) z[6]/z[7] else NA_real_
    ans <- c(D=1-0.5*z[1],Imod=1-0.5*sqrt(z[2]),Icor=1-0.5*z[2],
             O=z[3]/sqrt(z[4]*z[5]),BC=2*bc,R=(z[8]-z[9])/(2*log(2)),BClegacy=bc)
    if (ranks) ans['COR'] <- .nicheRanks(file.path(folder,j),count[j],limit,
                                         c(xmin[j],xmax[j]),c(ymin[j],ymax[j]))
    out[j,] <- ans[stat]
  }
  as.data.frame(out)
}
#----
.nicheSimilarityP <- function(x,y,s=3,stat=.nicheStats()) {
  if (!is.finite(s) || s < 1 || s != floor(s) || s >= .Machine$integer.max)
    stop('The number of splits must be a positive whole number.')
  rows <- .nicheRows(x,'COR' %in% stat)
  if (!is.null(rows)) return(.nicheIntervals(x,y,s,stat,rows))
  x <- values(x,mat=FALSE)
  y <- values(y,mat=FALSE)
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]
  y <- y[keep]
  out <- matrix(NA_real_,nrow=s,ncol=length(stat),dimnames=list(NULL,stat))
  if (length(x)) {
    if (any(!is.finite(x))) stop('The range of suitability in x must be finite.')
    lim <- range(x)
    if (s==1 || lim[1]==lim[2]) group <- rep(1L,length(x))
    else {
      breaks <- seq(lim[1],lim[2],length.out=s+1)
      group <- cut(x,breaks=breaks,include.lowest=TRUE,right=TRUE,labels=FALSE)
    }
    cells <- split(seq_along(group),group)
    for (i in names(cells)) {
      w <- cells[[i]]
      out[as.integer(i),] <- .nicheSimilarityV(x[w],y[w],stat)
    }
  }
  as.data.frame(out)
}

#----------
if (!isGeneric("nicheSimilarity")) {
  setGeneric("nicheSimilarity", function(x,y,stat=NULL,w=NULL,...)
    standardGeneric("nicheSimilarity"))
}

setMethod("nicheSimilarity", signature(x='SpatRaster',y='SpatRaster'),
          function(x,y,stat=NULL,w=NULL,...) {
            if (nlyr(x)!=1 || nlyr(y)!=1) stop('x and y should each have a single raster layer.')
            if (!terra::compareGeom(x,y,stopOnError=FALSE))
              stop('x and y must have matching grids and coordinate systems.')
            stat <- .nicheStats(stat)
            if (is.null(w)) return(.nicheSimilarity(x,y,stat))
            if (!is.numeric(w)) stop('w is not numeric!')
            if (length(w)==1L) {
              out <- .nicheSimilarityP(x,y,s=w,stat=stat)
              if (length(stat)==1L) return(out[[1]])
              return(out)
            }
            if (length(w)<30) stop('the number of cells specified in w are not enough!')
            w <- as.numeric(w)
            valid <- is.finite(w) & w==floor(w) & w>=1 & w<=ncell(x)
            if (!all(valid)) {
              if (sum(valid)<30 || sum(valid)<=length(w)/3)
                stop('Too few valid cell numbers in w.')
              warning('Invalid cell numbers in w are excluded.')
              w <- w[valid]
            }
            .nicheSimilarityV(x[w][,1],y[w][,1],stat)
          }
)
#---------
setMethod("nicheSimilarity", signature(x='SpatRaster',y='missing'),
          function(x,y,stat=NULL,w=NULL,...) {
            if (nlyr(x)!=2) stop('If y is missing, x should have two raster layers.')
            nicheSimilarity(x[[1]],x[[2]],stat=stat,w=w,...)
          }
)
#---------
setMethod("nicheSimilarity", signature(x='.nicheSpatRaster',y='.nicheSpatRaster'),
          function(x,y,stat=NULL,w=NULL,...) {
            nicheSimilarity(x@nicheRaster,y@nicheRaster,stat=stat,w=w,...)
          }
)
