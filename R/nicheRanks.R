# Date (last update): Dec. 2026
# Version 1.0
# Licence GPL v3
#-------

# Binary runs contain paired doubles. Never round a suitability value or
# split a tie when ranking a group that exceeds one working block.
.nicheAppend <- function(path,x,y) {
  f <- file(path,'ab')
  on.exit(close(f))
  writeBin(as.double(rbind(x,y)),f)
}

.nicheRead <- function(path,n,limit,fun) {
  f <- file(path,'rb')
  on.exit(close(f))
  while (n>0) {
    m <- min(n,limit)
    d <- readBin(f,double(),n=2*m)
    if (length(d)!=2*m) stop('Incomplete temporary file for niche ranks.')
    dim(d) <- c(2,m)
    fun(d[1,],d[2,])
    n <- n-m
  }
}

# For finite nonnegative doubles the most significant byte comes first
# in big-endian order. Branch on the first byte that differs. Each branch
# fixes at least one more byte, even with highly skewed distributions.
.nicheSplit <- function(path,n,limit,lim) {
  keys <- matrix(writeBin(as.double(lim),raw(),endian='big'),nrow=8L)
  byte <- which(keys[,1]!=keys[,2])[1]
  size <- numeric(256)
  lo <- rep(Inf,256)
  hi <- -lo
  .nicheRead(path,n,limit,function(x,y) {
    rawx <- writeBin(x,raw(),endian='big')
    key <- 1L+as.integer(rawx[seq.int(byte,length(rawx),by=8L)])
    groups <- split(seq_along(key),key)
    for (name in names(groups)) {
      i <- groups[[name]]
      j <- as.integer(name)
      z <- x[i]
      .nicheAppend(paste0(path,'.',name),z,y[i])
      size[j] <<- size[j]+length(i)
      lo[j] <<- min(lo[j],z)
      hi[j] <<- max(hi[j],z)
    }
  })
  list(size=size,lo=lo,hi=hi)
}

.nicheOrder <- function(path,n,limit,lim,offset,emit) {
  if (n<=limit || lim[1]==lim[2]) {
    .nicheRead(path,n,limit,function(x,y) {
      # Even one tied value can occupy more than a block.
      r <- if (lim[1]==lim[2]) rep((n+1)/2,length(x)) else rank(x)
      emit(r+offset,y)
    })
    unlink(path,expand=FALSE)
  } else {
    z <- .nicheSplit(path,n,limit,lim)
    unlink(path,expand=FALSE)
    for (i in which(z$size>0)) {
      .nicheOrder(paste0(path,'.',i),z$size[i],limit,c(z$lo[i],z$hi[i]),offset,emit)
      offset <- offset+z$size[i]
    }
  }
}

.nicheRanks <- function(path,n,limit,xlim,ylim) {
  if (xlim[1]==xlim[2] || ylim[1]==ylim[2]) return(NA_real_)
  if (n<=limit) {
    d <- readBin(path,double(),n=2*n)
    if (length(d)!=2*n) stop('Incomplete temporary file for niche ranks.')
    dim(d) <- c(2,n)
    return(.fcor(d[1,],d[2,]))
  }
  # The first ordering carries the second value with each centred rank.
  # The second carries that rank, so no cell-index table or join is needed.
  second <- paste0(path,'.y')
  middle <- (n+1)/2
  .nicheOrder(path,n,limit,xlim,0,function(rx,y) .nicheAppend(second,y,rx-middle))
  xx <- yy <- xy <- 0
  .nicheOrder(second,n,limit,ylim,0,function(ry,x) {
    y <- ry-middle
    xx <<- xx+sum(x*x)
    yy <<- yy+sum(y*y)
    xy <<- xy+sum(x*y)
  })
  max(-1,min(1,xy/sqrt(xx*yy)))
}
