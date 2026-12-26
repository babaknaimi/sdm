# Core regression checks using only required dependencies.
# Date (last update): Dec. 2026
# Version 1.4

library(sdm)

local({
  set.seed(421)
  d <- data.frame(a=runif(120),b=rnorm(120))
  d$sp <- rbinom(120,1,plogis(2*d$a-.5*d$b-1))
  d$count <- rpois(120,exp(.5+d$a-.2*d$b))
  d$height <- d$a+.5*d$b+rnorm(120)
  train <- d[1:96,]
  test <- d[97:120,]
  x <- sdmData(sp+count+height~a+b,train,test=test,
               responseType=c(sp='occurrence',count='count',height='continuous'))
  m <- sdm(sp+count+height~a+b,x,'glm',seed=121,var.importance=FALSE)
  equal <- function(a,b) isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-8))
  p <- predict(m,test)
  stopifnot(ncol(p)==3L,all(getModelInfo(m)$success))
  for (sp in c('sp','count','height')) {
    id <- getModelId(m,species=sp)
    fam <- switch(sp,sp=binomial(),count=poisson(),height=gaussian())
    g <- glm(reformulate(c('a','b'),response=sp),family=fam,data=train)
    stopifnot(length(id)==1L,equal(p[[id]],predict(g,test,type='response')))
  }

  # Duplicated draws count towards training size. Test rows are the complement.
  b <- sdm(sp~a+b,x,'glm',seed=130,replication='boot',n=2,var.importance=FALSE)
  for (i in 1:2) {
    a <- getReplication(b,id=i,index=TRUE,test=FALSE)
    z <- getReplication(b,id=i,index=TRUE)
    stopifnot(length(a)==96L,anyDuplicated(a)>0L,setequal(z,setdiff(1:96,a)),
              equal(coef(getModelObject(b,id=i)),coef(glm(sp~a+b,data=train[a,],family=binomial()))))
  }
  path <- tempfile(fileext='.sdm')
  write.sdm(b,path)
  back <- read.sdm(path)
  stopifnot(identical(back@replicates,b@replicates),
            equal(as.matrix(predict(back,test)),as.matrix(predict(b,test))))

  # Signed and zero ensemble weights, including an observation with a missing prediction.
  q <- predict(b,test)
  q[1,1] <- NA
  for (w in list(c(-.1,.4),c(0,.5),c(0,0),c(-1,-1),c(1,2))) {
    z <- ensemble(b,q,setting=list(weight=w))[[1]]
    if (min(w)<=0) w <- w+(0.1-min(w))
    expected <- apply(q,1,stats::weighted.mean,w=w,na.rm=TRUE)
    stopifnot(equal(z,expected))
  }

  # Reversing the requested IDs and their weights together preserves the curve.
  curve <- function(ids,w) getResponseCurve(b,id='ensemble',setting=list(id=ids,weight=w),
                                           size=12)@response[['a']][,2]
  stopifnot(equal(curve(2:1,c(.4,-.1)),curve(1:2,c(-.1,.4))))

  # Two tied scores with opposite outcomes contribute half a pair.
  z <- evaluates(c(0,0,1,1),c(.1,.4,.4,.9))
  stopifnot(z@statistics$AUC==.875,nrow(z@threshold_based)==15L)
  r <- terra::rast(nrows=4,ncols=6,nlyrs=2,vals=as.matrix(test[c('a','b')]),names=c('a','b'))
  out <- predict(m,r)
  stopifnot(equal(terra::values(out),as.matrix(p)))
})

# Round 12A. Exercise both limits, including a row wider than the batch.
local({
  set.seed(732)
  x <- data.frame(a=runif(116),b=rnorm(116))
  x$y <- rbinom(nrow(x),1,plogis(x$a-x$b))
  fit <- sdm(y~a+b,sdmData(y~a+b,x),'glm',var.importance=FALSE)
  r <- terra::rast(nrows=4,ncols=29,nlyrs=2,names=c('a','b'))
  x$a[1:29] <- NA
  x$b[c(33,81)] <- NA
  terra::values(r) <- as.matrix(x[1:2])
  tab <- predict(fit,x,batchSize=11)
  z <- predict(fit,r,batchSize=11,memoryLimit=8)
  stopifnot(isTRUE(all.equal(as.numeric(terra::values(z)),tab[[1]],tolerance=1e-10)),
            inherits(try(predict(fit,r,batchSize=0),silent=TRUE),'try-error'))
})

# Round 14. Complete-cell PCA and retained split-specific training projections.
local({
  d <- cbind(a=c(NA,7,1,2,3,4),b=c(9,NA,2,1,4,3))
  r <- terra::rast(nrows=2,ncols=3,nlyrs=2,vals=d,names=colnames(d))
  z <- pca(r)
  v <- terra::values(z@data)
  ref <- stats::prcomp(d[3:6,],scale.=TRUE)
  stopifnot(all(is.na(v[1:2,])),z@scaled,identical(names(z@data),c('PC1','PC2')),
            max(abs(abs(v[3:6,])-abs(ref$x)))<1e-10)
  set.seed(421)
  x <- data.frame(a=rnorm(100),b=rnorm(100),z=runif(100))
  x$y <- x$a+x$b+x$z+rnorm(100)
  m <- sdm(y~pca(a+b,n=1)+poly(z,2),sdmData(y~.,x),'glm',
           replication='boot',n=2,seed=421,var.importance=FALSE)
  info <- getModelInfo(m,pca=TRUE)
  stopifnot(all(info$success),all(info$pca),all(info$pcaComponents=='PC1'),
            all(info$pcaVariance>.49 & info$pcaVariance<=1),
            'PC1' %in% names(coef(getModelObject(m,1))))
})

# Fixed folds, table alignment and optional compact persistence.
local({
  set.seed(155)
  x <- data.frame(y=rep(0:1,30),a=rnorm(60),b=rnorm(60))
  block <- rep(1:3,each=20)
  m <- sdm(y~a+b,sdmData(y~a+b,x),'glm',cv.folds=block,seed=10,var.importance=FALSE)
  for (i in 1:3) stopifnot(identical(getReplication(m,id=i,index=TRUE),which(block==i)))
  ev <- m@models[[1]][[1]][[1]]@evaluation$test.dep
  tab <- getFromNamespace('.guiStatistics','sdm')(ev)
  stopifnot(identical(tab$Statistic,c(names(ev@statistics),'Calibration')),
            tab$Value[tab$Statistic=='Deviance']==ev@statistics$Deviance)
  path <- tempfile(fileext='.sdm')
  write.sdm(m,path,compact=TRUE)
  stopifnot(identical(predict(m,x),predict(read.sdm(path),x)))
})
