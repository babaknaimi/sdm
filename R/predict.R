# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 4.15
# Licence GPL v3



.getlevels <- function(x) {
  o <- NULL
  if (inherits(x,'sdmdata')) {
    if (!is.null(x@factors)) {
      o <- x@factors
      names(o) <- o
      o <- lapply(o,function(i) levels(x@features[[i]]))
    }
  } else if (inherits(x,'sdmModels')) {
    
    if (!is.null(x@data@factors)) {
      o <- x@data@factors
      names(o) <- o
      o <- lapply(o,function(i) levels(x@data@features[[i]]))
    }
  } else if (inherits(x,'data.frame')) {
    f <- .where(is.factor,x)
    if (any(f)) {
      f <- names(f)[f]
      o <- vector('list',length(f))
      names(o) <- f
      for (i in seq_along(o)) o[[i]] <- levels(x[[f[i]]])
    }
  }
  o
}
#-------------
.combinePredChunks <- function(ds, nmid) {
  lapply(seq_len(nmid),function(j) {
    parts <- lapply(ds,function(x) if (inherits(x,'try-error')) x else x[[j]])
    # Keep one complete error per failed model, including its condition.
    failed <- which(vapply(parts,inherits,logical(1),'try-error'))
    if (length(failed)) return(parts[[failed[1]]])
    unlist(parts,use.names=FALSE)
  })
}
#--------

.getTotal.object.size <- function() {
  # only the size of objects in R_GlobalEnv
  paste(as.character(round(sum(unlist(lapply(ls(all.names = TRUE,envir=parent.frame()),function(x) object.size(get(x)))))/1024/1024/1024,4)),'Gb')
}

#-----------
.raster2df <- function(x,level) {
  d <- data.frame(cellnr=1:ncell(x),as.data.frame(x))
  bb <- rep(TRUE,nrow(d))
  for (i in 2:ncol(d)) bb <- bb & !is.na(d[,i])
  if (length(which(bb)) == 0) stop('raster object has no data...!')
  d <- d[bb,]
  rm(bb)

  if (!missing(level) && !is.null(level) && all(names(level) %in% names(d))) {
    n <- names(level)
    for (i in seq_along(n)) {
      l <- level[[i]]
      u <- sort(unique(d[,n[i]]))
      d[,n[i]] <- factor(d[,n[i]])
      levels(d[,n[i]]) <- l
    }
  }
  d
}
#----------------

.generateName <- function(x) {
  paste(c(x,'_',sample(c(letters,1:9),6,replace=T)),collapse='')
}
#-----
.domClass <- function(v) {
  # decreasing sort of dominant classes in a character vector
  v <- as.character(v)
  u <- unique(v)
  names(u) <- u
  u <- unlist(lapply(u,function(x) length(which(v == x))))
  names(u)[order(u,decreasing = TRUE)]
}
#---------
if (!isGeneric("predict")) {
  setGeneric("predict", function(object, ...)
    standardGeneric("predict"))
}	
# 



.generateWLP <- function(x,newdata,w=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,parallelSetting=NULL,trainingRows=FALSE) {
  
  
  mi <- .getModel.info(x,w=w,species=species,method=method,replication=replication,run=run)
  
  s <- mi$success
  
  if (!all(s)) {
    if (!any(s)) stop('There is no model objects that were successfully fitted!')
    if (length(which(!s)) == 1) {
      warning(paste('1 model from the total of',length(s),'models was NOT successfully fitted, so it is excluded in prediction!'))
    } else {
      warning(paste(length(which(!s)),'models from the total of',length(s),'models were NOT successfully fitted, so they are excluded in prediction!'))
    }
    
    mi <- mi[s,]
    
  }
  mi <- mi[,1:5]
  #-----------
  nr <- nrow(mi)
  if (nr == 0) stop('the specified models do not exist!')
  mi$splitFrame <- FALSE
  for (i in seq_len(nr)) {
    model <- x@models[[as.character(mi$species[i])]][[as.character(mi$method[i])]][[as.character(mi$modelID[i])]]
    mi$splitFrame[i] <- !is.null(attr(model,'featureFrame',exact=TRUE))
    if (!trainingRows && isTRUE(attr(model,'trainingOffset',exact=TRUE))) {
      stop('A training offset vector cannot be reused for new rows. Refit with offset(log(effort)) in the formula.')
    }
  }
  species <- as.character(unique(mi[,2]))
  
  m <- unique(as.character(mi[,3]))
  #----
  w <- new('.workloadPredict',featFrame=.predictionFeatureFrame(x@setting@featureFrame),distribution=x@setting@distribution,runTasks=mi,parallelSetting=parallelSetting)
  
  
  #w$newdata$raster <- NULL
  
  if (inherits(newdata,'data.frame')) {
    n <- colnames(newdata)
    if (!all(x@setting@featureFrame@predictors %in% n)) stop('the newdata does not contain some or all of the predictor variables required by the model...!')
    
  } else if (inherits(newdata,'Raster') || inherits(newdata,'SpatRaster')) {
    n <- names(newdata)
    if (!all(x@setting@featureFrame@predictors %in% n)) stop('the newdata does not contain some or all of the predictor variables required by the model...!')
    
  } else stop('newdata should be a Raster* (or SpatRaster) object or a data.frame...!')
  
  
  w$funs <- .sdmMethods$getPredictFunctions(m)
  w$arguments <- .sdmMethods$getPredictArguments(m)
  for (mo in m) {
    # Recover explicit overrides in objects saved before per-model settings were stored.
    u <- x@setting@modelSettings[[mo]]
    j <- which(tolower(names(u)) %in% c('predictsettings','predictsetting','predictset'))
    if (length(j)==1 && is.list(u[[j]])) {
      p <- u[[j]]
      w$arguments[[mo]]$settings[names(p)] <- p
    }
    data <- .sdmMethods$getDataArgumentNames(mo)$predict
    a <- .methodParams(w$funs[[mo]],w$arguments[[mo]]$params,data,predict=TRUE)
    w$funs[[mo]] <- a$fun
    w$arguments[[mo]]$params <- a$params
    w$arguments[[mo]]$data <- data
  }

  # Keep the original ID keys, even when only a few fits were selected.
  obj <- list()
  for (sp in species) {
    rows <- mi[mi$species==sp,,drop=FALSE]
    for (mo in unique(as.character(rows$method))) {
      ids <- as.character(rows$modelID[rows$method==mo])
      obj[[sp]][[mo]] <- x@models[[sp]][[mo]][ids]
    }
  }
  w$obj <- obj
  w$runTasks$species <- as.character(w$runTasks$species)
  w$runTasks$method <- as.character(w$runTasks$method)
  w$runTasks$mIDChar <- as.character(mi[,1])
  w
}

# A private, call-specific entry on each socket worker. In particular, keep
# a caller's workspace intact, including objects named w and mid.
.predictionJobs <- new.env(parent=emptyenv())
.startPrediction <- function(key,w) {
  if (exists(key,.predictionJobs,inherits=FALSE)) stop('Duplicate prediction key.')
  assign(key,.unpackWorkload(w),.predictionJobs)
  NULL
}
.endPrediction <- function(key) {
  if (exists(key,.predictionJobs,inherits=FALSE)) rm(list=key,envir=.predictionJobs)
  NULL
}
#---------
.preparePrediction <- function(pool,key,w) {
  started <- try(parallel::clusterCall(pool$cl,.startPrediction,key,.packWorkload(w)),silent=TRUE)
  if (!inherits(started,'try-error')) pool$key <- key
  else {
    if (pool$options$strict) stop('Could not retain the prediction workload. ',as.character(started))
    warning('Could not retain the prediction workload on the workers. ',as.character(started),call.=FALSE)
  }
  pool
}
#---------
.predictRows <- function(d,w,mid) {
  if (is.character(w)) w <- get(w,.predictionJobs,inherits=FALSE)
  w$predictMID(mid,.frame=d)
}
.predictModel <- function(id,w,d) {
  if (is.character(w)) w <- get(w,.predictionJobs,inherits=FALSE)
  w$predictID(id,.frame=d)
}
#---------
.predictStrategy <- function(pool,p,n) {
  if (is.null(pool)) return('data')
  if (length(p@strategy) && p@strategy!='auto') return(p@strategy)
  if (isTRUE(pool$fork) && n>=pool$ncore) 'model' else 'data'
}
#---------
.predictFrame <- function(d,w,mid,pool,p) {
  if (is.null(pool) || isTRUE(pool$state$serial) || !nrow(d)) return(w$predictMID(mid,.frame=d))
  model <- if (is.null(pool$key)) w else pool$key
  if (.predictStrategy(pool,p,length(mid))=='data') {
    # Contiguous nonempty parts, with at most one row difference.
    n <- min(nrow(d),pool$ncore)
    if (.independentRows(w)) {
      sizes <- nrow(d)%/%n+(seq_len(n)<=nrow(d)%%n)
      part <- rep.int(seq_len(n),sizes)
    } else part <- ceiling(seq_len(nrow(d))/ceiling(nrow(d)/n))
    parts <- split(d,part)
    z <- try(.workerApply(pool,parts,.predictRows,w=model,mid=mid),silent=TRUE)
    if (!inherits(z,'try-error')) return(.combinePredChunks(z,length(mid)))
  } else {
    z <- try(.workerApply(pool,mid,.predictModel,w=model,d=d),silent=TRUE)
    if (!inherits(z,'try-error')) return(z)
  }
  if (isTRUE(pool$options$strict)) stop('Parallel prediction failed. ',as.character(z),call.=FALSE)
  if (!is.null(pool$state)) pool$state$serial <- TRUE
  warning('Parallel prediction failed. Retrying sequentially. ',as.character(z),call.=FALSE)
  w$predictMID(mid,.frame=d)
}
#---------
.checkPredictionOptions <- function(batchSize,memoryLimit,report) {
  if (!is.null(batchSize) && (!is.numeric(batchSize) || length(batchSize)!=1L ||
      is.na(batchSize) || batchSize<1 || batchSize!=floor(batchSize)))
    stop('batchSize must be a positive whole number of rows or Inf.')
  if (!is.null(memoryLimit) && (!is.numeric(memoryLimit) || length(memoryLimit)!=1L ||
      !is.finite(memoryLimit) || memoryLimit<=0))
    stop('memoryLimit must be a positive number of MiB.')
  if (!is.logical(report) || length(report)!=1L || is.na(report)) stop('report must be TRUE or FALSE.')
}
#---------
.predictTable <- function(d,w,mid,pool,batchSize) {
  if (is.null(batchSize) || nrow(d)<=batchSize)
    return(.predictFrame(w$prepareFrame(d),w,mid,pool,w$parallelSetting))
  if (!is.null(pool) && pool$method=='parallel' && .independentRows(w) && !isTRUE(pool$state$serial)) {
    key <- basename(tempfile('sdm-table-'))
    on.exit(try(parallel::clusterCall(pool$cl,.endPrediction,key),silent=TRUE),add=TRUE)
    pool <- .preparePrediction(pool,key,w)
  }
  parts <- lapply(seq(1,nrow(d),by=batchSize),function(first) {
    last <- min(nrow(d),first+batchSize-1)
    z <- .predictFrame(w$prepareFrame(d[first:last,,drop=FALSE]),w,mid,pool,w$parallelSetting)
    ok <- !vapply(z,inherits,logical(1),'try-error')
    if (any(lengths(z)[ok]!=last-first+1)) stop('Unexpected number of predictions in a batch.')
    z
  })
  .combinePredChunks(parts,length(mid))
}
#---------
# Positions in the prediction list are independent of the model IDs.
.predictionValues <- function(z,groups,n,cells=seq_len(n)) {
  v <- matrix(NA_real_,n,length(groups))
  if (!length(cells)) return(v)
  if (any(lengths(z) != length(cells)))
    stop('The number of predictions does not match the number of input rows.')
  for (j in seq_along(groups)) {
    k <- groups[[j]]
    if (length(k)==1) v[cells,j] <- z[[k]]
    else v[cells,j] <- rowMeans(do.call(cbind,z[k]),na.rm=TRUE)
  }
  v
}
#---------
# Write under the destination directory. A failed block must never truncate
# an existing result. Some raster drivers create more than one file.
.commitPrediction <- function(folder,filename,overwrite,inputs) {
  files <- list.files(folder,all.files=TRUE,no..=TRUE)
  from <- file.path(folder,files)
  to <- file.path(dirname(filename),files)
  if (!filename %in% to || any(dir.exists(from))) stop('Unsupported raster output layout.')
  # An old auxiliary file or overview may describe the previous raster.
  old <- to
  if (file.exists(filename)) old <- unique(c(old,paste0(filename,c('.aux.xml','.ovr','.msk'))))
  old <- old[file.exists(old)]
  if (length(old)) {
    if (!overwrite || any(dir.exists(old))) stop('An output file already exists.')
    if (any(normalizePath(old) %in% inputs)) stop('Cannot overwrite an input file.')
  }
  backup <- tempfile('.sdm-backup-',tmpdir=dirname(filename))
  saved <- moved <- 0L
  if (length(old) && !dir.create(backup)) stop('Cannot preserve the previous raster.')
  on.exit({
    if (moved) unlink(to[seq_len(moved)],expand=FALSE)
    for (i in seq_len(saved)) {
      if (!file.rename(file.path(backup,basename(old[i])),old[i]))
        warning('Could not restore ',old[i],'. Its backup is in ',backup)
    }
    if (length(old) && !length(list.files(backup,all.files=TRUE,no..=TRUE))) unlink(backup,recursive=TRUE,expand=FALSE)
  })
  for (i in seq_along(old)) {
    if (!file.rename(old[i],file.path(backup,basename(old[i])))) stop('Cannot preserve ',old[i])
    saved <- i
  }
  for (i in seq_along(to)) {
    if (!file.rename(from[i],to[i])) stop('Cannot save ',to[i])
    moved <- i
  }
  out <- rast(filename)
  on.exit(NULL)
  if (length(old)) unlink(backup,recursive=TRUE,expand=FALSE)
  out
}
#---------
# A change in the number of records seen by a user method or transformation
# may change its predictions. Keep the existing blocks unless explicitly opted in.
.independentRows <- function(w) {
  !any(w$runTasks$splitFrame) && .plainPredictionFrame(w$featFrame) &&
    all(w$runTasks$method %in% c('glm','gam','rf','ranger','rpart','cart','brt'))
}
#---------
.predictionWidth <- function(w,n) {
  # Fitted smooths and factors can have many more columns than the input.
  width <- if (.plainPredictionFrame(w$featFrame)) n else max(2*n,sum(lengths(w$featFrame@categorical)))
  for (sp in w$obj) for (mo in sp) for (model in mo) {
    fit <- model@object
    if (is.list(fit) && !inherits(fit,'.sdmDiskModel'))
      width <- max(width,length(fit[['coefficients']]),length(fit[['xNames']]))
  }
  width
}
#---------
.rasterPass <- function(x,w,mid,groups,pool,filename,rnames,fullnames,...,
                        batchSize=NULL,memoryLimit=NULL,report=FALSE) {
  nc <- ncol(x)
  workers <- if (is.null(pool)) 0 else pool$ncore
  strategy <- .predictStrategy(pool,w$parallelSetting,length(mid))
  safe <- .independentRows(w)
  auto <- is.null(batchSize)
  if (auto) {
    batchSize <- Inf
    if (safe && (is.null(pool) || pool$method=='parallel'))
      batchSize <- 1e5*if (strategy=='data') max(1,workers) else 1
  }
  # Bound reads by all cells and calls by complete rows, including wide rasters.
  limit <- max(1,floor(4e6/nc/max(nlyr(x),length(mid))))
  target <- min(limit*nc,batchSize)
  if (is.null(memoryLimit)) memoryLimit <- Inf
  opt <- terra::terraOptions(print=FALSE)
  args <- list(...)
  for (key in c('memfrac','memmax','todisk','tempdir')) {
    # As in terra, an explicit write option takes precedence.
    if (!is.null(args$wopt[[key]])) {
      opt[[key]] <- args$wopt[[key]]
      args[[key]] <- NULL
    } else if (!is.null(args[[key]])) opt[[key]] <- args[[key]]
  }
  large <- as.double(nrow(x))*nc*max(nlyr(x),length(mid))>=1e6
  width <- .predictionWidth(w,nlyr(x))
  plan <- function(refresh=FALSE) {
    mem <- .sdmMemory(checkHeap=large && !refresh,checkPressure=large || refresh)
    allowance <- Inf
    if (workers && !is.null(pool$info) && !isTRUE(pool$state$serial)) {
      allowance <- pool$allowance
      if (refresh) {
        latest <- try(parallel::clusterCall(pool$cl,.workerRoom),silent=TRUE)
        if (!inherits(latest,'try-error')) allowance <- min(allowance,.workerAllowance(latest))
        else if (pool$options$strict) stop('Cannot refresh worker memory. ',as.character(latest))
      }
    }
    .sdmPlan(nrow(x),nc,nlyr(x),features=width,models=length(mid),outputs=length(groups),
             workerHeapMiB=allowance,
             workers=workers,capMiB=memoryLimit,target=target,strategy=strategy,
             memory=mem,terraOptions=opt,file=refresh || nzchar(filename))
  }
  size <- plan()
  # terra may use a temporary file even when the planner allows memory.
  if (!nzchar(filename) && is.null(args$datatype) && is.null(args$wopt$datatype))
    args$datatype <- 'FLT8S'
  if (size$storage=='file') {
    if (!nzchar(filename)) {
      # The small-file threshold in terra can otherwise override a low budget.
      args$todisk <- TRUE
      if (!is.null(args$wopt$todisk)) args$wopt$todisk <- NULL
    }
    folder <- if (nzchar(filename)) dirname(filename) else opt$tempdir
    space <- .sdmDiskSpace(folder)
    if (isTRUE(space<=0)) stop("No free space in the output directory.")
    if (is.finite(space) && space<as.double(nrow(x))*nc*length(groups)*8)
      warning('Free space is below the uncompressed double precision estimate for the output.')
  }
  out <- rast(x,nlyrs=length(groups))
  names(out) <- rnames
  metags(out) <- cbind(rnames,fullnames)
  copies <- 2+ceiling((nlyr(x)+length(mid))/length(groups))
  b <- do.call(writeStart,c(list(x=out,filename=filename,n=copies),args))
  done <- FALSE
  on.exit(if (!done) {
    try(writeStop(out),silent=TRUE)
    if (!nzchar(filename)) {
      paths <- sources(out)
      for (f in paths[nzchar(paths)]) unlink(c(f,paste0(f,'.aux.xml')),expand=FALSE)
    }
  })
  rows <- min(size$rows,limit)
  if (report) message('Raster plan: ',size$source,', ',round(size$budgetMiB,2),' MiB budget, ',
                      if (any(nzchar(sources(out)))) 'file' else 'memory',' output, up to ',min(rows,max(b$nrows)),' grid rows per read, ',
                      min(batchSize,rows*nc,max(b$nrows)*nc),' complete cells per batch, ',
                      workers,' workers',if (workers) paste0(' by ',strategy) else '', '.')
  # A stable socket pool can reuse read-only fitted objects for this pass.
  # Registered backends are free to schedule later calls on different workers.
  if (safe && workers>0 && pool$method=='parallel' && !isTRUE(pool$state$serial) &&
      (b$n>1 || rows<nrow(x) || nc>batchSize)) {
    key <- basename(tempfile('sdm-job-'))
    on.exit(try(parallel::clusterCall(pool$cl,.endPrediction,key),silent=TRUE),add=TRUE)
    pool <- .preparePrediction(pool,key,w)
  }
  check <- proc.time()[['elapsed']]+5
  for (i in seq_len(b$n)) {
    row <- b$row[i]
    end <- row+b$nrows[i]
    while (row<end) {
      if (proc.time()[['elapsed']]>=check) {
        # The result and any live models are already resident at this point.
        current <- plan(TRUE)
        if (current$rows<rows && report) message('Reducing the next read to ',current$rows,' rows.')
        rows <- min(rows,current$rows)
        check <- proc.time()[['elapsed']]+5
      }
      if (!safe && auto && min(limit,end-row)>rows)
        stop('The memory budget requires smaller batches. For row-independent predictions specify batchSize explicitly.')
      nr <- min(rows,end-row)
      d <- readValues(x,row,nr,dataframe=TRUE)
      cells <- which(stats::complete.cases(d))
      n <- length(cells)
      if (!n || n>batchSize) v <- matrix(NA_real_,nr*nc,length(groups))
      j <- 0
      while (j<n) {
        last <- min(n,j+batchSize)
        ids <- if (n<=batchSize) cells else cells[seq.int(j+1,last)]
        frame <- if (length(ids)==nrow(d)) d else d[ids,,drop=FALSE]
        z <- .predictFrame(w$prepareFrame(frame),w,mid,pool,w$parallelSetting)
        failed <- which(vapply(z,inherits,logical(1),'try-error'))
        if (length(failed)) {
          errors <- lapply(failed,function(k) paste('Model',mid[k],'at raster row',row,
                                                     'batch position',j+1,as.character(z[[k]])))
          return(list(failed=failed,errors=errors))
        }
        if (n<=batchSize) v <- .predictionValues(z,groups,nr*nc,ids)
        else v[ids,] <- .predictionValues(z,groups,length(ids))
        j <- last
        frame <- z <- NULL
      }
      if (isFALSE(writeValues(out,as.vector(v),row,nr))) stop('Failed to write raster block at row ',row)
      d <- v <- cells <- NULL
      row <- row+nr
    }
  }
  out <- writeStop(out)
  done <- TRUE
  list(out=out)
}
#---------
.predictRaster <- function(x,w,mid,groups,pool,filename,overwrite,rnames,fullnames,...,batchSize=NULL,memoryLimit=NULL,report=FALSE) {
  target <- ''
  if (nzchar(filename)) {
    filename <- file.path(normalizePath(dirname(filename),mustWork=TRUE),basename(filename))
    if (dir.exists(filename)) stop('The output filename is a directory.')
    paths <- sources(x)
    paths <- unique(paths[!is.na(paths) & nzchar(paths)])
    inputs <- normalizePath(paths,mustWork=FALSE)
    if (file.exists(filename) && normalizePath(filename) %in% inputs)
      stop('Cannot overwrite an input file.')
    folder <- tempfile('.sdm-raster-',tmpdir=dirname(filename))
    if (!dir.create(folder)) stop('Cannot create a temporary output directory.')
    on.exit(unlink(folder,recursive=TRUE,expand=FALSE),add=TRUE)
    target <- file.path(folder,basename(filename))
  }
  pred <- w$featFrame@predictors
  if (length(pred) && any(!names(x) %in% pred)) x <- x[[pred]]
  readStart(x)
  on.exit(readStop(x),add=TRUE)
  active <- seq_along(mid)
  errors <- list()
  repeat {
    idx <- lapply(groups,function(k) match(intersect(k,active),active))
    keep <- lengths(idx)>0
    ans <- .rasterPass(x,w,mid[active],idx[keep],pool,target,rnames[keep],fullnames[keep],...,
                       batchSize=batchSize,memoryLimit=memoryLimit,report=report)
    if (is.null(ans$failed)) break
    # A model failing in a late block must also be removed from earlier
    # cells and from replicate means. Only retry the surviving models.
    errors <- c(errors,ans$errors)
    active <- active[-ans$failed]
    if (!length(active)) stop('Error in prediction. ',as.character(errors[[1]]))
    if (nzchar(target)) unlink(list.files(folder,full.names=TRUE,all.files=TRUE,no..=TRUE),expand=FALSE)
  }
  if (length(errors)) warning('Failed prediction for ',length(errors),' models (out of ',length(mid),')...!')
  if (nzchar(target)) ans$out <- suspendInterrupts(.commitPrediction(folder,filename,overwrite,inputs))
  list(out=ans$out,errors=errors)
}
#---------
# Recognise the plural spelling used for fitting and the older worker count.
# Keep these options out of the raster writer and reject conflicting requests.
.predictionParallel <- function(parallelSetting,parallelSettings,ncore,nc) {
  args <- list(parallelSetting,parallelSettings,ncore,nc)
  selected <- which(!vapply(args,is.null,logical(1)))
  if (!length(selected)) return(NULL)
  if (length(selected)>1L) stop('Specify only one parallel setting or worker count.')
  if (selected>2L) list(ncore=args[[selected]]) else args[[selected]]
}
#---------
setMethod('predict', signature(object='sdmModels'), 
          function(object, newdata, filename="",id=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,mean=FALSE,overwrite=FALSE,parallelSetting=NULL,err=FALSE,...,batchSize=NULL,memoryLimit=NULL,report=FALSE,parallelSettings=NULL,ncore=NULL,nc=NULL) {
            if (missing(newdata)) stop('newdata is missing...')
            .checkPredictionOptions(batchSize,memoryLimit,report)
            if (inherits(newdata,'data.frame') && !is.null(memoryLimit))
              stop('memoryLimit is for rasters. Use batchSize for a data frame.')
            if (missing(overwrite)) overwrite <- FALSE
            if (missing(filename)) filename <- ""
            if (!is.character(filename) || length(filename)!=1 || is.na(filename))
              stop('Provide one output filename or an empty string.')
            
            parallelSetting <- .predictionParallel(parallelSetting,parallelSettings,ncore,nc)
            #---
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            #---
            if (missing(method) || is.null(method)) method <- object@setting@methods
            pkgs <- .methodPackages(method)
            ww <- .loadLib(pkgs)
            if (!all(ww)) {
              if (!any(ww)) {
                stop(paste('There is no installed packages rquired by the selected methods. Package names:',paste(unlist(pkgs),collapse=', ')))
              } else {
                warning(paste('There is no installed packages rquired by the methods:',paste(object@setting@methods[!ww],collapse=', '),'; These methods are excluded! The packages need to be installed for these methods:',paste(unlist(pkgs[!ww]),collapse=', ')))
                method <- method[ww] 
              }
            }
            
            if (inherits(newdata,c("Raster","SpatRaster"))) filename <- trimws(path.expand(filename))
            if (filename != "") {
              index <- attr(object,'modelFile',exact=TRUE)
              if (!is.null(index) && file.exists(filename)) {
                target <- normalizePath(filename)
                if (dirname(target)==dirname(normalizePath(index,mustWork=FALSE)) &&
                    grepl('^(models[.]sdm|m_[0-9]+[.]rds)$',basename(target)))
                  stop('Cannot overwrite a fitted model or its index.')
              }
              if (file.exists(filename) && !overwrite) stop('filename exists... (use overwrite=TRUE or use a different filename!)')
            }
            #----
            if (!is.null(parallelSetting)) parallelSetting <- .parallelOptions(parallelSetting,prediction=TRUE)
            #----
            if (inherits(newdata,'Raster')) newdata <- rast(newdata)
            #-----
            w <- .generateWLP(x = object,newdata=newdata,w=id,species=species,method=method,replication=replication,run=run,parallelSetting=parallelSetting)
            
            mid <- w$runTasks$modelID
            #----
            nr <- nrow(w$runTasks)
            ###############################
            
            pool <- .workerPool(parallelSetting,names(w$funs))
            if (!is.null(pool)) {
              closePool <- pool$close
              on.exit(closePool(),add=TRUE)
              w$parallelSetting@cl <- NULL
              pool$state <- new.env(parent=emptyenv())
            }
            repeated <- (inherits(newdata,'SpatRaster') ||
                         (!is.null(batchSize) && nrow(newdata)>batchSize)) && .independentRows(w)
            .cacheFits(w,pool,repeated,memoryLimit,report)
            if (!is.null(pool) && isTRUE(pool$state$serial)) pool <- NULL
            #---------
            rnames <- fullnames <- c()
            errLog <- list()
            
            if (nr > 1 && mean && !is.na(w$runTasks$replication[1]) && length(unique(w$runTasks$replicationID)) > 1) {
              .mi <- w$runTasks[0,c(2:4)]
              for (.sp in unique(w$runTasks$species)) {
                .tmp <- w$runTasks[w$runTasks$species == .sp,]
                for (.me in unique(.tmp$method)) {
                  .tmp2 <- .tmp[.tmp$method == .me,]
                  .mi <- rbind(.mi,data.frame(species=.sp,method=.me,replication=unique(.tmp2$replication)))
                }
              }
              nr <- nrow(.mi)
              
              for (j in 1:nr) {
                rnames <- c(rnames,paste0('sp_',.mi$species[j],'__m_',.mi$method[j],paste0('__re_',paste(strsplit(.mi$replication[j],'')[[1]][1:4],collapse=''))))
                fullnames <- c(fullnames,paste0('species_',.mi$species[j],'-method_',.mi$method[j],paste0('-replication (Mean)_',.mi$replication[j])))
              }
            } else {
              mean <- FALSE
              for (j in 1:nr) {
                rnames <- c(rnames,paste('id_',w$runTasks$modelID[j],'__sp_',w$runTasks$species[j],'__m_',w$runTasks$method[j],if (!is.na(w$runTasks$replication[j])) paste('__re_',paste(strsplit(w$runTasks$replication[j],'')[[1]][1:4],collapse=''),sep=''),sep=''))
                fullnames <- c(fullnames,paste('id_',w$runTasks$modelID[j],'-species_',w$runTasks$species[j],'-method_',w$runTasks$method[j],if (!is.na(w$runTasks$replication[j])) paste('-replication_',w$runTasks$replication[j],sep=''),sep=''))
              }
            }
            #---------
            
            if (mean) {
              groups <- lapply(seq_len(nrow(.mi)),function(j) {
                which(w$runTasks$species == .mi$species[j] & w$runTasks$method == .mi$method[j] &
                        w$runTasks$replication == .mi$replication[j])
              })
            } else groups <- as.list(seq_along(mid))

            if (inherits(newdata,'SpatRaster')) {
              ans <- .predictRaster(newdata,w,mid,groups,pool,filename,overwrite,rnames,fullnames,...,
                                    batchSize=batchSize,memoryLimit=memoryLimit,report=report)
              .out <- ans$out
              errLog <- ans$errors
            } else if (inherits(newdata,'data.frame')) {
              if (report) message('Table rows: ',nrow(newdata),'. Batch size: ',
                                  if (is.null(batchSize)) nrow(newdata) else min(batchSize,nrow(newdata)))
              z <- .predictTable(newdata,w,mid,pool,batchSize)
              ok <- !vapply(z,inherits,logical(1),'try-error')
              errLog <- z[!ok]
              if (!any(ok)) stop('Error in prediction for model ',mid[1],'. ',as.character(z[[1]]))
              if (!all(ok)) {
                pos <- which(ok)
                groups <- lapply(groups,function(k) match(k[ok[k]],pos))
                z <- z[ok]
              }
              keep <- lengths(groups)>0
              if (!all(keep)) warning('Failed prediction for ',sum(!keep),' models (out of ',nr,')...!')
              .out <- .predictionValues(z,groups[keep],nrow(newdata))
              colnames(.out) <- rnames[keep]
              .out <- data.frame(.out)
              if (filename != "") write.csv(.out,filename,row.names = FALSE)
            }

            if (err && length(errLog) > 0) {
              for (i in seq_along(errLog)) cat(errLog[[i]],'\n')
            }
            
            
            return(.out)
          }
)
