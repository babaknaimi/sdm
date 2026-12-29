# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.1
# Licence GPL v3
#---------

.forkConflict <- function(gui=.Platform$GUI,studio=Sys.getenv('RSTUDIO'),
                          java=isNamespaceLoaded('rJava'),interactiveSession=interactive()) {
  interactiveSession || studio=='1' || tolower(gui) %in% c('aqua','rgui','rstudio','embedded') || java
}
#---------
# Keep extra controls outside the class definition so previously saved settings
# can still be read. An old settings object uses the defaults here.
.workerOptions <- function(p) {
  opt <- attr(p,'execution',exact=TRUE)
  if (is.null(opt)) opt <- list(schedule='auto',strict=FALSE,report=FALSE,cache=64)
  opt
}
#---------
# This function must travel without relying on the worker's version of sdm.
.workerVersions <- function(packages,controller=NULL) {
  # PSOCK starts a clean R session. Runtime changes to .libPaths() and
  # library(sdm,lib.loc=...) in the calling session do not travel with it.
  local <- !is.null(controller) && !is.na(controller$host) &&
    identical(Sys.info()[['nodename']],controller$host)
  if (local) {
    old <- .libPaths()
    if (controller$restore) {
      if ('include.site' %in% names(formals(.libPaths)))
        on.exit(.libPaths(old,include.site=FALSE))
      else on.exit(.libPaths(old))
    }
    .libPaths(c(controller$paths,old))
  }
  vapply(packages,function(pkg) {
    # Never unload a namespace on a supplied cluster. Validate the version
    # already running there, even when another version is first on disk.
    if (!isNamespaceLoaded(pkg)) {
      lib <- if (local && pkg=='sdm') controller$lib else NULL
      if (!requireNamespace(pkg,lib.loc=lib,quietly=TRUE)) return(NA_character_)
    }
    as.character(getNamespaceVersion(pkg))
  },character(1))
}
environment(.workerVersions) <- baseenv()
#---------
.workerRoom <- function() {
  m <- .sdmMemory(checkHeap=TRUE)
  room <- min(m$usable,m$quota)
  if (m$pressure=='critical') room <- 0
  if (m$pressure=='warning') room <- room*.3
  list(host=Sys.info()[['nodename']],pid=Sys.getpid(),R=as.character(getRversion()),
       room=room,heap=m$heap,source=m$source,
       threads=Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
                            'VECLIB_MAXIMUM_THREADS'),unset='?'))
}
#---------
# Divide the available memory of a host among its workers. Separate machines
# do not increase the memory available to the controller.
.workerAllowance <- function(info) {
  host <- vapply(info,'[[',character(1),'host')
  slots <- vapply(host,function(h) sum(host==h),integer(1))
  room <- vapply(info,'[[',numeric(1),'room')
  heap <- vapply(info,'[[',numeric(1),'heap')
  min(heap,pmax(0,room-pmin(room/4,256))/slots*.5)
}
#---------
.checkPool <- function(cl,pkgs,options,own=FALSE) {
  packages <- unique(c('sdm','terra',unlist(pkgs,use.names=FALSE)))
  expected <- .workerVersions(packages)
  lib <- dirname(getNamespaceInfo(asNamespace('sdm'),'path'))
  controller <- list(host=Sys.info()[['nodename']],lib=lib,paths=unique(c(.libPaths(),lib)),
                     restore=!own)
  versions <- parallel::clusterCall(cl,.workerVersions,packages,controller)
  for (j in seq_along(versions)) {
    v <- versions[[j]]
    if (anyNA(v)) stop('Worker ',j,' cannot load ',paste(names(v)[is.na(v)],collapse=', '),'.')
    changed <- names(v)[which(v!=expected)]
    if (length(changed)) {
      msg <- paste0('Worker ',j,' has a different package version for ',
                    paste(paste0(changed,' (worker ',v[changed],', controller ',expected[changed],')'),
                          collapse=', '),'. Restart workers with matching libraries.')
      if ('sdm' %in% changed || options$strict) stop(msg)
      warning(msg,call.=FALSE)
    }
  }
  info <- parallel::clusterCall(cl,.workerRoom)
  if (.workerAllowance(info)<=0) stop('No working memory available on a worker.')
  if (options$report) {
    message('Controller packages: ',paste(names(expected),expected,collapse=', '))
    for (x in info) message(x$host,' PID ',x$pid,', R ',x$R,', ',round(x$room,1),
                            ' MiB host headroom (',x$source,'), threads ',
                            paste(names(x$threads),x$threads,sep='=',collapse=', '),'.')
  }
  info
}
#---------
# A fresh marker is visible only on a shared and writable store. Use one
# decision for the entire call, including clusters with mixed mount points.
.sharedStore <- function(pool,store) {
  if (is.null(store) || is.null(pool)) return(TRUE)
  if (is.null(pool$cl)) return(FALSE)
  marker <- tempfile('.share-',tmpdir=store)
  on.exit(unlink(marker,expand=FALSE))
  writeLines(basename(marker),marker)
  all(unlist(parallel::clusterCall(pool$cl,.checkStore,marker)))
}
.checkStore <- function(path) {
  file.access(dirname(path),2L)==0L && file.exists(path) &&
    isTRUE(tryCatch(identical(readLines(path,warn=FALSE),basename(path)),error=function(e) FALSE))
}
#---------
.trainingJobs <- new.env(parent=emptyenv())
.startTraining <- function(key,w) {
  if (exists(key,.trainingJobs,inherits=FALSE)) stop('Duplicate training key.')
  assign(key,.unpackWorkload(w),.trainingJobs)
  NULL
}
.endTraining <- function(key) {
  if (exists(key,.trainingJobs,inherits=FALSE)) rm(list=key,envir=.trainingJobs)
  NULL
}
.workerFit <- function(ids,key,store,compress) {
  w <- get(key,.trainingJobs,inherits=FALSE)
  out <- .fitGroup(ids,w,store,compress)
  attr(out,'worker') <- paste0(Sys.info()[['nodename']], '/', Sys.getpid())
  out
}
#---------
.fitTasks <- function(pool,groups,w,store,compress) {
  if (is.null(pool)) return(.workerApply(NULL,groups,.fitGroup,w=w,store=store,compress=compress))
  shared <- .sharedStore(pool,store)
  dest <- if (shared) store else NULL
  stable <- pool$method=='parallel'
  if (stable) {
    key <- basename(tempfile('sdm-fit-'))
    on.exit(try(parallel::clusterCall(pool$cl,.endTraining,key),silent=TRUE),add=TRUE)
    parallel::clusterCall(pool$cl,.startTraining,key,.packWorkload(w))
    schedule <- pool$options$schedule
    lb <- schedule=='dynamic' || (schedule=='auto' && length(groups)>pool$ncore)
    if (pool$options$report) message('Fitting ',length(groups),' groups on ',pool$ncore,
        ' workers using ',if (lb) 'dynamic' else 'static',' scheduling.',
        if (!shared) ' Writing returned fits on the controller.' else '')
  }
  # Bound the number of completed groups returned from private disks. Keep
  # only the index in memory after the controller saves each fit.
  n <- length(groups)
  results <- vector('list',n)
  step <- if (shared) n else pool$ncore
  if (!n) return(results)
  workers <- character(n)
  for (first in seq(1,n,by=step)) {
    j <- seq.int(first,min(first+step-1,n))
    if (stable) {
      run <- if (lb) parallel::clusterApplyLB else parallel::parLapply
      z <- run(pool$cl,groups[j],.workerFit,key=key,store=dest,compress=compress)
      workers[j] <- vapply(z,attr,character(1),'worker')
    } else z <- .workerApply(pool,groups[j],.fitGroup,w=w,store=dest,compress=compress)
    if (!shared) z <- lapply(z,function(a) lapply(a,.storeModel,store=store,compress=compress))
    results[j] <- z
  }
  if (stable && pool$options$report) {
    counts <- table(workers)
    message('Fit groups completed: ',paste(names(counts),counts,sep=' = ',collapse=', '),'.')
  }
  results
}
#---------
.workerFiles <- function(paths) {
  file.access(paths,4L)==0L & !dir.exists(paths)
}
#---------
# Keep the saved index untouched. An unshared file needs a portable copy
# before dispatch. Otherwise reuse small fits only for repeated predictions.
.cacheFits <- function(w,pool,repeatCalls,limit=NULL,report=FALSE) {
  tab <- w$runTasks
  refs <- lapply(seq_len(nrow(tab)),function(i)
    w$obj[[tab$species[i]]][[tab$method[i]]][[tab$mIDChar[i]]]@object)
  whichDisk <- which(vapply(refs,inherits,logical(1),'.sdmDiskModel'))
  if (!length(whichDisk)) return(invisible(NULL))
  paths <- vapply(refs[whichDisk],'[[',character(1),'file')
  shared <- rep(TRUE,length(paths))
  stable <- !is.null(pool) && pool$method=='parallel'
  if (stable) shared <- Reduce('&',parallel::clusterCall(pool$cl,.workerFiles,paths))
  if (all(shared) && !repeatCalls) return(invisible(NULL))
  m <- .sdmMemory()
  copies <- if (stable) 1+pool$ncore else 1
  cap <- min(64,min(m$usable,m$quota)/8/copies)
  if (stable) cap <- min(pool$options$cache,pool$allowance/4,min(m$usable,m$quota)/8/copies)
  if (!is.null(limit)) cap <- min(cap,limit/4/copies)
  bytes <- cap*2^20
  count <- 0L
  # Give inaccessible files priority. A compressed file's size is only a
  # first screen, so also check the in-memory estimate after each read.
  for (j in order(shared)) {
    if (shared[j] && (!repeatCalls || (!is.null(pool) && !stable))) next
    i <- whichDisk[j]
    sp <- tab$species[i]
    mo <- tab$method[i]
    id <- tab$mIDChar[i]
    model <- w$obj[[sp]][[mo]][[id]]
    stored <- file.size(paths[j])
    size <- Inf
    if (isTRUE(stored<=bytes) && bytes>0) {
      fit <- .modelObject(model)
      size <- max(stored,as.numeric(object.size(fit)))
    }
    if (size>bytes) {
      if (shared[j]) next
      msg <- paste0('Model ',id,' is unavailable on a worker and exceeds the transfer allowance.')
      if (pool$options$strict) stop(msg)
      warning(msg,' Predicting locally.',call.=FALSE)
      pool$state$serial <- TRUE
      break
    }
    model@object <- fit
    w$obj[[sp]][[mo]][[id]] <- model
    count <- count+1L
    bytes <- bytes-size
  }
  if (report || (stable && pool$options$report))
    message('Loaded ',count,' of ',length(paths),' selected disk fits on the controller. ',
            sum(!shared),' unavailable on at least one worker.')
  invisible(NULL)
}
