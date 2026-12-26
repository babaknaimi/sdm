# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.0
# Licence GPL v3
#---------

# The optional ps helpers report bytes. All planning allowances are in MiB.
.sdmDiskSpace <- function(directory) {
  if (is.character(directory) && length(directory)==1L && isTRUE(dir.exists(directory)) &&
      requireNamespace('ps',quietly=TRUE)) {
    n <- try(suppressWarnings(ps::ps_disk_usage(directory)$available[1]),silent=TRUE)
    if (.mValid(n) && is.finite(n)) return(as.double(n))
  }
  NA_real_
}
#---------
.mRead <- function(f) tryCatch(suppressWarnings(readLines(f,warn=FALSE)),
                               error=function(e) character())
.mRun <- function(bin,args=character()) {
  z <- try(suppressWarnings(system2(bin,args,stdout=TRUE,stderr=FALSE)),silent=TRUE)
  if (inherits(z,'try-error') || !is.null(attr(z,'status'))) character() else z
}
.mValue <- function(x) if (length(x)) suppressWarnings(as.numeric(x[1])) else NA_real_
.mValid <- function(x) is.numeric(x) && length(x)==1L && !is.na(x) && x>=0
#---------
.mDarwin <- function(x) {
  # vm_stat includes speculative pages in the raw free count.
  page <- .mValue(sub('.*page size of ([0-9]+) bytes.*','\\1',x[1]))
  pages <- function(key) .mValue(sub('.*: *','',grep(paste0('^Pages ',key,':'),x,value=TRUE)))*page
  free <- pages('free')
  list(total=NA_real_,avail=free+pages('inactive'),free=free-pages('speculative'))
}
#---------
.mCgroup <- function(read=.mRead) {
  groups <- read('/proc/self/cgroup')
  if (!length(groups)) return(NA_real_)
  v1 <- grep('^[^:]*:([^:]*,)?memory(,[^:]*)?:',groups,value=TRUE)
  v2 <- grep('^0::',groups,value=TRUE)
  if (!length(v1) && !length(v2)) return(Inf)
  legacy <- length(v1)>0
  root <- if (legacy) '/sys/fs/cgroup/memory' else '/sys/fs/cgroup'
  path <- sub('^[^:]*:[^:]*:','',if (legacy) v1[1] else v2[1])
  # Resolve nonstandard mounts and a mount rooted at a subtree.
  info <- read('/proc/self/mountinfo')
  info <- if (legacy) grep(' - cgroup [^ ]+ [^ ]*\\bmemory\\b',info,value=TRUE) else
    grep(' - cgroup2 ',info,fixed=TRUE,value=TRUE)
  if (length(info)) {
    fields <- strsplit(info[1],' ',fixed=TRUE)[[1]]
    if (length(fields)<5L) return(NA_real_)
    mount <- fields[4]
    root <- fields[5]
    if (mount!='/' && (path==mount || startsWith(path,paste0(mount,'/'))))
      path <- substring(path,nchar(mount)+1L)
  }
  # A cgroup namespace can expose a relative path outside its visible root.
  # Never traverse '..'. Check at least the visible limit in that case.
  path <- sub('^/+','',path)
  unknown <- any(strsplit(path,'/',fixed=TRUE)[[1]]=='..')
  dir <- if (unknown || !nzchar(path)) root else file.path(root,path)
  bound <- Inf
  limits <- if (legacy) 'memory.limit_in_bytes' else c('memory.max','memory.high')
  usage <- if (legacy) 'memory.usage_in_bytes' else 'memory.current'
  repeat {
    vals <- vapply(limits,function(key) {
      line <- read(file.path(dir,key))
      if (identical(line,'max')) Inf else .mValue(line)
    },numeric(1))
    # A true v2 root ordinarily has no limit or usage files.
    if (!legacy && dir==root && all(is.na(vals)) &&
        length(read(file.path(dir,'cgroup.controllers')))) break
    if (anyNA(vals) || any(vals<0,na.rm=TRUE)) unknown <- TRUE
    limit <- min(c(Inf,vals[which(vals>=0)]))
    if (is.finite(limit)) {
      used <- .mValue(read(file.path(dir,usage)))
      if (.mValid(used)) bound <- min(bound,max(0,limit-used)/2^20)
      else unknown <- TRUE
    }
    if (dir==root) break
    if (dir==dirname(dir)) {
      unknown <- TRUE
      break
    }
    dir <- dirname(dir)
  }
  if (unknown) return(structure(min(bound,256),fallback=TRUE))
  bound
}
#---------
.sdmMemory <- function(checkHeap=FALSE,checkPressure=TRUE,os=Sys.info()[['sysname']],
                       read=.mRead,run=.mRun,
                       probe=function() {
                         if (isNamespaceLoaded('ps') || requireNamespace('ps',quietly=TRUE))
                           ps::ps_system_memory()
                       }) {
  total <- avail <- free <- NA_real_
  source <- pressure <- 'unknown'
  quota <- heap <- Inf
  fallback <- FALSE
  if (identical(os,'Linux')) {
    lines <- read('/proc/meminfo')
    getKB <- function(key) .mValue(sub(' kB.*','',sub('.*: *','',
      grep(paste0('^',key,':'),lines,value=TRUE))))/1024
    total <- getKB('MemTotal')
    avail <- getKB('MemAvailable')
    free <- getKB('MemFree')
    quota <- .mCgroup(read)
    fallback <- isTRUE(attr(quota,'fallback')) || !.mValid(quota)
    quota <- if (.mValid(quota)) as.double(quota) else 256
    source <- 'MemAvailable'
  }
  if (!.mValid(avail)) {
    z <- tryCatch(probe(),error=function(e) NULL)
    if (!is.null(z) && .mValid(z$avail)) source <- 'ps'
    else if (identical(os,'Darwin')) {
      z <- .mDarwin(run('/usr/bin/vm_stat'))
      source <- 'vm_stat'
    }
    if (!is.null(z)) {
      if (.mValid(z$total)) total <- z$total/2^20
      if (.mValid(z$avail)) avail <- z$avail/2^20
      if (.mValid(z$free)) free <- z$free/2^20
    }
  }
  # Query pressure once at startup for large projections, never in the
  # hot loop. Older versions of macOS may not expose this counter.
  if (checkPressure && identical(os,'Darwin')) {
    level <- run('/usr/sbin/sysctl',c('-n','kern.memorystatus_vm_pressure_level'))
    if (length(level)) pressure <- switch(level[1],'1'='normal','2'='warning',
                                          '4'='critical','unknown')
  }
  if (checkHeap) {
    limit <- get0('mem.maxVSize',envir=baseenv(),mode='function')
    if (!is.null(limit) && is.finite(limit()))
      heap <- max(0,limit()-gc()['Vcells','used']*8/2^20)
  }
  # Inactive macOS pages can be costly to reclaim. Discount them at normal
  # pressure. Use the immediately free amount if the level is unknown.
  usable <- avail
  if (identical(os,'Darwin') && .mValid(free) && .mValid(avail))
    usable <- min(avail,free+if (pressure=='normal') 0.25*max(0,avail-free) else 0)
  if (!.mValid(usable) || !is.finite(usable)) {
    if (.mValid(free) && is.finite(free)) {
      source <- 'free'
      usable <- free
    } else {
      # Missing OS counters are not evidence of unlimited memory.
      source <- 'fallback'
      fallback <- TRUE
      usable <- 256
    }
  }
  if (pressure=='critical') usable <- 0
  list(os=os,source=source,total=total,available=avail,free=free,pressure=pressure,
       usable=usable,quota=quota,heap=heap,fallback=fallback)
}
#---------
# Estimate incremental memory for the controller and already running workers.
# Budget one host only. Remote workers should never add to the host's budget.
.sdmPlan <- function(nrows,ncols,predictors,features=predictors,models=1,outputs=models,
                     workers=0,capMiB=Inf,target=1e5,strategy=c('data','model'),
                     memory=.sdmMemory(),terraOptions=NULL,file=FALSE,
                     reserveMiB=256,controllerMiB=NULL,workerMiB=NULL,workerHeapMiB=Inf,
                     scratchBytes=256) {
  strategy <- match.arg(strategy)
  dims <- list(nrows,ncols,predictors,features,models,outputs,workers)
  if (!all(vapply(dims,function(v) .mValid(v) && is.finite(v) && v==floor(v),logical(1))) ||
      min(unlist(dims[1:6]))<1 || !.mValid(target) || target<1 || target!=floor(target))
    stop('Check dimensions, worker count and chunk target.')
  sizes <- list(capMiB,reserveMiB,workerHeapMiB,scratchBytes)
  if (!all(vapply(sizes,.mValid,logical(1))) ||
      (!is.null(controllerMiB) && !.mValid(controllerMiB)) ||
      (!is.null(workerMiB) && !.mValid(workerMiB)))
    stop('Invalid memory allowance.')
  nrows <- as.double(nrows)
  ncols <- as.double(ncols)
  frac <- 0.5
  if (.mValid(terraOptions$memfrac)) frac <- min(frac,terraOptions$memfrac)
  terraMiB <- if (isTRUE(terraOptions$memmax>0)) terraOptions$memmax*1024 else Inf
  if (!.mValid(memory$usable) || !is.finite(memory$usable) ||
      !.mValid(memory$quota) || !.mValid(memory$heap))
    stop('Invalid memory snapshot.')
  room <- min(memory$usable,memory$quota)
  if (identical(memory$pressure,'critical')) stop('Critical memory pressure. Defer prediction.')
  if (identical(memory$pressure,'warning')) frac <- min(frac,0.15)
  # terra accepts a zero fraction to force disk processing. Keep a small
  # working buffer for the R data frame, bounded by the other limits.
  if (frac==0) {
    file <- TRUE
    capMiB <- min(capMiB,16)
    frac <- 0.1
  }
  budget <- min(capMiB,(room-min(reserveMiB,room/4))*frac,terraMiB*frac)
  if (!is.finite(budget) || budget<=0) stop('No working memory after reserves.')
  if (is.null(controllerMiB)) controllerMiB <- min(4,budget/5)
  if (is.null(workerMiB)) workerMiB <- min(8,budget/5/max(1,workers))
  # Source, subset and copies, design and model matrix, row indices,
  # prediction list, grouped results, output and method scratch.
  controller <- 8*(3*predictors+3*features+3*models+2*outputs+6)+scratchBytes
  worker <- 8*(4*features+2*models+4)+scratchBytes
  if (workers>0) controller <- controller+8*(2*features+2*models)
  active <- if (strategy=='model') min(workers,models) else workers
  # Data partitions may round up by one cell per worker. In model mode
  # each active process needs a copy of the complete frame.
  multiplier <- if (!workers) 0 else if (strategy=='data') 1 else active
  fixed <- controllerMiB+workers*workerMiB+if (workers && strategy=='data') workers*worker/2^20 else 0
  perCell <- controller+multiplier*worker
  result <- 16*nrows*ncols*outputs/2^20
  rowsFor <- function(keep) {
    host <- (budget-fixed-keep)*2^20/perCell
    main <- (memory$heap-controllerMiB-keep)*2^20/controller
    child <- if (workers) floor((workerHeapMiB-workerMiB)*2^20/worker)*
      (if (strategy=='data') workers else 1) else Inf
    max(0,min(nrows,floor(min(host,main,child,.Machine$integer.max)/ncols)))
  }
  maxRows <- rowsFor(0)
  if (maxRows<1) stop('Insufficient memory for one raster row. Reduce workers or use column tiles.')
  goal <- min(nrows,max(1,floor(target/ncols)))
  disk <- file || isTRUE(terraOptions$todisk) || rowsFor(result)<min(goal,maxRows)
  keep <- if (disk) 0 else result
  ceilingRows <- rowsFor(keep)
  rows <- min(goal,ceilingRows)
  list(storage=if (disk) 'file' else 'memory',budgetMiB=budget,
       fullBlockFits=ceilingRows==nrows,maxRows=ceilingRows,rows=rows,
       cells=rows*ncols,blocks=ceiling(nrows/rows),bytesPerCell=perCell,
       estimatedMiB=fixed+keep+rows*ncols*perCell/2^20,
       source=memory$source,fallback=isTRUE(memory$fallback),pressure=memory$pressure)
}
