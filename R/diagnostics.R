# Cached diagnostics shared by the R and graphical interfaces
# Date (last update): Dec. 2026
# Version 1.2
# Licence GPL v3
#---------

# An ensemble belongs to the collection of fits. A small reference environment
# lets a getter retain its result without assigning into the caller's workspace.
.newDiagnostics <- function(x,items=list()) {
  e <- new.env(parent=emptyenv())
  e$version <- 2L
  e$items <- items
  e$hits <- e$misses <- 0L
  attr(x,'diagnostics') <- NULL  # Earlier files used an informal attribute.
  x@modelCache <- e
  x
}

.diagnosticFit <- function(x,mi,i) {
  x@models[[as.character(mi$species[i])]][[as.character(mi$method[i])]][[as.character(mi$modelID[i])]]
}

# Detect edits through aliases using R's copy-on-modify references. Keep
# prediction inputs and evaluation scores for the requested fits only.
# Individual permutation scores are outputs, never inputs to a diagnostic.
.diagnosticState <- function(x,items) {
  mi <- x@run.info
  ids <- unlist(lapply(items,function(z) z$key$id),use.names=FALSE)
  rows <- which(mi$modelID %in% ids)
  inputs <- lapply(rows,function(i) {
    a <- attributes(.diagnosticFit(x,mi,i))
    a$varImportance <- a$errorLog <- NULL
    a
  })
  names(inputs) <- mi$modelID[rows]
  list(inputs=inputs,data=x@data,setting=x@setting,recordIDs=x@recordIDs,
       replicates=x@replicates,info=mi)
}

.diagnosticValid <- function(x,e) {
  if (!length(e$items)) return(FALSE)
  # Earlier live objects kept the complete collection in the snapshot.
  if (identical(e$version,1L))
    return(identical(e$state,list(x@models,x@data,x@setting,x@recordIDs,x@replicates,x@run.info)))
  identical(e$state,.diagnosticState(x,e$items))
}

.diagnosticStore <- function(x) {
  # Older objects loaded directly by readRDS still support uncached calls.
  if (!.hasSlot(x,'modelCache')) return(NULL)
  e <- x@modelCache
  if (!is.environment(e) || !isTRUE(e$version %in% 1:2)) return(NULL)
  # A direct readRDS of a write.sdm archive lacks the guard. On first
  # access discard the unverified entries, then cache fresh calculations.
  if (isTRUE(e$saved)) e$saved <- NULL
  if (!.diagnosticValid(x,e)) {
    e$items <- list()
    e$state <- NULL
  } else if (identical(e$version,1L)) {
    e$items <- .diagnosticKeys(e$items)
    e$state <- .diagnosticState(x,e$items)
  }
  e$version <- 2L
  e
}

# The two interfaces can supply equivalent settings in a different order.
.diagnosticSetting <- function(setting,id) {
  if (is.null(setting$id)) setting$id <- id
  if (is.numeric(setting$id)) setting$id <- as.numeric(setting$id)
  if (is.null(setting$method)) setting$method <- 'weighted'
  setting[order(names(setting))]
}

# An omitted partition and an explicit pooled request use the same rows.
.diagnosticKey <- function(key) {
  if (identical(key$type,'importance')) {
    key$ensemble <- TRUE
    if (is.null(key$wtest)) key$wtest <- 'pooled'
  }
  key
}

# Older archives may have both pooled and default scores. Keep the most
# recently used permutation result for each equivalent request.
.diagnosticKeys <- function(items) {
  for (i in seq_along(items)) items[[i]]$key <- .diagnosticKey(items[[i]]$key)
  items[!duplicated(lapply(items,function(z) z$key))]
}

# Only cache completed calculations. The 'value' promise is forced on a miss.
.diagnostic <- function(x,key,value,cache,refresh) {
  for (flag in list(cache,refresh))
    if (!is.logical(flag) || length(flag)!=1L || is.na(flag))
      stop('cache and refresh should each be TRUE or FALSE.')
  if (!cache || is.null(key)) return(value)
  e <- .diagnosticStore(x)
  if (is.null(e)) return(value)
  key <- .diagnosticKey(key)
  # Files can change independently of the object, including in a subset.
  mi <- x@run.info
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  # A user-defined prediction callback may depend on external mutable state.
  methods <- mi$method[mi$modelID %in% key$id]
  if (!all(methods %in% .sdmOptions$getOption('builtinMethods'))) return(value)
  paths <- vapply(match(key$id,mi$modelID),function(i) {
    fit <- .diagnosticFit(x,mi,i)
    if (inherits(fit@object,'.sdmDiskModel')) fit@object$file else ''
  },character(1))
  if (any(nzchar(paths))) {
    files <- file.info(paths[nzchar(paths)],extra_cols=FALSE)
    if (anyNA(files$size)) return(value)
    key$files <- files[,c('size','mtime','ctime'),drop=FALSE]
  }
  items <- e$items
  hit <- which(vapply(items,function(z) identical(z$key,key),logical(1)))
  if (length(hit) && !refresh) {
    e$hits <- e$hits+1L
    e$items <- c(items[hit],items[-hit])
    return(items[[hit]]$value)
  }
  e$misses <- e$misses+1L
  result <- force(value)
  if (is.null(result)) return(result)
  if (length(hit)) items <- items[-hit]
  bytes <- as.numeric(utils::object.size(result))+as.numeric(utils::object.size(key))
  if (bytes>16*1024^2) return(result)
  items <- c(list(list(key=key,value=result,bytes=bytes)),items)
  # Keep the most recent entries within both limits.
  keep <- seq_along(items)<=16L & cumsum(vapply(items,function(z) z$bytes,numeric(1)))<=16*1024^2
  e$items <- items[keep]
  e$state <- if (any(keep)) .diagnosticState(x,e$items)
  result
}

.cacheInfo <- function(x,clear=FALSE) {
  if (!is(x,'sdmModels')) stop('Supply an sdmModels object.')
  if (!is.logical(clear) || length(clear)!=1L || is.na(clear)) stop('clear should be TRUE or FALSE.')
  e <- .diagnosticStore(x)
  if (clear && !is.null(e)) {
    e$items <- list()
    e$state <- NULL
    e$hits <- e$misses <- 0L
  }
  list(entries=length(e$items),hits=if (is.null(e)) 0L else e$hits,
       misses=if (is.null(e)) 0L else e$misses,
       bytes=sum(vapply(e$items,function(z) z$bytes,numeric(1))))
}

# write.sdm saves only the small results. Rebuild the guard after read.sdm
# has adapted the data and relinked disk-backed fits.
.savedDiagnostics <- function(x) {
  e <- .diagnosticStore(x)
  items <- Filter(function(z) is.null(z$key$files),e$items)
  # Use a new environment so writing does not change the live cache.
  x <- .newDiagnostics(x,items)
  x@modelCache$saved <- TRUE
  x
}

.restoreDiagnostics <- function(x,from.file=FALSE) {
  items <- list()
  # Version 1 results are compatible with the earlier diagnostics attribute.
  e <- if (.hasSlot(x,'modelCache')) x@modelCache else attr(x,'diagnostics',exact=TRUE)
  if ((is.environment(e) || is.list(e)) && isTRUE(e$version %in% 1:2)) {
    saved <- from.file && (is.list(e) || isTRUE(e$saved))
    if (saved || .diagnosticValid(x,e))
      items <- .diagnosticKeys(e$items)
  }
  x <- .newDiagnostics(x,items)
  if (length(items)) x@modelCache$state <- .diagnosticState(x,items)
  x
}
