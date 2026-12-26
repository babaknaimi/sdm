# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.8
# Licence GPL v3
#--------

# Historical species records predate the optional numerical slot.
.readSpecies <- function(x) {
  for (i in seq_along(x@species)) {
    if (!.hasSlot(x@species[[i]],'numerical')) x@species[[i]]@numerical <- NULL
  }
  x
}

if (!isGeneric("read.sdm")) {
  setGeneric("read.sdm", function(filename,...)
    standardGeneric("read.sdm"))
}


setMethod('read.sdm', signature(filename='character'),
          function(filename,...) {
            o <- readRDS(file=filename,...)
            if (!isS4(o) || !inherits(o,c('sdmdata','sdmModels','.sdmCorSetting'))) stop('the file is not a sdm object!')
            if (is(o,'sdmdata')) o <- .readSpecies(o)
            if (is(o,'sdmModels')) {
              o@data <- .readSpecies(o@data)
              o <- .relinkModels(o,filename)
              .checkRangerScores(o)
              o <- .restoreDiagnostics(o,from.file=TRUE)
            }
            o
          }
)

if (!isGeneric("write.sdm")) {
  setGeneric("write.sdm", function(x,filename,overwrite=FALSE,...)
    standardGeneric("write.sdm"))
}


# For simple additive formulas, only the saved copy needs a small environment.
# Respect private transformations, model calls and user callbacks.
.compactFormula <- function(x) {
  if (is(x,'sdmModels')) {
    x@data <- .compactFormula(x@data)
    x@setting <- .compactFormula(x@setting)
  } else if (.hasSlot(x,'sdmFormula') && is(x@sdmFormula,'sdmFormula')) {
    f <- x@sdmFormula@formula
    simple <- function(z) is.name(z) ||
      (is.call(z) && identical(z[[1]],as.name('+')) && length(z)==3L &&
       simple(z[[2]]) && simple(z[[3]]))
    if (inherits(f,'formula') && length(f)==3L && simple(f[[2]]) && simple(f[[3]]))
      environment(x@sdmFormula@formula) <- asNamespace('stats')
  }
  x
}

# Serialize in the destination directory before replacing an existing file.
.writeSdm <- function(x,filename,ext,overwrite=FALSE,...,compact=FALSE) {
  if (!is.logical(compact) || length(compact)!=1L || is.na(compact))
    stop('compact must be TRUE or FALSE')
  if (is(x,'sdmModels')) x <- .savedDiagnostics(x)
  if (compact) x <- .compactFormula(x)
  if (length(filename) != 1L || is.na(filename) || !nzchar(trimws(filename)))
    stop('filename must be a non-empty path')
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite))
    stop('overwrite must be TRUE or FALSE')
  filename <- trimws(filename)
  if (!endsWith(filename,ext)) filename <- paste0(filename,ext)
  if (!overwrite && file.exists(filename)) stop('a file with the same name exists; choose different name or use overwrite=TRUE')
  tmp <- tempfile(tmpdir=dirname(filename))
  on.exit(unlink(tmp,expand=FALSE))
  if (is(x,'sdmModels')) x <- .packModels(x)
  saveRDS(x,file=tmp,...)
  if ((!overwrite && file.exists(filename)) || !file.rename(tmp,filename))
    stop('could not save the sdm object to ',filename)
  invisible(NULL)
}

setMethod('write.sdm', signature(x='sdmModels',filename='character'),
          function(x,filename,overwrite=FALSE,...) {
            .writeSdm(x,filename,'.sdm',overwrite,...)
          }
)
setMethod('write.sdm', signature(x='sdmdata',filename='character'),
          function(x,filename,overwrite=FALSE,...) {
            .writeSdm(x,filename,'.sdd',overwrite,...)
          }
)
setMethod('write.sdm', signature(x='.sdmCorSetting',filename='character'),
          function(x,filename,overwrite=FALSE,...) {
            .writeSdm(x,filename,'.sds',overwrite,...)
          }
)

# New predictions cannot correct evaluations or importance saved in older
# models. Avoid loading all fits just to open a disk-backed index.
.checkRangerScores <- function(x,id=NULL) {
  tab <- x@run.info
  rows <- which(tab$method=='ranger' & tab$success)
  if (!is.null(id)) rows <- rows[tab$modelID[rows] %in% id]
  if (!length(rows)) return(invisible(NULL))
  check <- vapply(rows,function(i) {
    sp <- as.character(tab$species[i])
    model <- x@models[[sp]][['ranger']][[as.character(tab$modelID[i])]]
    if (is.null(model) || identical(attr(model,'presenceClass',exact=TRUE),'1')) return(FALSE)
    fit <- model@object
    if (inherits(fit,'.sdmDiskModel'))
      return(!isTRUE(x@setting@distribution[[sp]] %in% c('gaussian','poisson')))
    if (!inherits(fit,'ranger') || !identical(fit$treetype,'Probability estimation')) return(FALSE)
    # For older factor fits verify the actual probability matrix separately.
    !is.null(fit$forest$levels) || !identical(as.character(fit$forest$class.values),c('0','1'))
  },logical(1))
  if (any(check)) warning('Check older ranger model IDs ',paste(tab$modelID[rows[check]],collapse=', '),
    '. Stored evaluations and importance may use the wrong class. Verify the presence column and recompute affected results before using weights or thresholds.',
    call.=FALSE)
  invisible(NULL)
}
