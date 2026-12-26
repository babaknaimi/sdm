# Author: Babak Naimi, naimi.b@gmail.com
# Date:  June 2018
# Last update:  Dec. 2026
# Version 1.6
# Licence GPL v3

.getModel.info <- function(x,w=NULL,species=NULL,method=NULL,replication=NULL,run=NULL) {
  if (missing(w) || is.null(w)) {
    
    w1 <- w2 <- w3 <- w4 <- TRUE
    if (!is.null(species)) {
      species <- .pmatch(species,unique(as.character(x@run.info[,2])))
      w1 <- x@run.info[,2] %in% species
    }
    
    if (!is.null(method)) {
      method <- .methodFix(method)
      w2 <- x@run.info[,3] %in% method
    }
    
    
    if (!is.null(replication)) {
      if (length(x@replicates) != 0) {
        replication <- .replicate.methodFix(replication)
        w3 <- x@run.info[,4] %in% replication
      }
    }
    
    if (!is.null(run) && length(x@replicates)) {
      w4 <- rep(FALSE,nrow(x@run.info))
      for (sp in names(x@replicates)) {
        r <- vapply(x@replicates[[sp]],function(z) z$method,character(1))
        id <- unlist(lapply(split(seq_along(r),r),function(z) z[seq_along(z) %in% run]))
        w4 <- w4 | (x@run.info$species == sp & x@run.info$replicationID %in% id)
      }
    }
    x@run.info[w1 & w2 & w3 & w4,]
  } else x@run.info[x@run.info[,1] %in% w,]
}

#--------


.getModel.info2 <- function(x,w=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,wtest=NULL) {
  # comparing to .getModel.info: In this, only one species is allowed!
  # x: sdmModels
  if (!is.null(w)) {
    mi <- .getModel.info(x,w)
  } else {
    mi <- .getModel.info(x)
    u <- as.character(unique(mi[,2]))
    m <- as.character(unique(mi[,3]))
    r <- unique(mi[,4])
    if (!is.null(species)) {
      if (length(species) > 1) {
        species <- species[1]
        warning('only the first species is considered!')
      }
      if (is.numeric(species)) {
        if (species %in% seq_along(u)) species <- u[species]
        else stop('The specified species is not recognised!')
      } else {
        species <- .pmatch(species,u)
        if (is.na(species)) stop('The specified species is not recognised!')
      }
    } else {
      if (length(u) > 1) stop('This object contains models for more than one species; in species argument spcify the name of species!')
      else species <- u
    }
    
    if (!is.null(method)) {
      method <- .sdmMethods$fixNames(method)
      wm <- method %in% m
      if (any(!wm)) {
        if (all(!wm)) stop('the specified methods do not exist in the object!')
        warning(paste('Methods',paste(method[!wm],collapse=', '),'do not exsit in the object, and are excluded!'))
        method <- method[wm]
      }
    } else method <- m
    
    if (!is.null(replication)) replication <- .replicate.methodFix(replication)
    else replication <- r
    
    mi <- .getModel.info(x,species=species,method=method,replication=replication,run=run)
  }
  
  mi
}
#---------

# The frame on an individual fit takes precedence over the shared one.
# Its projection can retain a different number of components in each fold.
.pcaInfo <- function(x,mi) {
  count <- nrow(mi)
  mi$pca <- rep(FALSE,count)
  mi$pcaVariables <- rep(NA_character_,count)
  mi$pcaComponents <- rep(NA_character_,count)
  mi$pcaScale <- rep(NA_character_,count)
  mi$pcaVariance <- rep(NA_real_,count)
  terms <- x@setting@sdmFormula@data.terms
  legacy <- any(vapply(terms,is,logical(1),'.pcaSetting'))
  for (i in which(mi$success)) {
    m <- x@models[[as.character(mi$species[i])]][[as.character(mi$method[i])]][[as.character(mi$modelID[i])]]
    ff <- attr(m,'featureFrame',exact=TRUE)
    if (is.null(ff)) ff <- x@setting@featureFrame
    z <- attr(ff@transformers,'pca',exact=TRUE)
    if (is.null(z)) {
      # Older fits can have a PCA term without saved variance fractions.
      if (legacy && !is.null(ff@transformers)) {
        nm <- grep('^PC[0-9]+$',ff@numeric$names,value=TRUE)
        if (length(nm)) {
          mi$pca[i] <- TRUE
          mi$pcaComponents[i] <- paste(nm,collapse=', ')
        }
      }
    } else {
      mi$pca[i] <- TRUE
      mi$pcaVariables[i] <- paste(z$variables,collapse=', ')
      mi$pcaComponents[i] <- paste(z$components,collapse=', ')
      mi$pcaScale[i] <- z$scale
      mi$pcaVariance[i] <- z$variance
    }
  }
  mi
}
#---------
if (!isGeneric("getModelInfo")) {
  setGeneric("getModelInfo", function(x,...)
    standardGeneric("getModelInfo"))
}


setMethod('getModelInfo', signature(x='sdmModels'), 
          function(x,id,...,pca=FALSE) {
            if (missing(id)) id <- NULL
            mi <- .getModel.info(x,id,...)
            if (isTRUE(pca)) return(.pcaInfo(x,mi))
            mi
            
          }
)
#-----------


if (!isGeneric("getModelId")) {
  setGeneric("getModelId", function(x,success,species,method,replication,run)
    standardGeneric("getModelId"))
}


setMethod('getModelId', signature(x='sdmModels'), 
          function(x,success=TRUE,species=NULL,method=NULL,replication=NULL,run=NULL) {
            if (missing(success)) success <- TRUE
            if (missing(species)) species <- NULL
            if (missing(method)) method <- NULL
            if (missing(replication)) replication <- NULL
            if (missing(run)) run <- NULL
            
            mi <- .getModel.info(x,w=NULL,species=species,method=method,replication=replication,run=run)
            
            if (nrow(mi) == 0) return(NULL)
            
            if (success) mi <- mi[mi$success,]
            
            if (nrow(mi) > 0) return(mi$modelID)
            else return(NULL)
          }
)
#---------

if (!isGeneric("getModelObject")) {
  setGeneric("getModelObject", function(x,id,species=NULL,method=NULL,replication=NULL,run=NULL)
    standardGeneric("getModelObject"))
}


setMethod('getModelObject', signature(x='sdmModels'), 
          function(x,id,species=NULL,method=NULL,replication=NULL,run=NULL) {
            
            if (missing(species)) species <- NULL
            if (missing(method)) method <- NULL
            if (missing(replication)) replication <- NULL
            if (missing(run)) run <- NULL
            
            if (missing(id)) id <- NULL
            
            
              mi <- .getModel.info(x,w=id,species=species,method=method,replication=replication,run=run)
            
            if (nrow(mi) > 1) {
              if (!is.null(id)) stop('The modelID (id) for a single model should be specified...!')
              else {
                if (all(is.null(c(species,method,replication,run)))) stop('The modelID (id) for a single model should be specified...!')
                else stop('Specify the setting for a single model...!')
              }
            }
            
            if (nrow(mi) == 0) stop('No model is selected...')
            
            if (!mi$success) stop('The specified model was not successfully fitted, so the model object does not exist...!')
            
            # A subset may retain unused factor levels in the run table.
            sp <- as.character(mi$species)
            mo <- as.character(mi$method)
            .modelObject(x@models[[sp]][[mo]][[as.character(mi$modelID)]])
            
          }
)

# A disk-backed fit keeps its scores and transformations with the model.
# Only the fitted object itself needs to be retrieved for projection.
.modelObject <- function(model) {
  ref <- model@object
  if (!inherits(ref,'.sdmDiskModel')) return(ref)
  item <- if (file.exists(ref$file)) try(readRDS(ref$file),silent=TRUE)
  if (inherits(item,'try-error') || !is.list(item) || !identical(item[['key']],ref$key) ||
      is.null(item[['fit']]))
    stop('Cannot read the fitted object for model ',model@mID,' from ',ref$file,
         '. Keep models.sdm together with its original model files.')
  item$fit
}
#---------
# Export a self-contained copy even for a subset or a combination of runs.
.packModels <- function(x) {
  for (sp in names(x@models)) {
    for (m in names(x@models[[sp]])) {
      fits <- x@models[[sp]][[m]]
      changed <- FALSE
      for (id in names(fits)) {
        if (inherits(fits[[id]]@object,'.sdmDiskModel')) {
          fits[[id]]@object <- .modelObject(fits[[id]])
          changed <- TRUE
        }
      }
      if (changed) x@models[[sp]][[m]] <- fits
    }
  }
  attr(x,'modelFile') <- NULL
  x
}
#---------
# Reopen the index relative to its new directory if the whole run was moved.
.relinkModels <- function(x,filename) {
  origin <- attr(x,'modelFile',exact=TRUE)
  if (is.null(origin) || basename(filename)!='models.sdm') return(x)
  path <- normalizePath(filename,mustWork=TRUE)
  if (identical(path,origin)) return(x)
  for (sp in names(x@models)) {
    for (m in names(x@models[[sp]])) {
      for (id in names(x@models[[sp]][[m]])) {
        ref <- x@models[[sp]][[m]][[id]]@object
        if (inherits(ref,'.sdmDiskModel') && dirname(ref$file)==dirname(origin)) {
          ref$file <- file.path(dirname(path),basename(ref$file))
          x@models[[sp]][[m]][[id]]@object <- ref
        }
      }
    }
  }
  attr(x,'modelFile') <- path
  x
}
