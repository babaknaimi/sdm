# Author: Babak Naimi, naimi.b@gmail.com
# Date :  March 2018
# Last update: Dec. 2026
# Version 1.4
# Licence GPL v3
##############################################

# compare two vectors to check if they have the same set of elements (can have different order)
.identicalContent <- function(x,y) {
  all(x %in% y) & all(y %in% x)
}

# Addition combines fitted models on compatible records. The data in the
# first object must also represent the observations used in the second.
.combineModels <- function(m1,m2) {
  f1 <- m1@setting@sdmFormula@formula
  f2 <- m2@setting@sdmFormula@formula
  if (!identical(f1[[length(f1)]],f2[[length(f2)]]) ||
      !identical(m1@setting@featureFrame@predictors,m2@setting@featureFrame@predictors) ||
      !identical(m1@setting@featureFrame@numeric,m2@setting@featureFrame@numeric) ||
      !identical(m1@setting@featureFrame@categorical,m2@setting@featureFrame@categorical))
    stop('Combining models requires the same predictors and feature definitions.')
  .sameSp <- .identicalContent(names(m1@models),names(m2@models))
  .sameModels <- .identicalContent(names(m1@models[[1]]),names(m2@models[[1]]))
  if (!.sameSp && !.sameModels) stop('the sdm objects are not compatible (both different species and different models are TRUE)')

  .startID <- max(m1@run.info$modelID) + 1
  mi2 <- m2@run.info
  # Each replication ID indexes a species-specific list of partitions.
  for (sp in unique(as.character(mi2$species))) {
    if (!sp %in% names(m1@data@species) ||
        !identical(as.data.frame(m1@data,sp=sp),as.data.frame(m2@data,sp=sp)) ||
        !identical(m1@data@groups$training@indices,m2@data@groups$training@indices))
      stop('Combining models requires the same observations and training groups.')
    if (sp %in% names(m1@setting@distribution) &&
        m1@setting@distribution[[sp]] != m2@setting@distribution[[sp]])
      stop('Cannot combine different distributions for the same response.')
    m1@setting@distribution[sp] <- m2@setting@distribution[sp]
    m1@recordIDs[[sp]] <- m2@recordIDs[[sp]]
    rows <- which(mi2$species == sp & !is.na(mi2$replicationID))
    if (length(rows)) {
      mi2$replicationID[rows] <- mi2$replicationID[rows]+length(m1@replicates[[sp]])
      m1@replicates[[sp]] <- c(m1@replicates[[sp]],m2@replicates[[sp]])
    }
  }
  m1@setting@methods <- union(m1@setting@methods,m2@setting@methods)
  .newID <- .startID:(.startID+nrow(mi2)-1)
  for (i in 1:nrow(mi2)) {
    .m <- list(m2@models[[as.character(mi2$species[i])]][[as.character(mi2$method[i])]][[as.character(mi2$modelID[i])]])
    names(.m) <- as.character(.newID[i])
    .m[[as.character(.newID[i])]]@mID <- .newID[i]
    m1@models[[as.character(mi2$species[i])]][[as.character(mi2$method[i])]] <- c(m1@models[[as.character(mi2$species[i])]][[as.character(mi2$method[i])]],.m)
  }

  mi2$modelID <- .newID
  rownames(mi2) <-as.character(mi2$modelID)
  m1@run.info <- rbind(m1@run.info,mi2)

  attr(m1,'modelFile') <- NULL
  .newDiagnostics(m1)
}



setMethod("+", signature(e1='sdmModels', e2='sdmModels'),
          function(e1, e2){
            .combineModels(e1, e2)
          }
)
