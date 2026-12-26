# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.2
# Licence GPL v3
#--------

# One range or category indicator per predictor, using training records only.
.getAOA <- function(d,x,vi=NULL,factors=d@factors) {
  vn <- names(x)
  if (anyDuplicated(vn) || !all(vn %in% d@features.name))
    stop('each layer of x should name a different predictor in d')
  if (!is.null(vi)) {
    if (!is.numeric(vi) || length(vi) != nlyr(x) || !is.null(dim(vi)) ||
        any(!is.finite(vi)) || any(vi < 0) || !any(vi > 0))
      stop('vi should have a finite non-negative weight per layer and at least one positive weight')
    if (!is.null(names(vi))) {
      if (!setequal(names(vi),vn)) stop('names of vi should match the layers of x')
      vi <- vi[vn]
    } else {
      warning('vi is unnamed. Its weights are assumed to follow the raster layer order in x.',call.=FALSE)
    }
    vn <- vn[vi > 0]
    vi <- vi[vi > 0]
    vi <- vi / max(vi)
  }

  train <- as.data.frame(d,grp='train')
  x2 <- x[[vn]]
  for (.n in vn) {
    z <- train[[.n]]
    z <- z[!is.na(z)]
    if (!length(z)) stop(paste('no training values for',.n))
    r <- x[[.n]]
    if (.n %in% factors || is.factor(z)) {
      seen <- unique(as.character(z))
      if (terra::is.factor(r)) {
        lev <- terra::levels(r)[[1]]
        ids <- lev[[1]][as.character(lev[[2]]) %in% seen]
        r <- as.numeric(r)
      } else {
        ids <- suppressWarnings(as.numeric(seen))
        if (any(!is.finite(ids)) || anyDuplicated(ids))
          stop(paste('supply a categorical raster with matching labels for',.n))
      }
      inside <- if (length(ids)) terra::"%in%"(r,ids) else r * 0
      x2[[.n]] <- ifel(is.na(r),NA,inside)
    } else {
      lim <- range(z,finite=TRUE)
      if (!all(is.finite(lim))) stop(paste('no finite training values for',.n))
      x2[[.n]] <- ifel(r >= lim[1] & r <= lim[2],1,0)
    }
  }
  if (length(vn) == 1) return(x2)
  if (!is.null(vi)) weighted.mean(x2,vi / sum(vi))
  else app(x2,'mean')
}
#-----------

if (!isGeneric("aoa")) {
  setGeneric("aoa", function(x,d,vi=NULL)
    standardGeneric("aoa"))
}

setMethod('aoa', signature(x='SpatRaster',d='sdmdata'),
          function(x,d,vi=NULL) {
            .getAOA(d,x,vi=vi)
          }
)

setMethod('aoa', signature(x='SpatRaster',d='sdmModels'),
          function(x,d,vi=NULL) {
            .getAOA(d@data,x,vi=vi,factors=names(d@setting@sdmFormula@vars@categorical))
          }
)
