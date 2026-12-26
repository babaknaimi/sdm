# Author: Babak Naimi, naimi.b@gmail.com
# Date of last update :  Dec. 2026
# Version 1.3
# Licence GPL v3
#--------------

# Read each distinct neighbour once per batch. A repeated location still
# receives its own draw, in input order, from the original raster.
.imputeNeighbours <- function(predictors,cells,p,w) {
  batch <- max(1,min(4096,floor(1e5/ncol(p))))
  for (first in seq(1,length(w),by=batch)) {
    i <- w[first:min(first+batch-1,length(w))]
    near <- adjacent(predictors,cells[i],direction='queen',pairs=FALSE)
    ids <- unique(near[!is.na(near)])
    if (!length(ids)) next
    z <- predictors[ids]
    lookup <- seq_along(ids)
    lookup[!stats::complete.cases(z)] <- NA_integer_
    choices <- matrix(lookup[match(near,ids)],nrow=length(i))
    pick <- vapply(seq_along(i),function(j) {
      a <- choices[j,]
      a <- a[!is.na(a)]
      if (!length(a)) return(NA_integer_)
      if (length(a)==1L) a else a[sample.int(length(a),1)]
    },integer(1))
    ok <- !is.na(pick)
    if (any(ok)) p[i[ok],names(z)] <- z[pick[ok],,drop=FALSE]
  }
  p
}
#-------------
