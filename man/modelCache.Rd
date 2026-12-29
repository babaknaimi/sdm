\name{modelCache}
\alias{modelCache}
\title{Reusable diagnostics in the modelCache slot}
\description{
Each fitted \code{\linkS4class{sdmModels}} collection keeps a bounded list
of diagnostic results in \code{m@modelCache$items}. The GUI and R use the
same list. Caching is automatic.
}
\details{
The first call to \code{\link{getResponseCurve}} or to
\code{\link{getVarImp}} with \code{id="ensemble"} stores the completed
result. A matching request returns that result without prediction or
permutation. A hit does not advance the random number generator.
Use \code{refresh=TRUE} to recompute and replace the result. For a fresh
permutation experiment use \code{set.seed} before refreshing. Use
\code{cache=FALSE} to calculate without reading or updating the cache.
The same controls work with \code{\link{rcurve}} on fitted models.
Individual importance computed at fitting stays in that model's
\code{varImportance} slot. For example, \code{getVarImp(m, 1)} reads
the stored scores for model 1. Selecting several numeric IDs combines
individual results without creating another entry. In contrast,
\code{getVarImp(m, "ensemble")} permutes predictors for the combined
prediction. These scores can differ from averaged individual scores
even when both use the same pooled records.

The most recently used result is first in \code{m@modelCache$items}.
Each entry contains \code{key}, \code{value} and the estimated size in
\code{bytes}. Keys distinguish model IDs, species, ensemble settings,
partitions, grid sizes, test inclusion and summary functions as applicable.
An importance entry has \code{key$type == "importance"} and
\code{key$ensemble == TRUE}. The value \code{key$wtest == "pooled"}
describes the records used for the calculation.
The cache retains at most 16 results with a combined estimated size of
16 MiB. Custom summaries, user-registered methods and expression filters
are evaluated afresh. Results can be evicted if space is needed.

The slot holds a reference environment so a getter can update the list
without reassigning the fitted object. Assignments such as \code{y <- m}
share the environment. To detect edits on the next lookup, the internal
\code{state} field holds shared references to the data, settings and
prediction inputs of the models used in the cached results. It excludes
individual importance scores. Changing fitted coefficients or the source
data invalidates the results. For changes to external state or in-place edits within
environments, clear the list with \code{m@modelCache$items <- list()}.
Subsetting and addition create independent caches.

Use \code{\link{write.sdm}} and \code{\link{read.sdm}} for portable storage.
They preserve eligible in-memory results, reset counters and omit the
change-detection snapshot and results tied to external model files.
Direct \code{saveRDS} can include the snapshot and increase file size.
Opening earlier files with \code{read.sdm} adds the slot and migrates
compatible saved results. Older objects loaded directly by \code{readRDS}
without the slot still compute diagnostics without caching.
}
\examples{
set.seed(17)
d <- data.frame(bird=rbinom(100,1,.5), a=rnorm(100), b=rnorm(100))
m <- sdm(bird~., sdmData(bird~.,train=d), "glm", seed=17)
v <- getVarImp(m, 1)
identical(v, m@models$bird$glm[["1"]]@varImportance$pooled)
length(m@modelCache$items)
r <- getResponseCurve(m, 1)
again <- getResponseCurve(m, 1)
length(m@modelCache$items)
m@modelCache$hits
m@modelCache$items[[1]]$key
}
\keyword{utilities}
