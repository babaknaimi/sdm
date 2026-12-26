\name{nicheSimilarity}

\alias{nicheSimilarity}
\alias{nicheSimilarity,SpatRaster,SpatRaster-method}
\alias{nicheSimilarity,.nicheSpatRaster,.nicheSpatRaster-method}
\alias{nicheSimilarity,SpatRaster,missing-method}


\title{Niche Similarity}

\description{
Compare the habitat suitability of two species or populations in geographic space
using prediction maps, or in environmental space using the output of \code{\link{niche}}.
}

\usage{
nicheSimilarity(x, y, stat = NULL, w = NULL, ...)
}

\arguments{
  \item{x}{A single-layer \code{SpatRaster} containing finite, non-negative
  suitability values, or a two-layer \code{SpatRaster} if \code{y} is omitted.
  Alternatively, a \code{.nicheSpatRaster} returned by \code{\link{niche}}.}
  \item{y}{A single-layer \code{SpatRaster} or a \code{.nicheSpatRaster}
  of the same type as \code{x}, with a matching grid and coordinate system.}
  \item{stat}{A character vector selecting one or more statistics by name,
  ignoring case. \code{NULL} or \code{"all"} selects the seven standard
  statistics. Request \code{"BClegacy"} explicitly for the earlier BC scale.}
  \item{w}{By default, use all cells. Supply a single positive integer for
  the number of suitability intervals, or at least 30 valid cell numbers to
  select an area. Numeric arrays of cell numbers are read as vectors.
  Invalid cell numbers are dropped with a warning if at least 30 valid
  entries remain and these exceed one third of the original entries.
  Otherwise an error is raised.}
  \item{...}{Reserved for future use.}
}
\details{
The standard statistics are Schoener's D (\code{D}), modified Hellinger
overlap (\code{Imod}), its corrected form (\code{Icor}), Horn's R (\code{R}),
Pianka's O (\code{O}), Bray-Curtis similarity (\code{BC}) and Spearman rank
correlation (\code{COR}). The overlap statistics range from 0 to 1.
Correlation ranges from -1 to 1 and is undefined for constant input.

Within each area or interval, cells missing a value in either input are
excluded before scaling each remaining profile to sum to one. Empty groups
and groups with a zero total for either profile return \code{NA} for the
standard statistics. The minimum of 30 applies to supplied cell numbers
before missing values are removed. It does not apply to suitability intervals.

For the scaled profiles \eqn{p} and \eqn{q}, Bray-Curtis similarity is
\eqn{2 \sum_i \min(p_i,q_i) / \sum_i (p_i+q_i)}. It is 1 for identical
profiles and 0 for disjoint profiles. With these unit totals, it equals
Schoener's D. \code{BClegacy} omits the factor of two, giving 0.5 for
identical profiles. For whole maps and explicit cell selections, it also
retains the earlier scaling of each input before excluding unmatched cells.
For intervals it uses paired cells and the corrected boundaries described
below. It does not reproduce earlier errors in interval assignment.

A single number \code{w} divides the observed range of \code{x} on paired
cells into equally wide intervals. Each interval includes its upper endpoint.
Only the first includes its lower endpoint. For example, with \code{w = 2}
and a range of 0.2 to 1, the intervals are [0.2, 0.6] and (0.6, 1].
Use \code{w = 1} for one interval covering the full range. If \code{x} is
constant, all paired cells are assigned to the first interval.

From 100,000 raster cells the function checks available memory for
interval comparisons and for whole maps with \code{COR}. It processes
blocks if the estimated working size exceeds the allowance or
\code{terraOptions(todisk = TRUE)} is active. At one million cells
or more these comparisons always use blocks when \code{COR} is requested.
The calculation can require additional passes over the input maps.

On this path, \code{COR} uses temporary files in the \pkg{terra} temporary
directory. Allow about 32 bytes per paired cell plus file system overhead.
Large groups are partitioned by value for sorting. Ranks span the entire
group and ties receive their average rank even when a tied set exceeds
one working block. Omit \code{COR} to avoid the temporary rank files.
Explicit selections of cell numbers in \code{w} are evaluated in memory.

For environmental comparisons, use the same two predictors in the same order
and on the same scales for both calls to \code{\link{niche}}. For more than
two predictors, repeat the comparison for pairs or use the first two
components from a common \code{\link{pca}}.
}

\value{
A named numeric vector for a whole map or a selection of cells. With a
single number in \code{w}, the result is a data frame with one row per
interval in ascending order, or a numeric vector if one statistic is requested.
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881

Rodder, D., & Engler, J. O. (2011). Quantitative metrics of overlaps in Grinnellian niches: advances and possible drawbacks. Global Ecology and Biogeography, 20(6), 915-927.

}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}


\examples{
x <- terra::rast(nrows = 2, ncols = 3, vals = seq(0.2, 1, length.out = 6))
y <- terra::setValues(x, rev(terra::values(x, mat = FALSE)))
nicheSimilarity(x, x, stat = c("BC", "BClegacy"))
nicheSimilarity(x, y, stat = c("D", "BC"), w = 2)

\dontrun{

file <- system.file("external/sp1.shp", package = "sdm") # get the path to the species data

sp1 <- vect(file) # read the shapefile for species 1

file <- system.file("external/sp2.shp", package = "sdm")

sp2 <- vect(file) # read the shapefile for species 2

path <- system.file("external", package = "sdm") # path to the folder containing the data

lst <- list.files(path = path, pattern = 'asc$', full.names = TRUE) # list of predictor full filenames

lst

preds <- rast(lst) # making a SpatRaster object

names(preds) # 4 environmental variables are used!



d1 <- sdmData(formula = Occurrence ~., train = sp1, predictors = preds)

d1

d2 <- sdmData(formula = Occurrence ~., train = sp2, predictors = preds)

d2

# fit models for species 1
m1 <- sdm(formula = Occurrence ~., data = d1, methods = c('rf', 'glm', 'brt'),
          replication = 'sub', test.p = 30)
m1

# fit models for species 2:
m2 <- sdm(formula = Occurrence~., data = d2, methods = c('rf', 'glm', 'brt'),
          replication = 'sub', test.p = 30)
m2


# ensemble using weighted averaging based on AUC statistic (species 1):    
p1 <- ensemble(x = m1, newdata = preds, setting = list(method = 'weighted', stat = 'AUC'))
plot(p1, main = 'Habitat Suitability in Geographic Space (species 1)')

# ensemble for species 2:
p2 <- ensemble(x = m2, newdata = preds, setting = list(method = 'weighted', stat = 'AUC'))
plot(p2, main = 'Habitat Suitability in Geographic Space (species 2)')

# maps together:
plot(c(p1, p2), main = c('species 1','species 2'))


# calculating niche similarity (all metrics) in geographic space:
nicheSimilarity(x = p1, y = p2)

nicheSimilarity(x = p1, y = p2, stat = c('Icor', 'Imod'))

######################################

# calculating niche similarity in environmental space:

# Mapping Ecological Niche using selected two variables
n1 <- niche(x = preds, h = p1, c('precipitation', 'temperature'), out = TRUE)

n2 <- niche(x = preds, h = p2, c('precipitation', 'temperature'), out = TRUE)

nicheSimilarity(x = n1, y = n2)

###################
#### Alternatively, predictors can be transformed to two components using the pca function

pc <- pca(preds)

pc


# niche for first species based on the first two components of the pc object:
n1 <- niche(pc@data, p1, c("PC1", "PC2"), out = TRUE)

n2 <- niche(pc@data, p2, c("PC1", "PC2"), out = TRUE)


nicheSimilarity(x = n1, y = n2)

}
}

\keyword{spatial}
\keyword{species}
\keyword{data}
