\name{background}

\alias{background}
\alias{background,SpatRaster-method}
\alias{background,Raster-method}


\title{Generates background (pseudo-absence) records}

\description{
The function uses different methods to generate background or pseudo-absence records over a study area which is assumed to be the non-NA cells in the input Raster layer(s) in \code{x}. 
}

\usage{
background(x, n, method, bias, sp, setting, remove = FALSE)
}

\arguments{
  \item{x}{a spatRaster or RasterStack or RasterBrick object with explanatory (predictor) variables that will be used to fit SDMs}
  \item{n}{numeric, number of background records to sample}
  \item{method}{a character, specifies the method of background generation; can be either \code{gRandom}, \code{eRandom}, \code{gDist}, or \code{eDist}}
  \item{bias}{optional, a Raster object (SpatRaster or RasterLayer) with a single layer that specifies bias map which can ONLY be used by the method \code{gRandom} }
  \item{sp}{presence locations as a SpatVector, SpatialPoints or a two-column data frame or matrix of x and y coordinates in the predictor CRS. Required for \code{gDist}, \code{eDist} and for \code{gRandom} with \code{remove = TRUE}.}
  \item{setting}{optional list of method settings, including \code{replace} for \code{eRandom}. See details.}
  \item{remove}{logical. For \code{gRandom}, exclude cells containing a presence in \code{sp}. The default \code{FALSE} keeps these cells eligible.}
  
  }
\details{
The following methods are available:

- gRandom (random selection over geographical space): this method randomly selects the non-NA pixels over the study area. Same weights are given to each pixel through the random selection of points unless the \code{bias} layer is introduced by a user which is a single raster layer that specifies a weighting scheme for background generation. A pixel with a greater value in the \code{bias} layer would have a higher chance to be selected as a background record. It has been shown by some studies that if the same bias in collecting the presence records (e.g., locations that are close to roads and residential areas have higher chance to be visited for recording species presence) is used to generate background records, it can improve the performance of SDMs.

- eRandom (random selection over environmental space): this method tries to collect a uniform (i.e., evenly distributed) distribution of records over environmental gradients by sampling in the environmental space.

- gDist (random sampling weighted by geographic distance): This method uses a random selection of locations over geographical space but gives more weights to locations with larger distance to species presence locations.

- eDist (random sampling weighted by environmental distance): This method uses a random selection of locations over geographical space but gives more weights to locations with environmental conditions that are more dissimilar to the species presence locations.

For \code{eRandom} and \code{eDist}, supply predictor names or layer indices
in \code{setting = list(factors = "cover")} to identify categorical predictors.
Layers already marked as factors are recognised automatically. Only continuous
predictors enter the environmental calculations. All predictors are returned
at the selected cells. At least one continuous predictor is required.

For \code{eDist}, the default weight is the squared Mahalanobis distance
from the mean environment of presence locations, with sample covariance
estimated across eligible cells. Use \code{setting = list(power = 1.5)}
to raise these distances to a different power. Large rasters are read in
two passes. The first stores one temporary column per continuous layer
for the covariance calculation. Allow about 8 bytes per complete cell per
continuous layer in the \pkg{terra} temporary directory. Columns are
processed in groups to preserve the same cell order for each covariance.
The second pass computes weights in raster cell order. Memory still
needs to accommodate at least two columns of complete observations and,
separately, cell numbers, weights and R's weighted sampler. The covariance
uses all complete cells.

By default, \code{eRandom} uses k-means with \code{setting = list(nclass = 5)}.
It divides the sample equally among the available classes and randomly assigns
the remaining records to different classes. Both raster types sample distinct
cells by default. If a class contains too few cells for its quota, the
remaining draws go to classes with spare capacity. Use
\code{setting = list(replace = TRUE)} to sample with replacement within
undersized classes instead. This can give individual cells more influence.

For weighted sampling, only cells with finite positive weights and complete
predictors are eligible. Without replacement, if fewer cells qualify than
requested in \code{eRandom}, weighted sampling or \code{gRandom} with
\code{remove = TRUE}, the sample size is reduced with a warning.
A request with no eligible cells in these cases gives an error.

With \code{gRandom}, use \code{remove = TRUE} to exclude the predictor
cells containing points in \code{sp}. Supply presence points only. Repeated
points in a cell exclude it once. Spatial points with a known CRS are
transformed to the predictor CRS when necessary. In this mode a bias layer
must use the same CRS as the predictors. Weights are read at predictor cell
centres. For example, on a complete 100-cell grid with six occupied cells,
requesting 96 draws gives 94 distinct cells and a warning.
\code{setting = list(remove = TRUE)} is also accepted.
Conflicting values in \code{setting} and \code{remove} give an error.
}

\value{
 a data.frame with spatial coordinates of background locations and the values of predictor variables extracted over the locations.
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}

\examples{
\dontrun{
  #########

# Let's read raster dataset containing predictor variables for this study area:

file <- system.file("external/predictors.tif", package = "sdm") # path to a raster object

r <- rast(file)

r # a SpatRaster object including 2 rasters (covariates)

plot(r)
#----

file <- system.file("external/po_spatial_points.shp", package = "sdm") # path to a shapefile

po <- vect(file) # spatial points with presence-only records


head(po) # it contains data for one species (sp4) and the dataset has only presence records!




b1 <- background(x = r, n = 20, method = 'gRandom') # you may specify the bias file (a raster object)

head(b1) # background records generated using gRandom method

# Exclude all predictor cells containing one or more presence points
b1a <- background(r, 20, 'gRandom', sp = po, remove = TRUE)

b2 <- background(x = r, n = 20, method = 'eRandom')

head(b2) # background records generated using eRandom method

b3 <- background(x = r, n = 20, method = 'eDist', sp = po)

head(b3) # background records generated using eDist method

b4 <- background(x = r, n = 20, method = 'gDist', sp = po)

head(b4) # background records generated using gDist method


}
}

\keyword{spatial}
\keyword{data}
\keyword{species}
