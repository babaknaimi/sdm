\name{aoa}

\alias{aoa}
\alias{aoa,SpatRaster,sdmdata-method}
\alias{aoa,SpatRaster,sdmModels-method}

\title{Area of Applicability}

\description{
aoa (Area of Applicability) measures whether the values of pixels in a SpatRaster object (x) with environmental layers used to train SDMs are within the range of variables contributed in the modelling.
}

\usage{
aoa(x, d, vi = NULL)

}

\arguments{
  \item{x}{a \code{SpatRaster} object with predictors used to train SDMs}
  \item{d}{a  \code{sdmdata} or \code{sdmModels} object}
  \item{vi}{optional finite, non-negative weights, one per layer. At least one weight must be positive. A named vector is recommended. Its names must match the layer names exactly, in any order. If \code{vi} is unnamed, a warning is issued and weights are taken in the order of \code{names(x)}.}
}
\details{
Each layer of \code{x} must name a distinct predictor. The result is the fraction of these predictors covered by the training data at each cell, or the weighted fraction if \code{vi} is supplied. Independent test records do not extend the reference range. A missing value in a predictor with positive weight gives a missing result.

A numeric predictor is covered from its training minimum to its training maximum, inclusive. A categorical predictor is covered if its level occurred in training. For categorical rasters, the active labels are matched to training levels. An unlabelled raster may supply numeric category codes when the training levels are those codes.

For example, suppose temperature is in range and the habitat is new. With equal weights the fraction is 0.5. With \code{vi = c(habitat = 1, temperature = 4)} the weighted fraction is 0.8, regardless of the order of these layers. A value of 1 indicates coverage for every predictor with positive weight. This does not establish that their combination occurred together in training.

The output is a continuous score between 0 and 1. A user can choose a cut-off for a particular application, for example \code{aoa(x, d, vi) >= 0.8}. The function does not impose a threshold.
}

\value{
 a \code{SpatRaster} object 
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org}
}



\examples{
\dontrun{


file <- system.file("external/species.shp", package = "sdm") # get the location of the species data

species <- vect(x = file) # read the shapefile

path <- system.file("external", package = "sdm") # path to the folder containing the data

lst <- list.files(path = path, pattern = 'asc$', full.names = T) # list the name of the raster files 


# rast is a function in the terra package, to read/create a multi-layers SpatRaster dataset
preds <- rast(x = lst) # making a SpatRaster object

modeling_extent <- c(350000, 600000, 4000000, 4200000) # extent to subset the species and preds for model building

species_cropped <- crop(x = species, y = modeling_extent) # crop species to the modeling extent
preds_cropped <- crop(x = preds, y = modeling_extent) # crop preds to the modeling extent

d <- sdmData(formula = Occurrence ~., train = species_cropped, predictors = preds_cropped)

aoa_layer <- aoa(x = preds, d = d) # provide whole extent predictor layers (preds) and the sdmdata object (d)

aoa_layer # a SpatRaster object with values ranging from 0 (highly dissimilar) to 1 (very similar)

plot(aoa_layer)

# An illustrative user-selected threshold, including pixels at exactly 0.8
applicable <- aoa_layer >= 0.8

}


}

\keyword{spatial}
\keyword{data}