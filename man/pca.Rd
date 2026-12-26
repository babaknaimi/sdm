\name{pca}
\alias{pca}
\alias{pca,sdmdata-method}
\alias{pca,data.frame-method}
\alias{pca,RasterStackBrick-method}
\alias{pca,SpatRaster-method}
\alias{princomp-class}
\title{Principal Component Analysis of Predictors}
\description{
Fit principal components to numeric predictors at complete, finite rows or
cells. Return scores named \code{PC1}, \code{PC2}, and so on, in decreasing
order of variance.
}
\usage{
\S4method{pca}{sdmdata}(x, scale=TRUE, filename="", ...)

\S4method{pca}{data.frame}(x, scale=TRUE, filename="", ...)

\S4method{pca}{RasterStackBrick}(x, scale=TRUE, filename="", ...)

\S4method{pca}{SpatRaster}(x, scale=TRUE, filename="", ...)
}
\arguments{
  \item{x}{An \code{sdmdata} object, a data frame of predictors, or a
  \code{RasterStack}, \code{RasterBrick} or \code{SpatRaster}.}
  \item{scale}{If \code{TRUE} (the default), centre each predictor and
  divide by its sample standard deviation. Set \code{FALSE} to centre only.
  Earlier versions used \code{FALSE} by default.}
  \item{filename}{Optional CSV file for a table, or a new raster filename
  such as \code{"pcs.tif"} for a map. An existing raster file is protected.}
  \item{...}{Optional named arguments. See Details.}
}
\details{
For a data frame, supply only predictors. Non-numeric columns and categorical
raster layers are excluded with a warning. At least two numeric variables and
at least as many complete observations as variables are required. Rows or
cells with a missing or infinite predictor receive missing scores for every
component. Constant predictors cannot be standardised.

For \code{sdmdata}, this exploratory analysis uses the numeric predictors of
all records, including independent test records if present. For modelling,
include a PCA term in the \code{\link{sdm}} formula to estimate the
transformation separately from the training records of each fitted model.

Tables use singular value decomposition of the centred, optionally scaled
matrix. Rasters use two passes over the cells. The first accumulates
centred sums of products across blocks to fit one set of loadings. The
second projects each complete cell and writes the scores to a new raster.
No random sample is taken. Both methods report component standard deviations
with divisor \eqn{n}, as in \code{\link[stats]{princomp}}. Component signs
and the orientation within tied eigenspaces can differ between algorithms.

The optional arguments are:
\describe{
  \item{\code{cor}}{Set \code{TRUE} for the population standard deviations
  used by \code{princomp(x, cor=TRUE)}. This takes precedence over \code{scale}.}
  \item{\code{fix_sign}}{If \code{TRUE} (default), orient each component so
  its first loading is non-negative.}
  \item{\code{subset}}{For tabular input, a vector of row indices or a
  logical vector selecting rows before fitting and returning scores.}
  \item{\code{memoryLimit}}{For raster input, an optional positive working
  memory budget in MiB for block planning. It excludes the original data,
  driver buffers, covariance matrices and any explicitly requested score matrix.}
  \item{\code{scores}}{If \code{TRUE}, retain a matrix of the scores of
  complete records in the fitted \code{princomp} object. If \code{FALSE},
  omit this matrix. By default it is retained for tables and for small
  rasters with available memory. Requesting this matrix for a large
  raster can consume substantial memory. The transformed table or map in
  \code{@data} is always returned.}
}
}
\value{
An S4 object of class \code{.pcaObject} with three slots.
\describe{
  \item{\code{data}}{Score data frame or raster in the original row or cell order.}
  \item{\code{pcaObject}}{A \code{princomp} object with loadings, standard
  deviations, centre and scale in the original predictor units. To project
  new observations, pass a data frame with matching predictor names and
  untransformed values to \code{predict(result@pcaObject, newdata)}.}
  \item{\code{scaled}}{Whether the predictors were standardised.}
}
}
\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}
\examples{
d <- data.frame(temp=c(NA,7,1,2,3,4), rain=c(9,NA,2,1,4,3))
p <- pca(d)
p@data
predict(p@pcaObject, data.frame(rain=3, temp=4))

filename <- system.file('external/predictors.tif', package='sdm')
r <- rast(filename)
z <- pca(r)
z
plot(z@pcaObject)
plot(z@data)
}
\keyword{spatial}
\keyword{multivariate}
