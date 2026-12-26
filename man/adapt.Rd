\name{sdmAdapt}

\alias{sdmAdapt}
\alias{sdmAdapt,sdmdata-method}
\alias{sdmAdapt,sdmModels-method}

\alias{sdmAdapt,.sdmCorSetting-method}

\title{Adapt saved sdm objects to the current classes}

\description{
Update the structure of an older dataset, fitted model collection or modelling
setting. Existing fitted models and their recorded partitions are retained.
}

\usage{
sdmAdapt(x, data=NULL)
}

\arguments{
  \item{x}{An \code{sdmdata}, \code{sdmModels} or \code{.sdmCorSetting} object.}
  \item{data}{Original \code{sdmdata} for an older stand-alone setting that
  requires reconstruction of its predictor columns. A fitted collection uses
  its own saved data.}
}

\details{
Use \code{sdmAdapt} after reading a file from an older package. The function
works in memory and does not refit models or overwrite the input file. A
current object can be passed through again. Training and independent test
groups, record IDs, response types, metadata, saved predictions and valid
evaluations are preserved. Missing variable summaries are rebuilt using
only the training rows. An obsolete evaluation can be rebuilt from the stored
observations, predictions and distribution.

Compatibility depends on the fields stored in the object. Supported historical
layouts include the examples distributed with sdm 1.0-50 and 1.0-56, the
bundled data and models, and the 1.2-67 layout. Legacy feature descriptions
with linear terms and raw polynomial powers retain their original column names
and order. Unsupported legacy transformations require the original package or
a new fit. Older settings can store a worker count alone or a parallel settings
object. A missing seed or method override remains \code{NULL}. New fits need
not reproduce a past random draw.

For a legacy support vector regression model, prediction returns the original
regression scores. These can be outside the unit interval. Prediction requires
compatible versions of the original modelling packages and registration of any
custom method. The conversion cannot restore an absent model or training data.
}

\value{
An object of the same class as \code{x}.
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}

}

\seealso{\code{\link{read.sdm}}, \code{\link{write.sdm}}}

\examples{
d <- read.sdm(system.file("external/data.sdd", package="sdm"))
a <- sdmAdapt(d)
stopifnot(identical(a@groups, d@groups), identical(sdmAdapt(a), a))

m <- sdmAdapt(read.sdm(system.file("external/model.sdm", package="sdm")))
s <- sdmAdapt(m@setting, data=m@data)
stopifnot(identical(s, m@setting))
}

\keyword{spatial}
\keyword{data}
\keyword{accuracy}