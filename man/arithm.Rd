\name{Arith-methods}

\docType{methods}

\alias{Arith-methods}
\alias{+,sdmModels,sdmModels-method}



\title{Combine two sets of fitted models}
\description{
The \code{+} operator combines compatible \code{sdmModels} objects.
}
\details{
The predictor definitions, observations and training groups must agree.
For a shared response, both sets must use the same distribution.
The result retains the first object's data. Models from the second object
receive new IDs, and each set keeps its own resampling partitions.
Use \code{\link{getModelInfo}} to find the IDs after addition.
This operator does not merge raw \code{sdmdata} objects.
}

\value{
 An object of class \code{sdmModels}.
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}



\examples{
file <- system.file("external/pa_df.csv", package="sdm")
d <- sdmData(sp ~ b15 + NDVI, train=read.csv(file))
a <- sdm(sp ~ b15 + NDVI, data=d, methods="glm", seed=41,
         replication="sub", test.percent=25, n=2, var.importance=FALSE)
b <- sdm(sp ~ b15 + NDVI, data=d, methods="glm", seed=42,
         replication="sub", test.percent=25, n=2, var.importance=FALSE)
m <- a + b
getModelInfo(m)
identical(getReplication(m, id=3, index=TRUE),
          getReplication(b, id=1, index=TRUE))
}

\keyword{sdm}
\keyword{math}
\keyword{methods}