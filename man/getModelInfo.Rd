\name{get models' outputs}

\alias{getModelInfo}
\alias{getModelInfo,sdmModels-method}
\alias{getModelId}
\alias{getModelId,sdmModels-method}
\alias{getModelObject}
\alias{getModelObject,sdmModels-method}

\title{Get information/modelIDs relevant to fitted models in a sdmModels object}

\description{
When SDMs are fitted using the \code{\link{sdm}} function, a \code{sdmModels} object is generated containing all the information and objects created through fitting and evaluation procedures for all species and methods. To each model, a unique modelID is assigned. \code{getModelInfo} returns a data.frame summarising some information relevant to the fitted models including modelID, method name, whether the model is fitted successfully, whether and what replication procedure is used for data partitioning, etc.  \code{getModelInfo} helps to get the unique model IDs for all or certain models given the parameters that users specify. \code{getModelObject} returns the fitted model object for a single model (specified through \code{id}, or other settings).

}

\usage{
getModelId(x, success, species, method, replication, run)

getModelInfo(x,...)

getModelObject(x, id, species, method, replication, run)


}

\arguments{
  \item{x}{a \code{sdmModels} object}
  \item{success}{logical (default: TRUE), specifies whether the info/ids should be returned only for the models that are successfully fitted or not}
  \item{species}{optional, a character vector, specifies the name of species for which the info should be returned (default is NULL meaning for all species)}
  \item{method}{optional, a character vector, specifies the name of methods for which the info should be returned (default is NULL meaning for all methods)}
  \item{replication}{optional; a character vector specifies the name of replication method for which the info should be returned (default is NULL meaning for all species)}
  \item{run}{optional, a numeric vector, specifies for which replication runs the info should be returned (default is NULL meaning for all runs)}
  \item{id}{a single numeric value specifying the modelID}
  \item{...}{additional arguments. see details}
  }
\details{
In \code{getModelInfo}, as additional arguments, you can use the arguments in the function \code{getModelId} to specify which records should be returned.
With \code{getModelInfo(x, pca=TRUE)}, each row also reports whether the
successful fit used PCA (\code{pca}), the original variables (\code{pcaVariables}),
the retained components (\code{pcaComponents}), preprocessing (\code{pcaScale})
and the fraction of input variance explained (\code{pcaVariance}). These
describe the training split for that model. Values unavailable in older
saved models are reported as missing. The standard columns are unchanged
when this option is omitted.

}

\value{
 getModelInfo: data.frame
 getModelId: a numeric vector
 getModelObject: The fitted model object with a class depending on the method
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}

\seealso{\code{\link{getEvaluation}}, \code{\link{sdm}}}

\examples{
file <- system.file("external/pa_df.csv", package="sdm")
d <- sdmData(sp ~ b15 + NDVI, train=read.csv(file))
m <- sdm(sp ~ b15 + NDVI, data=d, methods="glm", var.importance=FALSE)
getModelInfo(m)
id <- getModelId(m, method="glm")
obj <- getModelObject(m, id=id[1])
class(obj)
coef(obj)
}

\keyword{model}
\keyword{sdm}
