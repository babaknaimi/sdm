\name{threshold}
\alias{threshold}
\alias{getThreshold}
\alias{threshold,sdmModels,numeric-method}
\alias{threshold,sdmModels,character-method}
\alias{getThreshold,sdmModels,numeric-method}
\alias{getThreshold,sdmModels,character-method}

\title{Identifying/extracting the best threshold to convert probabilities to presence-absence}


\description{
To transform the values of predicted probability of occurrence (habitat suitability) to presence-absence, a threshold is needed. To identify the best threshold, several (15) optimisation criteria are supported by the package which is calculated for each model in the sdmModels object. To extract the best threshold from each model (given its modelID is specified in the \code{id} argument), these functions can be used. It is also possible to specify \code{id = "ensemble"} to identify the best threshold for the ensemble of models.
}

\usage{
threshold(x, id, opt, species,...)
getThreshold(x, id, opt, species,...)
}

\arguments{
  \item{x}{an sdmModels object (output of the sdm function)}
  \item{id}{can be either a numeric vector specifying the modelIDs corresponding to SDMs in \code{x}, or a single character "ensemble" to ask the function to find the best threshold for the ensemble of models}
  \item{opt}{specifies the optimisation criterion based on which a threshold is identified; default is opt = 2 (see \code{\link{evaluates}} for more details) }
  \item{species}{default = NULL, if the models for multiple species are available in \code{x}, \code{species} specifies the name of species or a single number specifies which species from the available species should be considered}
  \item{...}{Use \code{wtest} for the partition used to identify a threshold. For an ensemble, use \code{setting} to select models, a single ensemble method and its weights.}
  }

\details{
For \code{id="ensemble"}, \code{wtest="training"} is the default. This uses all records in the training group. It is an in-sample cutoff. Use \code{wtest="test.dep"} only if all selected models share a held-out partition. Use \code{wtest="test.indep"} for a separate calibration group. Data used to choose the cutoff cannot also provide an independent assessment of that cutoff.

Ensemble weights are selected separately by \code{setting}. To keep independent data out of both the cutoff and the weights, use \code{s <- list(method="weighted", wtest="training")} and supply the same \code{setting=s} to \code{getThreshold} and \code{ensemble}. Without an explicit weight partition, the usual ensemble preference for independent evaluations still applies. For individual model IDs the default is the partition used by \code{getEvaluation}.

Both the \code{threshold} and \code{getThreshold} functions are the same

}

\value{
a numeric value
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

# let's first fit a set of models and generate prediction and ensemble maps:

# get the path to the species data
file <- system.file("external/sp1.shp", package = "sdm") 

sp <- vect(x = file) # read the species records

path <- system.file("external", package = "sdm") # path to the folder containing the data

lst <- list.files(path = path, pattern = 'asc$', full.names = TRUE) # list of full predictor filenames

preds <- rast(x = lst) # making a SpatRaster object (predictors)

d <- sdmData(formula = Occurrence ~., train = sp, predictors = preds)

d

# fit two models:
m <- sdm(formula = Occurrence ~., data = d, methods = c('glmp', 'brt'), replication = 'boot', n = 1)

m 

threshold(x = m, id = 1, opt = 1) # get threshold for the first model 

threshold(x = m, id = 1:2, opt = 1) # get thresholds for the first and second models

threshold(x = m, id = 1:2, opt = 2) # get thresholds for the first and second models but different optimization parameter

sdm::threshold(x = m, id = "ensemble", opt = 2) # get threshold based on the ensemble of models

}
}

\keyword{spatial}
\keyword{species}
\keyword{data}
