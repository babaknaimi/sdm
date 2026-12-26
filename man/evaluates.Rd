\name{evaluates}

\alias{evaluates}
\alias{getEvaluation}
\alias{getReplication}
\alias{evaluates,vector,vector-method}
\alias{evaluates,sdmdata,RasterLayer-method}
\alias{evaluates,sdmdata,SpatRaster-method}
\alias{evaluates,sdmModels,SpatRaster-method}
\alias{evaluates,sdmModels,missing-method}
\alias{getEvaluation,sdmModels-method}
\alias{getReplication,sdmModels-method}
\alias{show,sdmEvaluate-method}


\title{Evaluate predictions and retrieve the records used for evaluation}

\description{
Calculate evaluation statistics or extract them from fitted models. Retrieve training or test observations for a replicate.
}

\usage{
evaluates(x, p,...)

getEvaluation(x, id, wtest, stat, opt,...)

getReplication(x, id, replication, species, run, index, test)
}

\arguments{
  \item{x}{a numeric vector or a \code{sdmdata} object including the observed values; a \code{sdmModels} object in \code{getEvaluation}}
  \item{p}{a numeric vector or a \code{RasterLayer} including the predicted values}
  \item{id}{model ID or vector of model IDs for evaluation. Supply a single ID for a replication.}
  \item{wtest}{character, which test data should be used: "training", "test.dep", or "test.indep"?}
  \item{stat}{character, statistics that should be extracted from the \code{sdmEvaluate} object}
  \item{opt}{a numeric value, indicates which threshold optimisation criterion should be considered if a threshold-based statistic is selected in stat}
  \item{species}{optional (default: NULL); a character vector, specifies the name of species for which the replication is returned}
  \item{replication}{a character, specifies the name of the replication method}
  \item{run}{a single numeric value, specifies the replication ID}
  \item{index}{logical (default: FALSE); specifies whether the index or species data of drawn records should be returned}
  \item{test}{logical (default: TRUE); specifies whether the test partition should be returned or training partition}
  \item{...}{additional arguments (see details)}
  }
\details{
For Poisson deviance a positive count predicted with mean zero contributes
infinite deviance. A negative mean gives an undefined deviance. Neither
case is silently discarded. See \code{\link{sdmSetting}} for the leaf
estimates used by the count tree and forest methods.

For \code{getEvaluation}, the default partition is selected separately for each model, in order of preference \code{"test.indep"}, \code{"test.dep"}, then \code{"training"}. To compare the same partition across models, supply \code{wtest}. Models missing that evaluation are omitted with a warning.

For \code{evaluates(x)} with fitted models and no prediction argument, the ensemble is evaluated on the independent test group when it exists and the training group otherwise. Set \code{wtest} to select a group explicitly. A dependent test set (\code{"test.dep"}) requires models from the same partition. The \code{setting} list controls how ensemble predictions are combined.

Observed and predicted vectors must have equal length. Missing values are omitted in pairs. A constant prediction has undefined correlation. Other available metrics are retained. For Poisson deviance a positive count at a zero predicted mean yields infinity. A negative predicted mean makes deviance undefined and yields \code{NA}.

For a bootstrap replicate, \code{getReplication(x, id=1, test=FALSE, index=TRUE)} returns training row positions in draw order, including repeated positions. With \code{index=FALSE} it returns the corresponding observed responses in that same order. With \code{test=TRUE} it returns the out-of-bag records. Old saved models retain their stored partitions. Refit to include repeated observations when an earlier fit only stored unique rows.

For a mixture of binary and numeric responses, \code{getEvaluation} reports the applicable statistics for each model and uses \code{NA} where a statistic does not apply.

\code{evaluates} compares observed and predicted values. As additional argument, the distribution of data can be specified (through \code{distribution}), that can be either of \code{'binomial'}, \code{'gaussian'}, \code{'laplase'}, or \code{'poisson'}. If not specified, it will be guessed by the function!

Supply \code{id} to select models. Omitting \code{id} selects all eligible models.
For a single ID, \code{stat=1} returns threshold-independent statistics and
\code{stat=2} returns the threshold table. Use statistic names such as
\code{c("AUC","TSS")} to request selected columns in a data frame.
The comparison at each threshold uses predictions greater than or equal
to the threshold. Ties in an optimum select the first ascending threshold.
If a threshold-based statistic is selected, \code{opt} can also be specified to select one of the criteria for optimising the threshold. The possible value can be between 1 to 15 for \code{"sp=se", "max(se+sp)", "min(cost)", "minROCdist", "max(kappa)", "max(ppv+npv)", "ppv=npv", "max(NMI)", "max(ccr)", "prevalence", "max(MCC)", "P10", "P5", "P1", "P0"} criteria, respectively. P10, P5, P1 refer to 10th, 5th, and 1st percentiles of presence records in the evaluation dataset, respectively for which the suitability value is used as the threshold. By choosing P0, the minimum suitability value across presence records is selected as the threshold.

\code{getReplication} returns portion of records randomly selected through data partitioning using one of the replication methods (e.g., 'cv', 'boot', 'sub').
}

\value{
 an object of class \code{sdmEvaluate} from \code{evaluates} function
 
 a list or data.frame from \code{getEvaluation} function
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}

}

\seealso{\code{\link{getModelInfo}}, \code{\link{sdm}}}

\examples{
obs <- c(1,1,0,1,0,0,0,1,1,1,0)
pred <- c(.69,.04,.05,.95,.04,.65,.09,.61,.75,.84,.15)
evaluates(obs,pred)

file <- system.file("external/pa_df.csv", package="sdm")
d <- sdmData(sp ~ b15 + NDVI, train=read.csv(file))
m <- sdm(sp ~ b15 + NDVI, data=d, methods="glm", seed=13,
         replication="sub", test.percent=30, n=2, var.importance=FALSE)
getModelInfo(m)
getEvaluation(m, id=1, wtest="training", stat=1)
getEvaluation(m, id=1, wtest="test.dep", stat=2)
getEvaluation(m, id=1:2, wtest="test.dep", stat=c("AUC","TSS"), opt=2)

# Replication indices are positions within the training data.
rows <- getReplication(m, id=2, index=TRUE, test=TRUE)
test <- as.data.frame(d, grp="train")[rows,,drop=FALSE]
pr <- predict(m, test, id=2)
e <- evaluates(test$sp, pr[[1]])
e@statistics
}
\keyword{spatial}
\keyword{data}
\keyword{accuracy}