\name{getVarImp}


\alias{getVarImp}
\alias{getVarImp,sdmModels-method}
\alias{plot,.varImportance-method}
\alias{plot,.varImportanceList-method}


\title{variable importance}


\description{
Calculates relative importance of different variables in the models using several approaches.
}

\usage{
getVarImp(x, id, wtest, setting,...)

}

\arguments{
  \item{x}{sdmModels object}
  \item{id}{numeric, specifies the model (modelID) for which the variable importance values are extracted; OR it can be character with "ensemble" specifying that the variable importance should be calculated based on the ensemble of all the model objects}
  \item{wtest}{one of \code{"pooled"}, \code{"training"}, \code{"test.dep"} or \code{"test.indep"}. See Details for defaults.}
  \item{setting}{an optional list with setting of ensemble function; it is only needed when id = 'ensemble'}
  \item{...}{Selection arguments as for \code{getModelId} including \code{species}, \code{method}, \code{replication} and \code{run}. For ensemble importance, \code{cache=TRUE} and \code{refresh=FALSE} control reuse.}
  }

\details{

For \code{id="ensemble"}, set \code{setting=list(id=c(1,2,3),method="weighted")}
to restrict the calculation to the selected models. A repeated request
reuses the first permutation result. Use \code{refresh=TRUE} to replace it
or \code{cache=FALSE} to bypass the cache. See \code{\link{modelCache}}.

For a newly fitted binomial, Gaussian or Poisson model the default is a single saved result for all available records of the species (\code{"pooled"}), including independent test records. It describes sensitivity over those records. For a held-out assessment, specify \code{wtest} explicitly. The fitted model and its transformations are reused without refitting. Training uses the actual training sample, including repeated bootstrap draws. Dependent tests use the held-out rows of that replicate and independent tests use the separate test group. Unavailable partitions produce an error.

Older Gaussian and Poisson fits with separate stored scores retain their saved default, in order of independent test, dependent test and training. An explicit pooled request uses the combined records. A training-only offset vector cannot be transferred to new rows. Supply an effort column in the formula instead.

For individual models, \code{var.importance=FALSE} skips storage and retrieval returns \code{NULL}. Earlier binomial fits with copied partition labels keep their saved default result marked \code{"legacy"}. Explicit partition requests recompute importance for those rows. For a reproducible calculation, fit with a numeric seed or use \code{set.seed} before requesting an unsaved score. The result records \code{partition}, \code{n.records} and \code{nsim} as attributes when known.

For each predictor, \code{corTest} compares predictions before and after randomly permuting that predictor. Each permutation contributes one minus the Pearson correlation, with negative correlations set to zero before subtraction. The reported importance is the mean over the permutations.

For a binomial response, \code{AUCtest} also measures twice the decrease in AUC, bounded between zero and one for each permutation. Gaussian and Poisson models use \code{corTest} alone, even if some observations equal zero or one. When several models are combined, the summary includes \code{AUCtest} only if it is available for all contributing models.

With \code{id = "ensemble"}, importance is computed from ensemble predictions. By default the predictions are weighted using AUC for binomial models and RMSE for Gaussian or Poisson models. The \code{setting} argument controls how \code{\link{ensemble}} combines predictions. Changing the weighting statistic does not change the importance measure.

A constant prediction has undefined correlation. If all permutations are undefined, the score is \code{NA}. Grouped summaries align variables by name. The column \code{n} counts distinct models with a finite score for each variable and metric. The mean is missing if none contribute. With at least two scores, \code{lower} and \code{upper} give the empirical 2.5 and 97.5 percentiles (type 7). They describe variation among fitted models. They do not estimate confidence limits for the mean. Use \code{plot(vi, confidence=FALSE)} to hide them. The effort column in \code{offset(log(effort))} is retained for prediction and excluded from permutation.

For ensemble importance with any distribution, \code{wtest} selects the rows to permute. Without \code{wtest}, all available rows are used. Select \code{"training"} for the full training group or \code{"test.indep"} for the separate test group. Supply one ensemble method and use \code{set.seed} to repeat its permutations. The \code{"test.dep"} option requires a common partition. The weighting statistic and the data used to calculate the weights can be supplied separately in \code{setting}.

Use \code{plot(vi)} to display correlation importance and
\code{plot(vi, "auc")} for AUC importance when available.
The labels follow the predictor names in the displayed score table.
Missing scores are marked \code{NA}. For an individual fit, base
graphics are used by default. For grouped summaries the default is
\pkg{ggplot2} if available, with base graphics as a fallback.
Use \code{gg=FALSE} or \code{gg=TRUE} to select the plotting engine.
Both support \code{horiz=FALSE} for vertical bars, \code{col} for the bar
colour and \code{main} for the plot title.

}



\references{

Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}



\examples{
\dontrun{
# if m is a sdmModels object (output of the sdm function) then:

getVarImp(x = m, id = 1) # variable importance 

vi <- getVarImp(x = m, id = 1) 

vi

plot(vi,'auc')

plot(vi,'cor')
#############
# You can get mean variable importance (and spread across models) for multiple models:

vi <- getVarImp(x = m, id = 1:10) # specify the modelIDs of the models

vi

plot(vi,'cor')
#----
# You can use the getModelId function to find the id of the specific method, replication, etc.
# or you may put the arguments of the getModelId in the getVarImp function:

vi <- getVarImp(x = m, method = 'glm') # mean variable importance for the method glm

vi

plot(vi)
#################

##### Variable Importance based on ensemble:

# You can get variable importance based on the ensemble of multiple models:

# setting is passed to the ensemble function

vi <- getVarImp(x = m, id = "ensemble", setting = list(method = 'weighted', stat = 'auc'))

vi

plot(vi,'cor')

#----------------

# If you want the ensemble based on a subset of models, you can specify
# the id(s) within the id argument in the setting list:

vi <- getVarImp(x = m, id = "ensemble",
        setting = list(method = 'weighted', stat = 'auc', id = 1:10))

vi

plot(vi,'cor')


plot(vi, gg = FALSE) # R standard plot is used instead of ggplot


}
}

\keyword{spatial}
