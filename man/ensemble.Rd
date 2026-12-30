\name{ensemble}


\docType{methods}

\alias{ensemble}
\alias{ensemble,sdmModels-method}
\alias{ensemble,sdmModels,Raster-method}
\alias{ensemble,sdmModels,SpatRaster-method}
\alias{ensemble,sdmModels,data.frame-method}

\title{Ensemble Forecasting of SDMs}

\description{
Make a raster object with a weighted averaging over all predictions from several fitted models in a sdmModels object.
}
\usage{
\S4method{ensemble}{sdmModels}(x, newdata, filename = "", setting, overwrite = FALSE, pFilename = "",...)
}


\arguments{
  \item{x}{a sdmModels object}
  \item{newdata}{raster object or data.frame, can be either predictors or the results of the \code{predict} function}
  \item{filename}{optional character, output file name (if newdata is raster object)}
  \item{setting}{list, contains the parameters that are used in the ensemble procedure; see details}
  \item{overwrite}{logical, whether existing filename is overwritten (if exists and filename is given) }
  \item{pFilename}{it is ignored if newdata is the output of \code{predict}, otherwise, since the ensemble first calls \code{predict} function, it specifies the filename to write the output of \code{predict (if newdata is raster) }}
  \item{...}{Named prediction options \code{parallelSetting}, \code{batchSize}, \code{memoryLimit} and \code{report} are passed to \code{\link{predict}}. Additional arguments are raster write options.}
}
\details{
ensemble function uses the fitted models in an \code{sdmModels} object to generate an ensemble/consensus of predictions by multiple individual models. Several \code{ensemble} methods are available and can be defined in the setting argument.

With predictor layers or columns, use, for example,
\code{ensemble(m, predictors, setting=list(method="unweighted"), parallelSetting=list(ncore=2, fork=FALSE), batchSize=100000)}.
Workers run the individual predictions. The combination step is unchanged.
Use one of \code{parallelSetting}, \code{parallelSettings}, \code{ncore} or
\code{nc}, either directly or in \code{setting}. Prediction options are
unused when supplying previously computed predictions.

Check that scores are comparable before averaging. Several methods,
including ENFA, estimate relative suitability. A common range of zero
to one does not imply a common calibration or a probability of occurrence.
Interpret the combined index in light of each model's scale.
Native \code{mahal.dismo}
scores can be negative. Combining them with another method issues a warning
unless only threshold votes or their entropy are requested. The optional
\code{score="chisq"} score is bounded but is not a calibrated occurrence probability.

Predictions and their evaluation scores are matched by model ID. By default, weighted averages use AUC for binomial responses and RMSE for Poisson and Gaussian responses. For RMSE, MAE and deviance, lower errors receive greater weight. Weights are normalised separately for each species. If some predictions are missing, the available models share the remaining weight. A weighted mean is missing if no contributing prediction is available.

When both weighted and unweighted variants of a two-step method are requested
together, they reuse the same first-stage means or medians within each species.
For example, use \code{setting = list(method = c("mean-weighted", "mean-unweighted"))}.

A list of settings can be introduced in the \code{setting} argument including:

- \code{method}: a character vector, specifies which ensemble method(s) should be employed (multiple choice is possible). The details about the available methods are provided at the end of this page.

- \code{stat}: if the \code{method = 'weighted'} is used, it specifies which evaluation metrics can be used as weight in the weighted averaging procedure. Alternatively, one may directly introduce weights (see the next argument).

- \code{weight} is an optional vector of finite weights, one per selected model. Name the entries with model IDs or supply them in the order of \code{id}. The following rule applies to both supplied weights and weights derived from evaluation statistics, including TSS. After model selection and any conversion of lower-is-better statistics, weights are adjusted separately for each species. If the smallest weight is zero or negative, add \code{0.1 - min(weight)} to every weight for that species. Then apply \code{power} and divide by the sum. Strictly positive weights keep their original ratios before applying \code{power}.

For example, \code{c(-0.1, 0, 0.4, 0.7, 0.9)} becomes \code{c(0.1, 0.2, 0.6, 0.9, 1.1)}. With the default power, divide by 2.9. Equal weights, including all zeros, give an equal share to every model. A supplied zero now receives a positive share. To exclude a model, omit it from \code{id} and supply weights only for the retained IDs.

Missing predictions at a site or cell redistribute the adjusted weights over the available models. The shift is not recalculated per cell. For two-step methods the first step remains unweighted within each modelling method. The method weights are the means of the adjusted model weights, normalised across methods.

- \code{id}: numeric vector, specifies the model IDs that should be considered in the ensemble procedure. If missing, all the models that are successfully fitted are considered.

- \code{expr}: A character or an expression, specifies a condition to select models for the ensemble procedure. For example: \code{expr = 'auc > 0.7'} only uses models with AUC metric greater than 0.7. OR  \code{expr = 'auc > 0.7 & tss > 0.5'} subsets models based on both AUC and TSS metrics.

- \code{wtest}: character, specifies which test dataset ("training", "test.dep", or "test.indep") should be used to extract the statistic (stat) values as weights (if a relevant method is specified).

- \code{opt}: numeric, if a threshold_based metric is used or is selected in \code{stat} or in \code{expr}, \code{opt} specifies the threshold selection criterion. The possible value can be between 1 to 15 inclusive for \code{"sp=se", "max(se+sp)", "min(cost)", "minROCdist", "max(kappa)", "max(ppv+npv)", "ppv=npv", "max(NMI)", "max(ccr)", "prevalence", "max(MCC)", "P10", "P5", "P1", "P0"} criteria, respectively.

- \code{alpha} gives the two-sided significance level for \code{method = 'ci'}. The default of 0.05 gives a 95\% interval. Supply a single number strictly between 0 and 1, or a percentage strictly between 1 and 100. For compatibility, fractions above 0.8 (after converting percentages) are read as confidence levels. Thus 0.05, 5, 0.95 and 95 are equivalent.

- \code{power}: numeric (default = 1), a value to which the weights are raised. Greater value than 1 affects weighting scheme (for the methods e.g., "weighted") to increase the weights for the models with greater weight. For example, if weights are c(0.2, 0.2, 0.2, 0.4), raising them to power 2 would result to new weights as c(0.1428571, 0.1428571, 0.1428571, 0.5714286) that cause greater contribution of the models with  greater performances to the ensemble output.


---> The available ensemble methods (to be specified in \code{method}) include:
 
 -- 'unweighted': unweighted averaging/mean.
 
 -- 'weighted': weighted averaging.
 
 -- 'median': median.
 
 -- 'pa': mean of predicted presence-absence values (predicted probabilities are first converted to presence-absence given a threshold (\code{opt} defines which threshold optimisation strategy should be used), then they are averaged).
 
 -- 'mean-weighted': a two step averaging, that can be used when several replications are available for each modelling method (e.g., fitted through bootstrapping or cross-validation resampling approaches); it first takes an unweighted mean over the predicted values of multiple replications for each method (within model averaging), then a weighted mean is employed to combine the probabilities of different methods (between models averaging).

-- 'mean-unweighted': same as the previous one, but an unweighted mean is also used for the second step (instead of weighted mean).

-- 'median-weighted': same as the 'mean-weighted', but the median is used in the first step.

-- 'median-unweighted': another two-step method, median is used for the first step and unweighted mean is used for the second step.

----> in addition to the ensemble methods, some other methods are available to generate some outputs that can represent uncertainty:

-- 'uncertainty' or 'entropy': this method generates the uncertainty among the models' predictions that can be interpreted as model-based uncertainty or inconsistency among different models. It ranges between 0 and 1, 0 means all the models predicted the same value (either presence or absence), and 1 refers to maximum uncertainty, e.g., half of the models predicted presence (or absence) and the other half predicted the opposite value.

For \code{pa} and \code{entropy}, each finite prediction contributes one
vote using its model's own threshold. Cells with no votes remain missing.
A single vote gives zero entropy.

For \code{stdev}, \code{cv} and \code{ci}, each row or raster cell uses its own set of finite model predictions, with equal weights. All three return \code{NA} when fewer than two predictions are available.

-- 'stdev' gives the sample standard deviation \eqn{s} of the predictions, using divisor \eqn{n-1} for \eqn{n} finite predictions.

-- 'cv' gives \eqn{s} divided by the mean prediction. A zero mean yields \code{NA}. The ratio keeps the sign of the mean and can be unstable for means near zero.

-- 'ci' gives a nominal Student t interval around the mean prediction. The half-width is \code{qt(1 - alpha/2, df = n - 1) * s / sqrt(n)}. Tables give the lower and upper limits. Rasters give the full width (upper minus lower) in one layer. The limits are not clipped to the response range. Models fitted to overlapping data can have correlated predictions, so the nominal confidence level may differ from actual coverage. The interval refers to the ensemble mean. It does not estimate uncertainty for a future observation.

For raster predictions with finite or missing values, recover the limits as follows.
\preformatted{
en <- ensemble(x, newdata, setting = list(method = c('mean','ci')))
ci.lower <- en[[1]] - en[[2]] / 2
ci.upper <- en[[1]] + en[[2]] / 2
}
}

\value{
 - a Raster object if \code{predictors} is a Raster object
 
 - a numeric vector (or a data.frame) if \code{predictors} is a data.frame object
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}

\seealso{\code{\link{sdm}}, \code{\link{predict}}, \code{\link{evaluates}}}

\examples{
\dontrun{


file <- system.file("external/species.shp", package = "sdm") # get the location of the species data

species <- vect(file) # read the shapefile

path <- system.file("external", package = "sdm") # path to the folder containing the data

lst <- list.files(path = path, pattern = 'asc$', full.names = TRUE) # list the full path and name(s) of the raster files 


# rast is a function in the terra package, to read/create a multi-layers SpatRaster dataset
preds <- rast(lst) # making a SpatRaster object

d <- sdmData(formula = Occurrence ~., train = species, predictors = preds)

d

# fit the models (5 methods, and 10 replications using bootstrapping resampling procedure):
m <- sdm(formula = Occurrence ~., data = d, methods = c('rf', 'tree', 'fda', 'mars', 'svm'),
          replication = 'boot', n = 10)
    
# ensemble using weighted averaging based on AUC statistic:    
p1 <- ensemble(x = m, newdata = preds, filename = 'ens.img', setting = list(method = 'weighted', stat = 'AUC'))
plot(p1)

# ensemble using weighted averaging based on TSS statistic
# and optimum threshold criterion 2 (i.e., max(se+sp)) :    
p2 <- ensemble(x = m, newdata = preds, filename = 'ens2.img', setting = list(method = 'weighted',
                                                                  stat = 'TSS', opt = 2))
plot(p2)

}


}

\keyword{spatial}
\keyword{sdm}
\keyword{modelling}
\keyword{learning}
