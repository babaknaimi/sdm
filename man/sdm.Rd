\name{sdm}

\alias{sdm}
\alias{sdm,ANY,sdmdata,character-method}
\alias{sdm,sdmdata,.sdmCorSetting,ANY-method}
\alias{sdm,ANY,sdmdata,.sdmCorSetting-method}


\title{Fit and evaluate species distribution models}

\description{
Fits sdm for single or multiple species using single or multiple methods specified by a user in \code{methods} argument, and evaluates their performance.
}

\usage{
sdm(formula, data, methods,...)
}

\arguments{
  \item{formula}{specifies the structure of the model, types of features, etc.}
  \item{data}{a \code{sdmdata} object created using \code{\link{sdmData}} function}
  \item{methods}{method names or a saved setting created by \code{\link{sdmSetting}}}
  \item{...}{additional arguments}
  }
\details{
Use \code{cv.folds=5} for five random folds. For a fixed spatial partition,
pass a vector of integer block assignments as \code{cv.folds}, with one
entry for each retained training record. See \code{\link{sdmSetting}} for
record alignment and repeated fits. With presence-only records, random
partitioning samples the available presences without class stratification.

For \code{methods="maxlike"}, use presences (1) and a sample of background locations (0). The likelihood uses the zero-coded training rows as its reference sample. These rows should represent the study area, including places where the species may occur. Surveyed absences alone are unsuitable. A location sampled in both groups contributes to each group. Repeated bootstrap draws count each time. Refit earlier Maxlike models to use the corrected reference sample.

If the training data are classified as presence-absence, Maxlike warns once before fitting. The same warning is issued when training absences are combined with separate background draws. The fit proceeds using all zero-coded training rows. For example, use \code{sdmData(y ~ x, train=presences, bg=background)} with presence-only training records and a representative sample of available sites. An independent presence-absence test group does not enter the likelihood.

Maxlike standardizes the predictor columns using each fit's training records by default. Supply \code{starts} and \code{fixed} in model matrix column order, including the intercept when present, on that scale. For example, \code{modelSettings=list(maxlike=list(starts=c(0,0,0), fixed=c(0,NA,NA)))} fixes the intercept at zero and estimates two slopes. Fixed coefficients have zero standard error. Estimated coefficients have unavailable standard errors when \code{hessian=FALSE}, optimization fails to converge, or the curvature matrix cannot be reliably inverted.

When a formula includes scaling, PCA, hinges, thresholds or orthogonal polynomials, each resampled model learns the numeric transformation from its own training rows. Repeated bootstrap draws contribute repeatedly. The fitted transformation is reused for held-out and independent observations, permutation calculations and new predictions. Predictions from previously saved models without a per-model transformation continue to use their saved shared transformation. Refit those models to obtain split-specific transformations.

For example, \code{y ~ pca(temp + rain, n=1) + soil} replaces temperature and
rainfall by PC1 and keeps soil as a separate predictor. Use \code{pca(., n=2)}
for two components from the numeric predictors. Factors stay separate.
Use \code{n="90\%"} to retain the smallest number of components explaining at
least 90 percent of predictor variance. \code{n="auto"} uses 85 percent.
Omitting \code{n} requests three components or automatic selection for two
predictors. A numeric \code{n=1} requests one component. Use one PCA term
and literal settings per formula.

PCA centres predictors and divides by their training sample standard
deviations by default. Supply \code{scale=FALSE} inside the term to centre
only. A separate \code{scale()} term acting on PCA inputs is applied first
and replaces the default scaling unless \code{scale=TRUE} is explicit.
Use the original predictor values for projection. Permutation importance
and response curves change those predictors before applying the fitted
transformation. Printing a fitted object reports PCA use. Inspect the
components and variance for each fit with \code{getModelInfo(x, pca=TRUE)}.

For boosted regression trees, prediction and evaluation use the number of fitted trees by default. To use fewer trees, set \code{modelSettings=list(brt=list(fitSettings=list(n.trees=1100), predictSettings=list(n.trees=800)))}. A prediction scale requested for projection does not change the response scale used for evaluation.

With a saved setting \code{s}, use \code{sdm(d, s)} to reuse its formula on compatible data or \code{sdm(y ~ x, d, s)} to replace it. The model features are constructed from the current training records. For a replication method such as subsampling, specifying \code{n} overrides the saved number of replicates. Omitting \code{n} retains the saved count.

For counts collected with known positive survey effort, use \code{y ~ a + b + offset(log(effort))} in both \code{sdmData} and \code{sdm}. This currently requires a Poisson GLM with a log link and untransformed effort. A prediction table or raster must supply effort in the training units. Use effort one for the expected count per unit of effort. This assumes proportional exposure. Effort is held fixed during permutation and when plotting curves for environmental predictors.

Supply case weights in the order of the retained training records for the response. Training weights and numeric GLM offsets follow the selected rows, including repeated bootstrap draws. A training offset vector alone cannot supply offsets for independent or future data. Use the formula interface for projecting survey effort.

Use a numeric \code{seed} for reproducible partitions. For numeric responses or multiple fits, each fitting and permutation task uses a seed derived from the species, method, replicate and step. This makes R random draws independent of worker scheduling and can change stochastic results relative to earlier versions. Numeric individual importance uses the actual training or test rows of the requested partition.

Use the optional \code{distribution} argument to select the response distribution as described in \code{\link{sdmSetting}}. For example, \code{sdm(cover ~ x, data=d, methods="glm", distribution="gaussian")} fits a Gaussian GLM. Fractional observations, including proportions, default to Gaussian regression. Predictions use the response scale and may extend outside the observed range. Use \code{getmethodNames(alt=FALSE, distribution="gaussian")} to list compatible registered methods.

For \code{replication="boot"}, each replicate draws as many training rows as there are available training records for that response, with replacement. All occurrences of a repeated draw are fitted. The dependent test set contains each unselected row once. Independent test records remain separate.

sdm fits multiple models and can be used to generate multiple runs (replicates) of each method through partitioning (using one or several partitioning methods including: \code{subsampling}, \code{cross-validation}, and \code{bootstrapping}.

Each model is evaluated against training data, and if available, splitted data (through partitioning; called dependent test data as well, i.e., "dep.test") and/or indipendent test data ("indep.test").

User should make sure that the methods are available and the required packages for them are installed before putting their names in the function, otherwise, the methods that cannot be run for any reason, are excluded by the function. It is a good practice to call \code{\link{installAll}} function (just one time when the sdm is installed), that tries to install all the packages that may be needed somewhere in the \code{sdm} package.

A new method can be adopted and added to the package by a user using \code{\link{add}} function. It is also possible to get an instance of an existing method, override the setting and definition, and then add it with a new name (e.g., my.glm).

To fit models on disk, pass an existing directory in \code{filename}. For example, \code{m <- sdm(y ~ x, d, "glm", filename=tempdir())} creates a separate subdirectory for this call. Each successful fit is stored in its own file. Data, settings, model IDs, evaluation results and importance scores stay with the returned object. Use \code{\link{getModelObject}(m, id=1)} to retrieve a fit. Prediction and recomputed importance read the required model files. Small selected models can be sent to prediction workers without shared storage. See \code{\link{predict}} for cache limits. Fitting workers without access to the directory return their objects for writing in the main session.

The index path is \code{attr(m, "modelFile")}. Use \code{read.sdm(attr(m, "modelFile"))} to reopen the run. Keep \code{models.sdm} and all its companion files together. If you move the directory, reopen \code{models.sdm} at its new location. A temporary directory lasts only for the current R session. To create a portable single file, call \code{\link{write.sdm}(m, "survey.sdm")} while the model files are available. This reads all fitted objects into memory for export. After subsetting or combining models, use \code{write.sdm} to save the resulting selection.

The output would be a single object (\code{sdmModels}) that can be read/reproduced everywhere (e.g., on a new machine). A setting object can also be taken (exported) out of the output \code{sdmModels} object, that can be used to reproduce the same practice but given new conditions (i.e., new dataset, area. etc.)

Use, for example, \code{parallelSetting=list(ncore=2, strategy="replicate", fork=FALSE)} to fit replicate groups on two separate R workers. Other fitting strategies are \code{"species"}, \code{"method"}, \code{"simple"} (individual fits) and \code{"auto"} (default). With \code{parallelSetting=list(cluster=cl)} a supplied cluster is reused and kept open. See \code{\link{sdmSetting}} for worker ownership, registered foreach backends and future plans.

For a complete example of fitting and mapping with the same workers,
load \pkg{sdm} and run
\code{source(system.file("examples", "distributed.R", package="sdm", mustWork=TRUE))}.
Then call \code{sdmWorkerExample()} to compare two local workers with a serial run,
or \code{sdmWorkerExample(cl)} with a prepared PSOCK cluster on multiple hosts.
The example leaves a supplied cluster running.


}

\value{
 an object of class \code{sdmModels}
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}



\examples{
# Three geographic blocks along an east-west transect
sites <- data.frame(east=1:60, temp=sin(1:60), sp=rep(0:1, 30))
d <- sdmData(sp ~ temp + east, train=sites)
rows <- as.data.frame(d, grp="train")
block <- ceiling(rows$east / 20)
m <- sdm(sp ~ temp, data=d, methods="glm", cv.folds=block, var.importance=FALSE)
stopifnot(identical(getReplication(m, id=1, index=TRUE), which(block==1)))

\dontrun{
file <- system.file("external/pa_df.csv", package = "sdm")

df <- read.csv(file = file)

head(df) 

d <- sdmData(formula = sp ~ b15 + NDVI, train = df)

d
#----
# Example 1: fit using 3 models, and no evaluation (evaluation based on training dataset):

m <- sdm(formula = sp ~ b15 + NDVI, data = d, methods = c('glm', 'gam', 'gbm'))

m

# Example 3: fit using 5 models, and 
# evaluates using 10 runs of subsampling replication taking 30 percent as test:

m <- sdm(formula = sp ~ b15 + NDVI, data = d, methods = c('glm', 'gam', 'gbm', 'svm', 'rf'),
          replication = 'sub', test.percent = 30, n = 10)

m


# Example 3: fit using 5 models, and 
# evaluates using 10 runs of both 5-folds cross-validation and bootsrapping replication methods

m <- sdm(formula = sp ~., data = d, methods = c('gbm', 'tree', 'mars', 'mda', 'fda'),
          replication = c('cv', 'boot'), cv.folds = 5, n = 10)

m

# Example 4: fit using 3 models; evaluate the models using subsampling, 
# and override the default settings for the method brt:

m <- sdm(formula = sp ~ b15 + NDVI, data = d, methods = c('glm', 'gam', 'brt'), test.percent = 30,
          modelSettings = list(brt = list(n.trees = 500, train.fraction = 0.8)))

m

}

}

\keyword{spatial}
\keyword{model}
\keyword{data}
\keyword{species}
