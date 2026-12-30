\name{sdmSetting}

\alias{sdmSetting}
\alias{sdmSetting,ANY,sdmdata,character-method}
\alias{show,sdmSetting-method}

\title{creating sdmSetting object}

\description{
Creates sdmSetting object that holds settings to fit and evaluate the models. It can be used to reproduce a study.
}

\usage{
sdmSetting(formula, data, methods, interaction.depth = 1, n = 1, replication = NULL, cv.folds = NULL,
     test.percent = NULL, bg = NULL, bg.n = NULL, var.importance = NULL, response.curve = TRUE,
     var.selection = FALSE, modelSettings = NULL, seed = NULL, parallelSetting = NULL,
     distribution = NULL, ...)


}

\arguments{
  \item{formula}{specifies the structure of the model}
  \item{data}{sdm data object or data.frame including species and feature data}
  \item{methods}{character vector, name(s) of the algorithms}
  \item{interaction.depth}{level of interactions between predictors}
  \item{n}{number of replicates (run)}
  \item{replication}{replication method (e.g., 'subsampling', 'bootstrapping', 'cv')}
  \item{cv.folds}{A single fold count for random cross-validation or a vector of integer fold labels, one per training record. Supplying this argument selects cross-validation. See Details.}
  \item{test.percent}{test percentage if subsampling is in the selected replication methods}
  \item{bg}{method to generate background}
  \item{bg.n}{number of background records}
  \item{var.importance}{logical, whether to calculate one pooled importance result per fit, including any independent records. For held-out importance, request the partition with \code{\link{getVarImp}}. Use \code{FALSE} to skip it.}
  \item{response.curve}{logical, whether response curves should be considered}
  \item{var.selection}{logical, whether variable selection should be considered}
  \item{modelSettings}{optional named list of method settings. Use \code{fitSettings} and \code{predictSettings} to distinguish fitting and prediction arguments. Public predictions use the prediction settings stored with each fitted model.}
  \item{seed}{default is NULL, either logical, specifies whether a seed for random number generator should be considered, or a numeric to specify the exact seed number}
  \item{parallelSetting}{an optional named list controlling worker count, strategy and backend. See Details.}
  \item{distribution}{Optional character string or named character vector of response distributions. Supported values are \code{"binomial"}, \code{"poisson"} and \code{"gaussian"} (alias \code{"normal"}).}
  \item{...}{additional arguments}
  }
\details{
For fixed folds, use at least two distinct integer labels. Records with the
same label are held out together, in increasing order of the labels. The
labels need not be consecutive. Each training record is held out once per
repeat. If \code{n} exceeds one, the same partition is used repeatedly,
for example to repeat stochastic fits. Repeats of each fold are consecutive.
For new random partitions at each repeat supply a single fold count instead.

Generate or align fold labels after \code{\link{sdmData}} has removed missing
or duplicate records and appended any background. Supply labels in the order
of \code{as.data.frame(data, grp="train")}, or name the vector with the
\code{rID} values of that table. Independent test records are excluded.
The same assignment is used across methods and responses. A saved setting
matches these IDs when reused. IDs are local to the data object, so supply
fresh labels if the observations change.

No automatic stratification or reassignment is applied to fixed folds.
For a binomial response with both classes, each training subset must retain
both classes. A test fold may contain only one class, in which case AUC is
unavailable. Check the held-out row positions with
\code{\link{getReplication}(m, id=1, index=TRUE)}.

The default distribution is \code{"binomial"} for occurrence data, \code{"poisson"} for non-negative counts and \code{"gaussian"} for continuous observations. Use \code{distribution="gaussian"} to fit a Gaussian model to integer measurements. For multiple responses, supply one distribution for all of them or name the overrides, as in \code{c(cover="gaussian", abundance="poisson")}. Unnamed responses in a partially specified mapping use their data defaults. A saved setting retains its selected distributions when reused without an override.

A binomial fit requires occurrence data. A Poisson fit requires non-negative integer observations. Methods are selected separately for each response. A warning identifies excluded methods, and fitting stops if a response has no compatible method. A method-specific family specified in \code{modelSettings} should agree with the response distribution. Regression trees and forests can predict numeric values without fitting a likelihood for the requested family.

using sdmSetting, the feature types, interaction.depth and all settings of the model can be defined. This function generates a sdmSetting object that can be specifically helpful for reproducibility. The object can be shared with other users or may be used for other studies.

For numeric predictors, \code{a:b} or \code{product(a,b)} creates a single product. Include the main effects explicitly, as in \code{y ~ a + b + a:b}. Use \code{int(a+b+z)} for all pairwise products within the specified group. A function such as \code{log(b)} contributes the transformed values. Include \code{b} separately to fit its untransformed values as well.

For calculations involving several operations on each row, use \code{I()}. For example, \code{y ~ a + I(log(a) * b) + I(sqrt(abs(b-z)))} gives three predictor columns. The expression must produce one value per row, independent of which other rows or raster cells are being predicted. Keep transformations learned from the training records, such as \code{scale(a)} and \code{poly(b,2,raw=FALSE)}, as separate formula terms. Use \code{offset(log(effort))} as described in \code{\link{sdm}}.

Nested models such as \code{y ~ a + m(z ~ b)} and automatic feature selection with \code{auto()} are unsupported. Earlier versions could silently fit only the remaining terms. To repeat an analysis that used either construct, specify the intended predictors explicitly and refit.

The setting stores the training knots for \code{hinge(a,k=3)} and the fitted basis coefficients for \code{poly(b,degree=2,raw=FALSE)}. Prediction reuses these values for each table row or raster cell. By default (\code{clamp=FALSE}), a hinge continues linearly on its active side beyond the training range and can exceed one. Use \code{hinge(a,k=3,clamp=TRUE)} to hold its values at the nearest training endpoint outside that range. For example, with training values from 0 to 10 the rising hinge starting at 0 gives 1.2 at 12 by default and 1 when clamped. The option applies only to the hinge term. It leaves other predictors and the response scale unchanged. A named hinge term takes precedence over \code{hinge(.)} for that predictor.

The default \code{raw=TRUE} in an sdm polynomial term gives ordinary powers. Refit older models that omitted formula terms or lack fitted polynomial coefficients.

Use a numeric \code{seed} for a reproducible fit. With \code{seed=TRUE} a seed is sampled and saved in the setting. Use \code{seed=FALSE} to clear the seed. By default \code{NULL} retains a supplied setting's seed, if any.

When constructing the default \code{maxNet} formula, predictors that are constant in a training fold are omitted for that fit. For example, an indicator for a category absent from a fold has no range for hinge features. A user-supplied feature formula is kept as supplied.

By default fitting runs sequentially. Specify \code{parallelSetting=list(ncore=2, strategy="species")} to distribute species among two workers. Use \code{ncore} inside the list or as a separate fitting argument. An explicit value inside the list takes precedence.

The fitting strategy can be \code{"species"}, \code{"method"}, \code{"replicate"}, \code{"simple"} (one task per model) or \code{"auto"}. Each group stays on one worker. Fewer groups than workers can leave some workers idle. Without replication, \code{"replicate"} gives a warning and uses individual fits. The default \code{"auto"} chooses a grouping with the most groups, or individual fits if there are fewer groups than workers. Model IDs and training records are independent of this grouping.

The default \code{method="parallel"} starts separate R sessions (PSOCK) on macOS and Windows. Other supported systems can fork in a non-interactive process. Use \code{fork=FALSE} for PSOCK or request \code{fork=TRUE} in a suitable non-interactive Unix session. Avoid forking with graphics or multithreaded libraries. Interactive sessions, detected graphical front ends, a loaded rJava namespace and Maxent use separate sessions for pools created by the package. Supply \code{hosts} for a vector of accessible PSOCK hosts or \code{cluster} to reuse a live cluster. Its length determines the worker count. A caller-supplied cluster remains the caller's responsibility and is omitted from the fitted object's settings. Internally created workers are stopped after the call, including on error.

For a stable parallel cluster, fitting sends the inputs once per worker. Use \code{schedule="auto"} (default), \code{"static"} or \code{"dynamic"} inside \code{parallelSetting}. Automatic scheduling assigns the next group to a free worker when there are more groups than workers. Grouping still follows \code{strategy}. Supply a numeric \code{seed} to reproduce the resampling and model streams independently of the order of completion.

For fitting and prediction, local cluster workers use the calling session's library paths and installation of \pkg{sdm} during package loading. Supplied workers recover their own search paths afterwards. An already loaded namespace is never replaced. Restart any workers that have loaded a different version of \pkg{sdm}. If the package on disk changed during the session, restart R as well.

Supply one entry per worker in \code{hosts}, repeating names for multiple slots. Provision the same package versions on each host. An incompatible sdm version or missing dependency stops the call. For these clusters, \code{report=TRUE} in the list shows worker processes, memory and thread settings. Other package version differences warn by default. Set \code{strict=TRUE} to stop on those differences or failed prediction dispatch. The caller manages an externally registered backend and its workers.

With \code{method="future"}, an active non-sequential future plan is reused. Otherwise a temporary cluster plan is installed and the old plan is restored on exit. When a cluster or hosts are supplied as well as an active non-sequential plan, a warning explains that the parallel engine will use the supplied workers while leaving the active plan intact.

With \code{method="foreach"}, register a backend before the call, for example with \code{doParallel::registerDoParallel(cl)}. Its registered worker count applies. A missing backend or an explicit cluster or hosts triggers a warning and use of the parallel engine. The older \code{doParallel} expression now gives a warning and is ignored to protect the session's registration.

Each worker needs the same version of sdm and the packages required by the selected methods. Self-contained custom functions are sent with the workload. Use namespace-qualified functions for external dependencies. Worker setup can take longer than fitting small models sequentially.

}

\section{Count trees and forests}{
The following defaults apply to new Poisson fits with equal observation
effort. For varying exposure, use a Poisson GLM with an effort offset.
The \code{rpart} method uses its Poisson option. With supported versions
of \code{ranger}, the default split rule for counts is \code{"poisson"}.
A user-specified split rule takes precedence. Older versions without
\code{poisson.tau} retain the regression default and issue a warning.

The \code{cart} and \code{rf} methods retain their regression splits.
For an estimated training mean \eqn{m>0}, prediction uses a Gamma-Poisson
estimate of each leaf rate, \eqn{(s+a)/(n+a/m)}, where \eqn{s} is the sum
of counts, \eqn{n} is the number of records in the leaf and
\eqn{a=1/\mathrm{poissonCV}^2}. The prior coefficient of variation
\code{poissonCV} defaults to 1. Each tree in a forest uses its own sampled
records including repeated draws. Calculating these rates requires an
in-bag matrix during fitting and extra storage for the leaf rates.
The fitted engine returned by \code{getModelObject} retains its raw estimates
and diagnostics. Use \code{predict} on the \code{sdmModels} object for
the adjusted predictions. Previously saved models retain their original
prediction behaviour.

Use \code{modelSettings=list(cart=list(poissonCV=Inf), rf=list(poissonCV=Inf),
ranger=list(splitrule="variance"))} to request the earlier estimates for
these three methods. No positive rate is inferred from an all-zero training
sample. A fit may fail or have infinite held-out deviance. Inspect model
success and evaluation results. These defaults do not fit a zero-inflated
model or change how Poisson deviance is calculated.
}

\value{
 an object of class \code{sdmSettings}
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
file <- system.file("external/pa_df.csv", package = "sdm")

df <- read.csv(file = file)

head(x = df) 

d <- sdmData(formula = sp ~ b15 + NDVI, train = df)

# generate sdmSettings object:
s <- sdmSetting(formula = sp ~., methods = c('glm', 'gam', 'brt', 'svm', 'rf'),
          replication = 'sub', test.percent = 30, n = 10, modelSettings = list(brt = list(n.trees = 500)))

s


}
}

\keyword{spatial}
\keyword{model}
\keyword{data}

