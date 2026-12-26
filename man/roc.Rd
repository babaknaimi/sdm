\name{roc}

\alias{roc}
\alias{getRoc}
\alias{roc,vector,vector-method}
\alias{roc,sdmEvaluate,ANY-method}
\alias{roc,sdmEvaluate-method}
\alias{roc,sdmModels-method}
\alias{roc,sdmModels,ANY-method}
\alias{getRoc,vector,vector-method}
\alias{getRoc,sdmModels,ANY-method}

\title{Plot receiver operating characteristic curves}

\description{
Plot sensitivity against the false positive rate with the area under the
curve (AUC), or extract the ROC coordinates for further analysis.
}

\usage{
roc(x, p = NULL, species = NULL, method = NULL, replication = NULL, run = NULL,
     wtest = NULL, smooth = FALSE, legend = TRUE,...)
     
getRoc(x, p,...)
}

\arguments{
  \item{x}{An \code{sdmModels} object or a vector of binary observations. For \code{roc}, a binary \code{sdmEvaluate} object is also accepted.}
  \item{p}{For fitted models, an optional vector of model IDs. For observed values, the corresponding predicted scores.}
  \item{species}{the name of species should be specified (required if x is \code{sdmModels} containing models for several species)}
  \item{method}{a character vector with the name of modelling methods that one needs to get the roc plot for (if NULL  [default], all methods in the object are considered); only if x is \code{sdmModels}}
  \item{replication}{a character vector with the name of replication methods (i.e., 'sub','cv','boot') that one needs to get the roc plot for}
  \item{run}{if x is \code{sdmModels}, and the models are fitted through a replication procedure, run specifies which runs of the partitioning (replications) are required; if NULL, all are considered}
  \item{wtest}{evaluation for which test datasets are required, maximum 2 names from 'training', 'test.dep', 'test.indep' (i.e., evaluation for training data, dependent test dataset, and independent test dataset, respectively)}
  \item{smooth}{Logical. Use a running-line smoother for display, keeping the endpoints and bounding the result between zero and one. The AUC uses the original scores.}
  \item{legend}{logical, specified whether a legend including AUC statistic is required on the plot}
  \item{...}{For \code{roc}, graphical parameters and the options below. For \code{getRoc}, model selection arguments.}
  }
\details{
Use \code{getRoc(x, species=1)} or a species name. Use \code{p} for specific model IDs. In \code{getRoc}, \code{wtest} (also \code{test}) selects one partition. By default, each selected model uses its independent evaluation when available, followed by its dependent evaluation, then training. A missing explicitly requested evaluation produces a warning with the omitted model ID. If none are available, the function stops. For comparisons in one plot, \code{roc} defaults to partitions shared by the selected models.

For fitted models, each combination of method and replication type has
its own panel. Faint lines show individual runs. The stronger line averages
coordinates across runs at matching quantiles of their predicted scores.
Mean AUC is the arithmetic mean of the stored AUC values for those runs.
A split with only one observed class has no defined ROC curve. The plot
warns and omits that split from both series when comparing two datasets.
When all three datasets are available, the plot compares the two test sets.

Base graphics are the default. Use \code{legend.cex=1.2} to enlarge the AUC
legend. Its default follows \code{cex}. Each legend is measured against
its own panel. Small panels use abbreviated headings. Plots continue on
additional pages when the device cannot accommodate all panels. A PDF
device or a sequence of numbered image files preserves every page.

Supply one or two colours in \code{col} for the summary curves in dataset
order. A vector of four colours gives the first summary and its replicates
followed by the second summary and its replicates. The base plot also accepts
\code{main}, \code{xlab}, \code{ylab}, \code{lwd}, \code{lty} and other
parameters of \code{plot.default}.

Set \code{gg=TRUE} for optional ggplot2 graphics. The facet heading gives
the AUC values in legend order. If ggplot2 3.4 or newer is unavailable,
the function warns and uses base graphics.
}

\value{
\code{roc} draws the plot and invisibly returns \code{NULL} for base
graphics or the final plot for ggplot2. \code{getRoc} returns a matrix of
false positive rate and sensitivity for vectors or a list of matrices for
the selected model evaluations.
}


\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}


\examples{
observed <- c(1,1,0,1,0,0,0,1,1,1,0)
scores <- c(.69,.04,.05,.95,.04,.65,.09,.61,.75,.84,.15)
roc(observed, scores, legend.cex=1.1)

\dontrun{
file <- system.file("external/model.sdm", package = "sdm")

m <- read.sdm(filename = file) # a sdmModels Object (fitted using sdm function)

roc(x = m)

roc(x = m, p = 1) # for the first model

roc(x = m, p = 1:2, legend.cex = 1.15)

roc(m, gg = TRUE)

roc(x = m, method = 'glm', smooth = TRUE) # only for models fitted using glm method & with smoothed curve


}
}

\keyword{spatial}
\keyword{accuracy}
\keyword{model}
