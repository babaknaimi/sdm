\name{rcurve}

\alias{rcurve}
\alias{getResponseCurve}
\alias{rcurve,sdmModels-method}
\alias{rcurve,.responseCurve-method}
\alias{plot,.responseCurve-method}
\alias{getResponseCurve,sdmModels-method}

\title{Generate and plot response curves}

\description{
Calculate the response of species to the range of values in each predictor variable based on the fitted models in a sdmModels object.
}

\usage{
rcurve(x, n, id, mean, fun, confidence, gg,...)
     
getResponseCurve(x, id,...)
}

\arguments{
  \item{x}{A fitted \code{sdmModels} object. For \code{rcurve}, this can also be the result of \code{getResponseCurve}.}
  \item{id}{a numeric vector of model IDs or \code{"ensemble"} for a single ensemble of at least two fitted models}
  \item{n}{a character vector with the name of variables for which the response curve should be generated}
  \item{mean}{logical, specifies whether a mean should be calculated over responses to a variable when multiple models are specified in the id argument}
  \item{fun}{character or function (default: "mean"), summarises each numeric predictor held fixed while another predictor varies}
  \item{confidence}{Logical. Show pointwise spread across the selected models when plotting the mean. See Details.}
  \item{gg}{Logical. Use \pkg{ggplot2} when installed. Set \code{gg=FALSE} for base R graphics.}
  \item{...}{Additional plot arguments for \code{rcurve}. On fitted models,
  both functions accept \code{cache=TRUE} and \code{refresh=FALSE}.}
  }
\details{
Repeated calls with matching settings reuse the numerical values. Set
\code{refresh=TRUE} to replace the saved result, or \code{cache=FALSE}
to bypass the cache. See \code{\link{modelCache}}.

For binomial models, the reference values come from presence locations. For count and continuous models, each other predictor is held at its summary over the training group of the \code{sdmdata} object. Replicates use the same reference row. A factor is held at its most frequent level. The effort column in \code{offset(log(effort))} is held at its training mean and has no separate curve.

For \code{id="ensemble"}, \code{setting} is passed to \code{\link{ensemble}}. The default weighting statistic is AUC for binomial models and RMSE for Poisson and Gaussian models. To restrict curves to one species, use \code{species} or specify the appropriate model IDs in \code{setting}.


For a stored curve object \code{r}, use \code{plot(r)} or \code{rcurve(r)}.
Select variables with \code{plot(r, y="rain")} or \code{rcurve(r, n="rain")}.
Numeric predictors use lines. Each factor level has its own labelled point.
The panels share a response scale. Use \code{mean=FALSE} to see separate
model predictions instead of the pointwise mean.

With \code{mean=TRUE} and \code{confidence=TRUE}, shading or vertical
segments display the 2.5 and 97.5 percentiles (type 7) of finite model
predictions at each predictor value. At least two finite predictions
are required for an interval. These are descriptive summaries of the
selected fits. They do not measure uncertainty in the mean or give
prediction intervals for new observations. With few fits, the endpoints
can lie close to the observed extremes. A single fit or a single ensemble
has no spread across models.

When both numeric and categorical panels are requested, the optional
\pkg{gridExtra} package places both ggplot2 plots on one page. Without
it the two plots are returned as a list. Base graphics can display both
types together without either package.

Additional arguments for \code{getResponseCurve} and \code{rcurve} with
a fitted model include the following.

- \code{size} sets the number of grid points per numeric predictor
(default 100). A finer grid leaves the model spread at shared points unchanged.

- \code{includeTest} defaults to \code{FALSE}. Setting it to \code{TRUE} includes independent test rows in the displayed predictor ranges. For count and continuous models the fixed reference values still use only the training group.

- \code{...}: additional arguments for the \code{plot} function (e.g., xlab, ylab, main, col, lwd, lty)


}


\value{
 an object of class \code{.responseCurve} or a series of graphs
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
file <- system.file("external/model.sdm", package = "sdm")

m <- read.sdm(filename = file) # a sdmModels object (fitted using sdm function)



rcurve(x = m)

rcurve(x = m, id = 1) # for the first model

rcurve(x = m, id = 1:2)

r <- getResponseCurve(m, id=1:2, size=50)
plot(r, gg=FALSE)
rcurve(r, mean=FALSE, gg=FALSE)


}
}

\keyword{spatial}
\keyword{sdm}
