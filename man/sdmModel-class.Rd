\name{sdmModels-classes}

\docType{class}

\alias{sdmModels-class}
\alias{sdmEvaluate-class}
\alias{sdmFormula-class}

\alias{listORcharacter-class}
\alias{characterORnull-class}

\alias{CRSorNULL-class}
\alias{formulaORnull-class}
\alias{numericORnull-class}
\alias{characterORmissing-class}
\alias{listORnull-class}
\alias{functionORnull-class}
\alias{matrixORnull-class}
\alias{data.frameORnull-class}
\alias{functionORcharacter-class}
\alias{environmentORnull-class}
\alias{expressionORnull-class}
\alias{integerORnull-class}
\alias{data.frameORmatrix-class}
\alias{.pcaObject-class}

\alias{show,sdmModels-method}

\title{sdmModels classes}

\description{

An S4 class to keep all the information of fitted models as well as their evaluations.

}

\section{Slots}{
Slots for \code{sdmModels} objects
\describe{
\item{\code{data}}{The \code{sdmdata} object used for fitting.}
\item{\code{recordIDs}}{Training and test row mappings for each species.}
\item{\code{setting}}{The fitted model settings, including the formula, predictors, methods and distributions.}
\item{\code{run.info}}{A data frame describing each model run.}
\item{\code{replicates}}{The sampling partitions by species and replicate.}
\item{\code{models}}{The fitted models, evaluations and individual variable importance results.}
\item{\code{modelCache}}{An environment containing a list of reusable response curves and
ensemble importance results. See \code{\link{modelCache}}.}
}

Slots for \code{sdmEvaluate} objects
\describe{
\item{\code{observed}}{A numeric vector of observed values.}
\item{\code{predicted}}{A numeric vector of predicted values.}
\item{\code{statistics}}{A list of threshold-independent statistics.}
\item{\code{threshold_based}}{A data frame of threshold-based statistics.}
}

Slots for \code{sdmFormula} objects
\describe{
\item{\code{formula}}{The input formula.}
\item{\code{vars}}{Variable names and types.}
\item{\code{model.terms}}{The formula terms used in model fitting.}
\item{\code{data.terms}}{The formula terms used to prepare data.}
}
}

\author{Babak Naimi 

\email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}



\keyword{classes}
\keyword{spatial}
