\name{add}

\alias{add}
\alias{getmethod}
\alias{getmethodNames}
\alias{add,list,character-method}
\alias{add,list,missing-method}
\alias{add,sdmCorrelativeMethod,character-method}
\alias{add,sdmCorrelativeMethod,missing-method}
\alias{getmethod,character-method}
\alias{getmethodNames,ANY-method}

\title{Register or inspect a modelling method}

\description{
Use \code{getmethodNames} to list the modelling methods available in the
current R session. Use \code{getmethod} to inspect or copy a method and
\code{add} to register a new definition for use with \code{\link{sdm}}.
}

\usage{
add(x, w, echo,...)

getmethod(x, w,...)

getmethodNames(w,...)

}

\arguments{
  \item{x}{For \code{add}, a named list defining a method or a renamed
  \code{sdmCorrelativeMethod} object from \code{getmethod}. For
  \code{getmethod}, the method name or an alias.}
  \item{w}{Character. Use \code{"sdm"} (the default) for modelling methods.}
  \item{echo}{Logical. Print a message on successful registration. Default is \code{TRUE}.}
  \item{...}{For \code{getmethodNames}, optional \code{alt} and \code{distribution} arguments.}
}
\details{
Supply \code{distribution} to \code{getmethodNames} to filter the registered modelling methods, for example \code{getmethodNames(alt=FALSE, distribution="poisson")}. Omitting it lists all registered methods.

For a new method, declare the supported response types in \code{modelTypes}. Use \code{"gaussian"} for continuous regression, \code{"ab"} or \code{"poisson"} for counts, and \code{"pa"}, \code{"pb"} or \code{"po"} for occurrence data. The code \code{"n"} means nominal. For example, a method supporting continuous and count regression can declare \code{modelTypes=c("gaussian","ab")}. Methods with no declaration retain their legacy occurrence behaviour. They are excluded from continuous and count fits. The author of the method must implement the declared response types, using the \code{distribution} slot of \code{sdmVariables} in \code{settingRules} when needed.

A copy may have different settings from the original. Give the copy a
new \code{name}. Aliases already in use stay with the original method.
Supply any new aliases in the \code{aliases} slot. For a list definition,
the first element of \code{name} gives the method name and subsequent
elements are its aliases. Names and aliases must be available. Register
the method again in a new R session before using saved models fitted with it.

For a new list definition, supply \code{fitFunction} and
\code{predictFunction} as functions or their names. Declare any required
packages in \code{packages}. Use named lists \code{fitParams} and
\code{predictParams} to map function arguments to data. For example,
\code{fitParams=list(formula="standard.formula", data="sdmDataFrame")}
passes the formula and training records to a model fitting function.
\code{predictParams=list(object="model", newdata="sdmDataFrame")} passes
the fitted object and predictor values to a prediction function.

An additional argument in either list may be a function. Its formal
argument names identify the inputs to supply. For example,
\code{function(sdmVariables) sdmVariables@response} gives the current
species. Input names include \code{sdmVariables} for species metadata,
\code{standard.formula} for the current model formula, \code{sdmX} for
predictors and \code{sdmDataFrame} for the feature table (including the
response during fitting). The response vector \code{sdmY} is available
during fitting and the fitted object \code{model} during prediction.
These functions run for the current sample or prediction block, including
repeated draws in bootstrap training data.
}

\section{Settings for selected methods}{
The aliases \code{"ANN"} and \code{"ann"} select \code{"mlp"}, the multilayer
perceptron from \pkg{RSNNS}. The radial basis function network is \code{"rbf"}.
Use the primary method name in \code{modelSettings}.

To adjust Maxent regularization for a single call to \code{\link{sdm}}, use
\code{modelSettings=list(maxent=list(beta=5))}. To compare the default and
modified settings in one run, copy \code{getmethod("maxent")}, change its
\code{name} and \code{fitSettings$beta}, then register the copy with \code{add}.
Supply categorical variables as factors. The fitted feature transformation
creates indicator columns and applies the same labels at prediction time.

The \code{"mahal.dismo"} method uses continuous predictors at presence
sites. Categorical predictors and their indicator columns are omitted with
a warning. At least two continuous predictors are required and their
covariance matrix must be invertible.
The default \code{score="dismo"} uses one minus the squared Mahalanobis
distance to the nearest observed presence. It can be negative and should
not be averaged directly with probability predictions.

For a bounded measure of environmental similarity, fit with
\code{modelSettings=list(mahal.dismo=list(score="chisq"))}.
This changes the reference to the mean of the presence sites. The score is
\code{pchisq(D2, df=p, lower.tail=FALSE)}, where \code{D2} is the squared
Mahalanobis distance to that mean and \code{p} is the number of fitted
predictors. Similarity equals one at the mean and approaches zero with
increasing distance. The chi-square interpretation assumes multivariate
normality and is approximate with parameters estimated from a sample.
This score measures suitability, not the probability of occurrence.
}

\value{
\code{add} registers the method in the current session and returns
\code{NULL} invisibly. \code{getmethod} returns an
\code{sdmCorrelativeMethod} object. \code{getmethodNames} returns a data
frame of methods and aliases by default, or a character vector of primary
names with \code{alt=FALSE}.
}

\references{
Etherington, T.R. (2019). Mahalanobis distances and ecological niche modelling:
correcting a chi-squared probability error. PeerJ 7, e6678.
\doi{10.7717/peerj.6678}

Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}



\examples{
# Fit logit and probit versions of the same model.
probit <- getmethod("glm")
probit@name <- "glmprobit"
probit@fitSettings$family <- binomial(link="probit")
if (!"glmprobit" \%in\% getmethodNames(alt=FALSE)) add(probit, "sdm")

set.seed(612)
x <- data.frame(a=rnorm(100), b=rnorm(100))
x$bird <- rbinom(100, 1, plogis(x$a - x$b))
d <- sdmData(bird ~ a + b, train=x)
m <- sdm(bird ~ a + b, d, methods=c("glm", "glmprobit"), seed=13)
p <- predict(m, x[1:5, c("a", "b")])
p
}

\keyword{method}
\keyword{extensible}
