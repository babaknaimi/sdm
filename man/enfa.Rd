\name{enfa}
\alias{enfa}
\alias{ENFA}
\title{Ecological niche factor analysis in sdm}
\description{
Specify \code{methods="enfa"} in \code{\link{sdm}} to explore differences
between occupied and available environments. This method uses R matrix
operations and requires no additional package. It applies to binary records
with a representative sample of available sites.
}
\details{
Pass the following options through \code{modelSettings=list(enfa=list(...))}.
\describe{
\item{\code{availability}}{With \code{"background"}, zero-coded records
describe availability. Use this for a separate representative background
sample, including manually coded presence-background data. With
\code{"survey"}, all training locations define availability. Use this only
when survey locations are representative of the accessible area.
\code{"auto"} (default) selects background when recorded as such by
\code{sdmData}, otherwise it assumes a representative survey with a warning.
Mixed observed absences and sampled background are unsupported.
Presence-only data require a separate sample of availability.}
\item{\code{nf}}{Number of specialization axes, default 1. The marginality
axis is always retained. For \eqn{p} predictors choose 1 to \eqn{p-1}.
Check sensitivity to this choice with independent observations.}
}
Each training split requires at least two continuous predictors, more
presence records and more available records than predictors, and stable,
full-rank axes. Standardize by the available mean and population standard
deviation. The direction of the occupied centroid defines marginality.
In the perpendicular subspace, specialization axes maximize ratios of
available to occupied variance. Fits with no identifiable direction or
unstable axes are rejected. Inspect \code{\link{getModelInfo}} for failures.

The prediction is \code{pchisq(D2, df=nf+1, lower.tail=FALSE)}.
The squared distance from the occupied centroid uses the inverse second
moment of occupied scores about the availability origin, as in the
\pkg{adehabitatHS} ENFA prediction convention. The decreasing transform
gives relative suitability on a zero to one scale. It has no calibrated
probability or significance interpretation. Validate rankings on held-out
sites. Check scale compatibility before combining scores with other methods.
ENFA is exploratory and its axes do not optimize predictive distance.
}
\value{
A fitted \code{sdmModels} object when called through \code{sdm}.
Use \code{\link{getModelObject}} for the fitted axes, standardization
parameters, availability choice and occupied score moments.
}
\references{
Hirzel A.H., Hausser J., Chessel D. and Perrin N. (2002).
Ecological-niche factor analysis: How to compute habitat-suitability maps
without absence data? Ecology 83, 2027--2036.

See also the \href{https://rdrr.io/cran/adehabitatHS/man/predict.enfa.html}{ENFA prediction notes}.
}
\examples{
set.seed(716)
d <- data.frame(temp=rnorm(150), cover=runif(150), rain=rnorm(150))
d$bird <- rbinom(150, 1, plogis(d$temp + d$cover - d$rain))
m <- sdm(bird~., sdmData(bird~., train=d), methods="enfa",
         modelSettings=list(enfa=list(availability="survey", nf=1)))
predict(m, d[1:3, 1:3])
}
\keyword{models}
