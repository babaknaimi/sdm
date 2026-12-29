\name{gui}
\alias{gui}
\alias{gui,sdmModels-method}
\alias{gui,sdmdata-method}
\title{Explore species data and fitted models in Shiny}
\description{
Use a local Shiny application to explore predictors, review variable
selection, display spatial records or inspect a fitted model collection.
Use \code{installAll("shiny")} if needed.
}
\usage{
\S4method{gui}{sdmModels}(x,...)
\S4method{gui}{sdmdata}(x,...)
}
\arguments{
  \item{x}{A fitted \code{sdmModels} object or an \code{sdmdata} object
  created by \code{\link{sdmData}}.}
  \item{...}{Use \code{launch=FALSE} to return the application,
  \code{theme="auto"} (default) for an optional bslib theme or
  \code{theme="classic"} for standard Shiny. With species data,
  \code{update=TRUE} enables replacement of a local object on confirmation.
  The default is \code{update=FALSE}. Other arguments go to
  \code{shiny::runApp} when launching.}
}
\details{
\strong{Data explorer.} Inspect predictor summaries, distributions and
relationships with individual responses.

In Explore, select up to eight predictors, including factors. Predictor
pairs uses training records for the selected species. Filter those records
by response or group. In Species vs predictors, choose up to eight
responses. Each row uses that species' available training data, independently
of the filters on the other views. Independent test records are excluded.

The base R matrices support cell clicks. Click a diagonal cell or a
species cell to open Distributions. Click another predictor pair for Linked
views. Drag a rectangle in predictor space or, when available, in the
original sampling coordinates. The highlighted rows correspond by record
ID. Double-click to clear or use Save IDs to export a CSV. The selection
does not change the training data. On large data sets the plots limit the
number of points drawn. Correlations, counts and selections use all
applicable records.

Correlation displays circles, squares or a heatmap. Pearson and Spearman
coefficients use pairwise complete, finite numeric training records across
species. A dash indicates an undefined coefficient. Automatic rendering
tries \pkg{GGally} for pairs and species panels and \pkg{corrplot} for the
correlation matrix. Both are optional. To install them explicitly, use
\code{installAll(c("GGally","corrplot"))}. The explorer falls back to
base R when a renderer is unavailable or unsuitable, including pairs
plots with more than 8,000 rows. Choose Base R to enable cell clicks.

Variable selection uses complete
numeric training records and the optional \pkg{usdm} functions
\code{vifstep} and \code{vifcor}. Review and edit the suggested removals,
or select them manually. Factors, survey effort and named inputs to
formula transformations are protected. Keep at least one predictor.
Review changes before fitting. For independent evaluation of a selection
procedure, repeat selection within each training fold.

With \code{gui(d, update=TRUE)}, confirming Apply and close replaces the
unchanged binding \code{d} in the immediate calling environment. This
requires a simple local object name, a local Shiny host and
\code{launch=TRUE}. Other copies and existing fits stay unchanged.
Use \code{d2 <- gui(d)} to keep a separate result. Cancelling leaves
the source unchanged.

\strong{Maps.} Both explorers offer a Map tab when coordinates and a
known coordinate reference system are available. With the optional
\pkg{leaflet} package, coordinates are transformed for display. The
initial map uses points only. Choosing Esri World Imagery or OpenStreetMap
requests online tiles for the area being viewed. For sensitive locations
keep the points-only view. Without \pkg{leaflet} a static map is shown.

\strong{Model explorer.} Each diagnostic has independent filters for
species, methods, replication types and model IDs. An empty selection
includes all matches. The model runs table also lists failed fits.
For binary responses the Evaluation tabs include ROC curves, calibration,
threshold optimisation, density, boxplot, statistics and a threshold table.
Compare up to two common datasets in ROC. With over six methods the first
six are preselected. Edit this selection or clear it for all methods.
Display separate curves for individual model IDs or a summary per method
and replication type. Choose the number of panels per page to navigate
larger selections. Other evaluations use one model. For numeric responses
inspect observed versus predicted values, residuals or statistics.

\strong{Diagnostics.} In Variable importance and Response curves,
choose Models or Ensemble. Ensembles require at least two fits for one
species. Set the aggregation method, statistic, evaluation data for
weights, threshold rule where applicable, and weight exponent.
For manual weights enter one ID and value per model, for example
\code{1=0.5, 2=0.3, 5=0.2}. See \code{\link{ensemble}} for the
weighting convention. The panel displays the corresponding R call.
A blank predictor selection uses all predictors.

The Variable importance plot describes pooled records, including any
independent test records. The dataset chosen for weights controls only
how the ensemble weights are derived. For held-out importance, request
\code{wtest} in \code{\link{getVarImp}} directly. The first ensemble
importance calculation uses random permutations. Call
\code{set.seed} before calculating it in R for repeatability.
The two interfaces share numerical results in \code{\link{modelCache}}.
}
\value{
With \code{launch=FALSE}, a Shiny app object. A launched data explorer
returns the revised data invisibly after confirmation or the original data
on cancellation. With fitted models the app runs until stopped.
}
\seealso{\code{\link{getVarImp}}, \code{\link{getResponseCurve}}, \code{\link{roc}}}
\examples{
\dontrun{
m <- read.sdm(system.file("external/model.sdm", package="sdm"))
gui(m)
d <- m@data
revised <- gui(d)
gui(d, update=TRUE)
}
}
\keyword{interface}
