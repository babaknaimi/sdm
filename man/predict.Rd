\name{predict}


\docType{methods}

\alias{predict}
\alias{predict,sdmModels-method}
\alias{predict,.maxlikeModel-method}

\title{sdm model prediction}

\description{
Make a raster or data frame with predictions from one or several fitted models in an \code{sdmModels} object.
}
\usage{
\S4method{predict}{sdmModels}(object, newdata, filename = "", id = NULL, species = NULL
          ,method = NULL, replication = NULL, run = NULL, mean = FALSE,
          overwrite = FALSE, parallelSetting = NULL, err = FALSE, ...,
          batchSize = NULL, memoryLimit = NULL, report = FALSE,
          parallelSettings = NULL, ncore = NULL, nc = NULL)
}


\arguments{
  \item{object}{sdmModels object}
  \item{newdata}{SpatRaster object, or data.frame}
  \item{filename}{character, an optional output filename for a raster or CSV file}
  \item{id}{numeric (optional), specifies which model(s) should be used if the object contains several models; with NULL all models are considered}
  \item{species}{character (optional), specifies which species should be used if the object contains models for multiple species; with NULL all species are used}
  \item{method}{character, names of fitted models, e.g., glm, brt, etc.}
  
  \item{replication}{character (optional), specifies the names of replication methods, if NULL, all available replications are considered}
  \item{run}{numeric (optional), works if replication with multiple runs are used}
  \item{mean}{logical, works if replication with multiple runs are used to fit the models, and specifies whether a mean should be calculated over all predictions of a replication method (e.g., bootstrapping) for each modelling method.}
  
  \item{overwrite}{logical, whether an existing output file may be replaced}
  \item{parallelSetting}{an optional named list controlling worker count, strategy and backend. See Details.}
  \item{parallelSettings}{Alternative spelling of \code{parallelSetting}.}
  \item{ncore, nc}{Optional worker count, equivalent to \code{parallelSetting=list(ncore=...)}. Supply only one of these four parallel arguments.}
  \item{err}{logical, whether to display details of unsuccessful predictions}
  \item{batchSize}{Optional positive whole number. Maximum number of complete cells per raster prediction batch, or rows per table batch. Use \code{Inf} to omit this extra limit. See Details before splitting user-defined methods.}
  \item{memoryLimit}{Optional positive number of MiB for estimated additional raster working memory on this host. Lower system and \code{terra} limits still apply.}
  \item{report}{Logical. Print the initial batch plan and any later reductions in raster read size.}
  \item{...}{ additional arguments, as for \code{\link[terra]{writeRaster}}}
  }
\details{
predict uses the fitted models in the sdmModels object to generate the predictions given newdata. A SpatRaster object (if the newdata is Raster) or a data.frame (if newdata is data.frame) will be returned.

The predictions can be generated for some of the models in the \code{sdmModels} object by specifying \code{id} (modelIDs) or explicitly specifying the names of \code{species}, or \code{method}, or \code{replication} or \code{run} (replications ID). 

For each prediction, a name is assigned which is an abbreviation representing the names of species, method, replication method, and run (replication ID). If the output is a SpatRaster object, \code{\link[terra]{metags}} function can be used to get full names of raster layers.


Raster prediction reads the required layers in row blocks. Each cell missing a required value remains missing in every layer, including entire missing blocks and rasters. If a model fails in a block, prediction is repeated without that model so that earlier and later cells use the same set of models. If every model fails the call stops.

Supply \code{batchSize}, \code{memoryLimit} and \code{report} by their full names. With \code{batchSize=NULL}, simple numeric raster predictions with untransformed linear features and the built-in glm, gam, rf, ranger, rpart, cart or brt methods normally target 100,000 complete cells per call. When splitting data across a parallel cluster, the default target is multiplied by the number of workers. An explicit \code{batchSize} is for the whole batch before splitting. Reads can be smaller because of grid geometry, missing cells, memory or \code{terra} blocks. A single wide row may need several prediction calls.

Other methods, transformed or partition-specific features and external parallel backends retain the previous raster block target by default. Some user methods depend on all rows seen in a call, for example when computing ranks or centring on new data. Do not request smaller batches unless the method can predict rows independently. If a smaller memory budget would change the default blocks for an unverified method, the call stops and asks for an explicit choice. Tables are predicted together unless \code{batchSize} is set. Batching a table reduces temporary feature data but the complete result must still fit in memory.

The raster planner estimates the room for dense blocks, feature and model calculations, output storage and concurrent workers. It considers host counters, visible Linux memory limits, \code{terra} settings and, for larger rasters where available, the R vector heap limit. The optional \pkg{ps} package supplies system counters on supported platforms. Unknown host limits use a conservative allowance. Memory estimates cannot enforce a process limit or account for all allocations in external methods or remote workers. For long runs the planner periodically checks available memory and may reduce later reads. A raster can be predicted in small batches even when its output fits in memory. An unnamed output written to a temporary file defaults to double precision unless you set the datatype. Nested write options supplied via \code{wopt} take precedence over the same settings passed directly.

For a file output, use a local filename such as \code{"predictions.tif"}. The raster is written in a temporary directory beside the destination and replaces an existing output only after prediction and writing succeed. The destination must differ from the input rasters. Allow enough disk space for the new raster while an old result is retained. Without a filename, \code{terra} may use temporary storage for large outputs. Use e.g. \code{wopt=list(datatype="FLT8S")} for double precision on disk.

For \code{maxNet} table predictions, rows with missing fitted predictors receive \code{NA}. Their positions are preserved, including when a whole batch has missing values.

Prediction runs sequentially by default. Use \code{parallelSetting=list(ncore=2, strategy="data", fork=FALSE)} to distribute rows or raster cells across separate R workers. The alternative \code{strategy="model"} distributes models. The default \code{"auto"} uses model groups when the package creates a fork cluster with at least as many models as workers, and data groups otherwise.

When the default parallel engine uses a stable cluster for several blocks of a supported simple raster projection, the selected prediction workload is retained temporarily on each worker. Small selected disk-backed fits can be kept for repeated batches. Use \code{parallelSetting=list(cluster=cl, cache=64)} to request at most 64 MiB of estimated fit sizes per worker. Available memory and an explicit raster allowance can lower this estimate. A value of zero disables this cache. Shared readable files can still be used. If a selected file is inaccessible to a worker, the controller sends a portable fit within this allowance or warns and predicts locally. A dispatch failure also warns and retries locally for the remainder of the call. Set \code{strict=TRUE} in the list to stop instead. These preflight checks apply to stable clusters. Registered backends need access to model files. With previously saved binary ranger fits verify stored evaluations before using ensemble weights. See \code{\link{read.sdm}}.

The default engine is \code{"parallel"}. Use \code{parallelSetting=list(cluster=cl)} to reuse workers. Local workers use the calling session's libraries during package loading. Workers on other hosts need their own matching installation. The caller retains responsibility for stopping the cluster. Workers started by this function are stopped on success or error. See \code{\link{sdmSetting}} for details on \code{hosts}, \code{fork}, registered foreach backends and future plans.

For a complete example of fitting and mapping with the same workers,
load \pkg{sdm} and run
\code{source(system.file("examples", "distributed.R", package="sdm", mustWork=TRUE))}.
Then call \code{sdmWorkerExample()} to compare two local workers with a serial run,
or \code{sdmWorkerExample(cl)} with a prepared PSOCK cluster on multiple hosts.
The example leaves a supplied cluster running.

}

\value{
 a SpatRaster object or data.frame
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}

\seealso{\code{\link{sdm}}, \code{\link{ensemble}}}

\examples{
\dontrun{

file <- system.file("external/species.shp", package = "sdm") # get the location of the species data

species <- vect(file) # read the shapefile

path <- system.file("external", package = "sdm") # path to the folder containing the data

lst <- list.files(path = path, pattern = 'asc$', full.names = TRUE) # list the full path and names of the raster files 


# rast is a function in the terra package, to read/create a multi-layers SpatRaster dataset
preds <- rast(lst) # making a SpatRaster object

d <- sdmData(formula = Occurrence ~., train = species, predictors = preds)

d

# fit the models (5 methods, and 10 replications using bootstrapping procedure):
m <- sdm(formula = Occurrence ~., data = d, methods = c('rf', 'tree', 'fda', 'mars', 'svm'),
          replication = 'boot', n = 10)
    
# predict for all the methods and the replication:    
p1 <- predict(object = m, newdata = preds, filename = 'preds.tif')
plot(p1)

# predict for all the methods but take the mean over all replications for each replication method:
p2 <- predict(object = m, newdata = preds, filename = 'preds.img', mean = TRUE)
plot(p2)

# for parallel processing, check number of cores in your machine using detectCores() function in parallel package.
# use fewer cores than the total available in your machine.
p3 <- predict(object = m, newdata = preds, filename = 'preds_parallel.tif', parallelSetting = list(ncore = 2))

}
}

\keyword{spatial}
\keyword{data}
\keyword{model}
