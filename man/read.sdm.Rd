\name{read.sdm}
\alias{read.sdm}
\alias{read.sdm,character-method}
\alias{write.sdm}
\alias{write.sdm,sdmModels,character-method}
\alias{write.sdm,sdmdata,character-method}
\alias{write.sdm,.sdmCorSetting,character-method}


\title{read/write sdm* object from/to a file}

\description{
Read an sdm object from a file, or write it to a file.
}

\usage{
read.sdm(filename,...)

write.sdm(x, filename, overwrite=FALSE,...)


}

\arguments{
  \item{filename}{ filename (character)}
  \item{x}{a sdm object (e.g., sdmModels, sdmdata or sdmSetting)}
  \item{overwrite}{logical. If \code{TRUE}, "filename" will be overwritten if it exists (default is \code{FALSE}) }
  \item{...}{additional arguments}
  }
\details{
 \code{read.sdm} function reads any files that have been written by \code{write.sdm}.  These functions use \code{\link[base]{saveRDS}} and \code{\link[base]{readRDS}} to write and read the sdm objects. Additional arguments \code{...} passed to these functions. An \code{sdmModels} object is saved to a file with an extension of ".sdm". The file extensions for \code{sdmdata} and \code{sdmSetting} object are ".sdd", and ".sds", respectively. If the required extension is absent, \code{write.sdm} appends it. Supply the complete filename to \code{read.sdm}.

A formula created inside a function can keep the entire local workspace.
With \code{write.sdm(x, filename, compact=TRUE)}, simple additive formulas
such as \code{y ~ a + b} or \code{y ~ .} in the saved data and settings
refer to the stats namespace. Use this option when all variables come
from the data. The default is \code{FALSE}. The original object, engine
calls, callbacks and formulas with transformations keep their environments.
These may still retain large objects.

\code{read.sdm} supplies a missing numerical response slot in older species
records. For other changes to older objects, use \code{\link{sdmAdapt}} on the returned object before
analysis. An older stand-alone setting may require the original training data.

Older binary \code{ranger} models may have stored evaluations and variable importance for class 0 if class 1 was first in the engine's probability matrix. New predictions use class 1. Opening an affected or unverified older fit issues a warning. A disk index is checked without loading every fit. Saved scores and existing rasters remain unchanged. Verify the class order for each replicate. Recompute affected evaluations, weights, thresholds, importance and maps before reuse.

For a model collection fitted to disk, keep the index \code{models.sdm} and
its model files in the same directory. To move it, move the whole directory
and open the index with \code{read.sdm}. To make a self-contained copy, use
\code{write.sdm} on the collection with a new filename. This loads the fitted
objects into memory before writing a single file.
}


\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi

\email{naimi@r-gis.net}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}


\examples{
file <- system.file("external/data.sdd", package="sdm")
d <- sdmAdapt(read.sdm(file))
path <- tempfile(fileext=".sdd")
write.sdm(d, path)
stopifnot(identical(d@groups, read.sdm(path)@groups))
unlink(path)
}

\keyword{ write}
\keyword{sdm}
