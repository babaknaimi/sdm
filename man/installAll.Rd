\name{installAll}
\alias{installAll}
\alias{installAll,ANY-method}
\title{Install optional packages for sdm}
\description{
Install the packages used by modelling methods and other sdm functions.
The selected packages are submitted together to \code{pak::pkg_install}.
}
\usage{
installAll(pkgs, update, ...)
}
\arguments{
  \item{pkgs}{A character vector of package names or GitHub references of the
  form \code{owner/repository}. If omitted, use the packages listed by sdm.
  The name \code{mraster} selects \code{babaknaimi/mraster}. An empty vector
  requests no packages.}
  \item{update}{Logical, default \code{FALSE}. Include already installed
  packages in the request when \code{TRUE}. Packages supplied with base R
  are excluded.}
  \item{...}{Optional \code{lib} (defaults to \code{.libPaths()}) and
  \code{repos}, and arguments accepted by \code{pak::pkg_install},
  including \code{ask}, \code{dependencies} and \code{upgrade}.}
}
\details{
Install \pkg{pak} first if needed. The first path in \code{lib} is the target
library. Other paths are searched for existing installations.
A supplied \code{repos} option applies only to this call.

The default list collects packages from the method descriptions and optional
utilities, including \pkg{leaflet}, \pkg{ggplot2} and \pkg{gridExtra}.
Use \code{installAll("leaflet")} to request interactive maps alone.
Static maps and the default diagnostic plots use base graphics.

With \code{update=TRUE}, pak checks the selected packages for updates.
By default dependencies are updated only as needed. Set \code{upgrade=TRUE}
to request updates to their dependencies as well. A current installation
may be kept. Installation errors are reported by pak. The function does
not detach packages or remove installed copies before calling pak.
Restart R before using a new version of an already loaded package.
}
\value{
Invisibly, the installation result from pak, or \code{NULL} if there
are no packages to submit.
}
\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, DOI: 10.1111/ecog.01881
}
\author{Babak Naimi \email{naimi.b@gmail.com}}
\seealso{\code{\link[pak]{pkg_install}}}
\examples{
\dontrun{
installAll()
installAll(c("mgcv", "glmnet"))
installAll("glmnet", update=TRUE, ask=TRUE)
}
}
\keyword{utilities}
