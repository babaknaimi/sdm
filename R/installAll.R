# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 2.4
# Licence GPL v3
#--------

.eval <- function(x,env) {
  eval(parse(text=x),envir=env)
}
#------
.is.installed <- function(n) {
  names(n) <- n
  sapply(n, function(x) length(unlist(lapply(.libPaths(), function(lib) find.package(x, lib, quiet=TRUE, verbose=FALSE)))) > 0)
}
#---------

.require <- function(x) {
  requireNamespace(x,quietly=TRUE)
}
#----------
.loadLib <- function(pkgs) {
  # Load only the requested namespaces, without changing the search path.
  .old <- options(warn=-1)
  on.exit(options(.old),add=TRUE)
  vapply(pkgs,function(x) all(vapply(x,.require,logical(1))),logical(1))
}
#---------

.getPackageList <- function() {
  methodInfo <- NULL
  pkgs <- c()
  lst <- list.files(system.file("methods/sdm", package="sdm"),pattern='R$',full.names = TRUE)
  for (l in lst) {
    source(l,local=TRUE)
    p <- methodInfo$packages
    p <- p[!p == '.tmp']
    pkgs <- c(pkgs,p)
  }
  p <- c('shiny','raster','leaflet','usdm','mmap','ggplot2','gridExtra','bslib','GGally','corrplot')
  unique(c(pkgs,p))
}
#------------- 
# List of the packages that should be installed from GitHUB:
.getPackageGitHubList <- function() {
  c('babaknaimi/mraster')
}
#--------------

if (!isGeneric("installAll")) {
  setGeneric("installAll", function(pkgs,update,...)
    standardGeneric("installAll"))
}


setMethod('installAll', signature(pkgs='ANY'),
          function(pkgs,update=FALSE,...) {
            if (missing(update)) update <- FALSE
            if (missing(pkgs)) pkgs <- c(.getPackageList(),.getPackageGitHubList())
            .installSdmPackages(pkgs,update,...)
          }
)
#----------

.installTargets <- function(pkgs,update,lib) {
  if (!is.logical(update) || length(update) != 1L || is.na(update)) stop('update must be TRUE or FALSE')
  if (is.null(pkgs) || identical(pkgs,character(0))) return(character(0))
  if (!is.character(pkgs) || anyNA(pkgs)) stop('pkgs must contain package names')
  pkgs <- trimws(pkgs)
  if (any(!grepl('^([A-Za-z0-9_.-]+/)?[A-Za-z][A-Za-z0-9.]*$',pkgs)))
    stop('use package names or GitHub references of the form owner/repository')

  gh <- .getPackageGitHubList()
  i <- match(pkgs,basename(gh))
  pkgs[!is.na(i)] <- gh[i[!is.na(i)]]
  pkgs <- unique(pkgs)
  n <- basename(pkgs)
  if (anyDuplicated(n)) stop('more than one source requested for the same package')

  # Base packages are distributed with R. Check the selected libraries only.
  base <- rownames(utils::installed.packages(lib.loc=.Library,priority='base'))
  keep <- !n %in% base
  if (!update) {
    installed <- vapply(n,function(x) length(find.package(x,lib.loc=lib,quiet=TRUE)) > 0,logical(1))
    keep <- keep & !installed
  }
  pkgs[keep]
}
#----------

.installSdmPackages <- function(pkgs,update,lib=.libPaths(),repos=NULL,...) {
  if (!is.character(lib) || !length(lib) || anyNA(lib) || any(!nzchar(lib)))
    stop('lib must contain library paths')
  pkgs <- .installTargets(pkgs,update,lib)
  if (!length(pkgs)) {
    message('No packages to install.')
    return(invisible(NULL))
  }
  if (!requireNamespace('pak',quietly=TRUE))
    stop('installAll requires pak. Please run install.packages("pak") first.')
  if (!is.null(repos)) {
    old <- options(repos=repos)
    on.exit(options(old),add=TRUE)
  }

  # Resolve the selected packages together. Never remove an installed version first.
  result <- pak::pkg_install(pkg=pkgs,lib=lib,...)
  # Register newly available methods on next use, without attaching them here.
  .sdmOptions$addOption('sdmLoaded',FALSE)
  invisible(result)
}
