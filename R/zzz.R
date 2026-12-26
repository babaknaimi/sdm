# Date (last update):  Dec. 2026
# Version 1.1
# Licence GPL v3
#---------

# Namespace-only calls and workers use the same registration state.
.onLoad <- function(libname,pkgname) {
  .sdmOptions$addOption('sdmLoaded',FALSE)
  if (.is.installed('dismo')) {
    jar <- system.file('java/maxent.jar',package='dismo')
    .sdmOptions$addOption('maxJar',file.exists(jar))
  }
  invisible(NULL)
}

.onAttach <- function(libname,pkgname) {
  pkg.info <- utils::packageDescription('sdm',lib.loc=libname)
  packageStartupMessage(paste("sdm ",pkg.info[["Version"]]," (",pkg.info[["Date"]],")",sep=""))
  invisible(NULL)
}
