# Fit the same species models in serial and on several workers.
# Date (last update): Dec. 2026
# Version 1.0
#
# Start in a fresh R session. Sourcing this file defines the example.
# library(sdm)
# source(system.file("examples", "distributed.R", package="sdm", mustWork=TRUE))
# result <- sdmWorkerExample()      # two local workers
# plot(result$map[[1]])
#
# Optional remote run on allocated machines with matching R libraries.
# Replace the example names with reachable host names. Each entry starts
# one R process. Workers need to connect back to the controller.
# hosts <- c("nodeA", "nodeA", "nodeB")
# cl <- parallel::makePSOCKcluster(hosts, master="controller")
# result <- tryCatch(sdmWorkerExample(cl), finally=parallel::stopCluster(cl))

sdmWorkerExample <- function(cl=NULL) {
  # 1. Reuse an existing cluster or start two local R processes.
  if (is.null(cl)) {
    cl <- parallel::makePSOCKcluster(2L)
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterCall(cl, .libPaths, .libPaths())
  }
  if (!inherits(cl, "cluster") || length(cl)<2L)
    stop("Supply at least two workers for this example.")
  if (length(cl)>6L) message("Only six independent fits are available here.")
  workers <- do.call(rbind, parallel::clusterEvalQ(cl, {
    data.frame(host=Sys.info()[["nodename"]], pid=Sys.getpid(),
               R=as.character(getRversion()), stringsAsFactors=FALSE)
  }))
  print(workers, row.names=FALSE)

  # 2. Simulate bird records along temperature and rainfall gradients.
  set.seed(732)
  sites <- data.frame(temp=runif(216, 5, 25), rain=runif(216, 400, 1400))
  prob <- plogis(-0.4 + 0.12*(sites$temp-15) + 0.002*(sites$rain-900))
  sites$bird <- rbinom(nrow(sites), 1, prob)
  train <- sites[1:180, ]
  test <- sites[181:216, ]
  d <- sdmData(bird~temp+rain, train=train, test=test)

  # 3. Use identical bootstrap draws. Free workers pick up the next fit.
  fit <- function(settings=NULL) {
    sdm(bird~temp+rain, d, "glm", replication="boot", n=6, seed=82,
        var.importance=FALSE, parallelSetting=settings)
  }
  serial <- fit()
  model <- fit(list(cluster=cl, strategy="simple", schedule="dynamic",
                    strict=TRUE, report=TRUE))
  info <- getModelInfo(model)
  stopifnot(nrow(info)==6, all(info$success), identical(info, getModelInfo(serial)))
  for (i in info$modelID) {
    a <- getReplication(serial, id=i, index=TRUE, test=FALSE)
    b <- getReplication(model, id=i, index=TRUE, test=FALSE)
    stopifnot(length(a)==180, identical(a, b))
  }

  # 4. Split models across workers and compare at 36 new sites.
  newSites <- test[c("temp", "rain")]
  expected <- predict(serial, newSites)
  predicted <- predict(model, newSites,
                       parallelSetting=list(cluster=cl, strategy="model", strict=TRUE))
  stopifnot(ncol(predicted)==6, identical(names(predicted), names(expected)))
  siteError <- max(abs(as.matrix(predicted)-as.matrix(expected)))
  stopifnot(siteError<1e-8)

  # 5. Split complete cells across workers. The controller handles the raster.
  r <- terra::rast(nrows=24, ncols=30, nlyrs=2, names=c("temp","rain"))
  grid <- expand.grid(temp=seq(5, 25, length.out=30), rain=seq(1400, 400, length.out=24))
  grid$temp[1:30] <- NA
  grid$rain[seq(40, 720, by=17)] <- NA
  terra::values(r) <- as.matrix(grid)
  map <- predict(model, r, batchSize=120, report=TRUE,
                 parallelSetting=list(cluster=cl, strategy="data", strict=TRUE))

  # 6. Check positions and values for every model against one serial table.
  keep <- complete.cases(grid)
  expected <- predict(serial, grid[keep, ])
  values <- terra::values(map)
  stopifnot(terra::compareGeom(map, r), ncol(values)==6,
            identical(names(map), names(expected)),
            all(is.na(values[!keep, ])), all(is.finite(values[keep, ])))
  mapError <- max(abs(values[keep, ]-as.matrix(expected)))
  stopifnot(mapError<1e-8)
  cat("PASS for six fits, 36 new sites,", sum(keep), "complete and",
      sum(!keep), "masked cells.\n")
  cat("Maximum absolute errors for sites and map", siteError, mapError, "\n")
  invisible(list(model=model, map=map, workers=workers,
                 errors=c(sites=siteError, map=mapError)))
}
