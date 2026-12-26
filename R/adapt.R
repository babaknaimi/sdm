# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.4
# Licence GPL v3
#--------



if (!isGeneric("sdmAdapt")) {
  setGeneric("sdmAdapt", function(x,data=NULL)
    standardGeneric("sdmAdapt"))
}


# Keep the original groups, record IDs, metadata and response types.
# Old formulas stored variable names instead of a .variables object.
setMethod('sdmAdapt', signature(x='sdmdata'),
          function(x,data=NULL) {
            x <- .readSpecies(x)
            if (!isTRUE(validObject(x@sdmFormula,test=TRUE,complete=TRUE))) {
              train <- .getDataFrame(x,grp='train')
              x@sdmFormula <- .exFormula(x@sdmFormula@formula,droplevels(train[,-1,drop=FALSE]))
            }
            validObject(x,complete=TRUE)
            x
          }
)

# Preserve both the order and names of the columns used by historical fits.
# A polynomial column used to be called x.poly1 instead of x_poly1.
.legacyGenerator <- function(fun,old,cols) {
  force(fun)
  force(old)
  force(cols)
  function(x) {
    y <- fun(x)[,cols,drop=FALSE]
    names(y) <- old
    y
  }
}
#---------
.adaptFrame <- function(ff,old,train) {
  if (!isS4(old) || !.hasSlot(old,'feature.types')) return(ff)
  terms <- old@feature.types
  if (!length(terms)) return(ff)
  from <- to <- character()
  for (term in terms) {
    if (term@type=='linear') nm <- term@var
    else if (term@type=='poly' && isTRUE(term@params$raw)) {
      nm <- paste0(term@var,'_poly',seq_len(term@params$degree))
    } else stop('Cannot reconstruct the saved ',term@type,' features. Use the original sdm version or refit.')
    from <- c(from,nm)
    to <- c(to,term@feature.name)
  }
  cols <- names(ff@featureGenerator(train))
  if (length(from)!=length(to) || anyDuplicated(from) || anyDuplicated(to) || !setequal(cols,from))
    stop('The reconstructed features do not match the saved columns. Check the original training data.')
  if (!identical(cols,to) || !identical(from,to))
    ff@featureGenerator <- .legacyGenerator(ff@featureGenerator,to,from)
  ff
}
#---------
# Prior versions used featuresFrame, parallelSettings or a single ncore.
# Do not rerun method selection or infer a new distribution from the response.
.adaptSetting <- function(s,d=NULL) {
  if (isTRUE(validObject(s,test=TRUE,complete=TRUE))) return(s)
  if (!.hasSlot(s,'featureFrame') || !isTRUE(validObject(s@sdmFormula,test=TRUE,complete=TRUE))) {
    if (!is(d,'sdmdata')) stop('Supply the original sdmdata as data to adapt this saved setting.')
    train <- droplevels(as.data.frame(d,grp='train')[,-1,drop=FALSE])
    s@sdmFormula <- .exFormula(s@sdmFormula@formula,train,species=names(d@species))
    ff <- .getFeatureFrame(s@sdmFormula,data=train)
    s@featureFrame <- .adaptFrame(ff,attr(s,'featuresFrame',exact=TRUE),train)
    attr(s,'featuresFrame') <- NULL
  }
  if (!.hasSlot(s,'modelSettings')) s@modelSettings <- NULL
  if (!.hasSlot(s,'seed')) s@seed <- NULL
  if (!.hasSlot(s,'parallelSetting')) {
    p <- attr(s,'parallelSettings',exact=TRUE)
    a <- new('.parallelSetting',ncore=1)
    if (isS4(p)) {
      for (n in intersect(names(attributes(p)),slotNames(a))) slot(a,n) <- slot(p,n)
    } else if (is.list(p)) {
      for (n in intersect(names(p),slotNames(a))) slot(a,n) <- p[[n]]
    }
    if (is.null(p) && .hasSlot(s,'ncore')) a@ncore <- slot(s,'ncore')
    if (!length(a@method)) a@method <- 'parallel'
    if (!length(a@strategy)) a@strategy <- 'auto'
    if (!length(a@fork)) a@fork <- FALSE
    s@parallelSetting <- a
    attr(s,'parallelSettings') <- NULL
    attr(s,'ncore') <- NULL
  }
  validObject(s,complete=TRUE)
  s
}

setMethod('sdmAdapt', signature(x='.sdmCorSetting'),
          function(x,data=NULL) {
            if (!is.null(data)) {
              if (!is(data,'sdmdata')) stop('data should be an sdmdata object')
              data <- sdmAdapt(data)
            }
            .adaptSetting(x,data)
          }
)

setMethod('sdmAdapt', signature(x='sdmModels'),
          function(x,data=NULL) {
            x@data <- sdmAdapt(x@data)
            x@setting <- .adaptSetting(x@setting,x@data)
            # Retain saved evaluations, including the independent test set.
            for (sp in names(x@models)) {
              for (m in names(x@models[[sp]])) {
                for (id in names(x@models[[sp]][[m]])) {
                  ev <- x@models[[sp]][[m]][[id]]@evaluation
                  for (wt in names(ev)) {
                    e <- ev[[wt]]
                    if (!is.null(e) && (!is(e,'sdmEvaluate') || !isTRUE(validObject(e,test=TRUE)))) {
                      x@models[[sp]][[m]][[id]]@evaluation[[wt]] <-
                        evaluates(e@observed,e@predicted,distribution=x@setting@distribution[[sp]])
                    }
                  }
                }
              }
            }
            x
          }
)
