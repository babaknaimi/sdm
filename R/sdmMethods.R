# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 2.12
# Licence GPL v3


if (!isGeneric("add")) {
  setGeneric("add", function(x,w,echo,...)
    standardGeneric("add"))
}


# Both a method description and a renamed copy returned by getmethod can be used.
.registerMethod <- function(x,w='sdm',echo=TRUE,...) {
  if (missing(w)) w <- 'sdm'
  if (length(w)!=1L || !w %in% c('sdm','sdmMethod','model','sdmCorrelativeMethod'))
    stop('Use w="sdm" to register a modelling method.')
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  if (missing(echo) || !is.logical(echo) || length(echo)!=1L || is.na(echo)) echo <- TRUE
  copy <- is(x,'sdmCorrelativeMethod')
  if (!copy) {
    # Capture user callbacks before dispatching to a new session. Declared
    # package exports take precedence over names in the global environment.
    for (field in c('fitFunction','predictFunction')) {
      f <- x[[field]]
      if (!is.character(f) || length(f)!=1L || is.na(f) || !nzchar(f) ||
          f=='predict' || grepl('::',f,fixed=TRUE)) next
      local <- get0(f,envir=.GlobalEnv,inherits=FALSE,mode='function')
      if (!is.null(local)) {
        exported <- vapply(setdiff(x$packages,'.temp'),function(pkg)
          requireNamespace(pkg,quietly=TRUE) && f %in% getNamespaceExports(pkg),logical(1))
        if (!any(exported)) x[[field]] <- local
      }
    }
    x <- do.call(.create.sdmCorrelativeMethod,x)
  }
  if (length(x@name)!=1L || anyNA(c(x@name,x@aliases)) || any(!nzchar(trimws(c(x@name,x@aliases)))))
    stop('Specify one method name and non-empty aliases.')
  used <- tolower(unlist(.sdmMethods$getMethodNames(alt=TRUE),use.names=FALSE))
  if (tolower(x@name) %in% used) stop('The method name or alias is already in use.')
  if (copy) {
    # The original method retains its aliases. Rebuild the data argument names
    # because the user may have changed fitParams or predictParams in the copy.
    x@aliases <- x@aliases[!tolower(x@aliases) %in% used]
    x@dataArgument.names <- NULL
    x@modelTypes <- .modelTypes(x@modelTypes)
  } else if (any(tolower(x@aliases) %in% used)) stop('A method alias is already in use.')
  .sdmMethods$addMethod(x,echo)
}

setMethod('add', signature(x='list',w='character'), .registerMethod)
setMethod('add', signature(x='list',w='missing'), .registerMethod)
setMethod('add', signature(x='sdmCorrelativeMethod',w='character'), .registerMethod)
setMethod('add', signature(x='sdmCorrelativeMethod',w='missing'), .registerMethod)

# A parameter function needs the current species and rows. These become
# available only when the model, evaluation set or prediction block is used.
.methodParams <- function(fun,params,data,predict=FALSE) {
  custom <- vapply(params,is.function,logical(1))
  if (!all(custom | vapply(params,is.character,logical(1))))
    stop('Each method parameter should be a data name or a function.')
  if (any(custom)) {
    if (length(data)!=1L) stop('Specify one data argument for the method.')
    fun <- .withParams(fun,params[custom],data,predict)
    # Reuse the species-specific metadata generated for ordinary parameters.
    params[custom] <- 'sdmVariables'
  }
  list(fun=fun,params=params)
}
#---------
.withParams <- function(fun,helpers,data,predict) {
  force(fun)
  force(helpers)
  force(data)
  force(predict)
  keys <- c('sdmVariables','sdmDataFrame','sdmX','standard.formula',
            if (predict) 'model' else 'sdmY')
  inputs <- lapply(helpers,function(f) {
    args <- as.list(formals(f))
    out <- character()
    for (n in setdiff(names(args),'...')) {
      if (n %in% keys) out[n] <- n
      else if (is.character(args[[n]]) && length(args[[n]])==1L && args[[n]] %in% keys)
        out[n] <- args[[n]]
      else if (identical(args[[n]],quote(expr=)))
        stop('Unknown input to a method parameter function: ',n)
    }
    out
  })
  function(args) {
    d <- args[[data]]
    for (n in names(helpers)) {
      v <- args[[n]]
      sp <- v@response
      x <- setdiff(names(d),sp)
      a <- lapply(inputs[[n]],function(key) {
        switch(key,sdmVariables=v,sdmDataFrame=if (predict) d[,x,drop=FALSE] else d,
               sdmX=d[,x,drop=FALSE],sdmY=d[[sp]],model=args[[1]],
               standard.formula=.getFormula(c(sp,x),env=asNamespace('stats')))
      })
      args[n] <- list(do.call(helpers[[n]],a))
    }
    fun(args)
  }
}
#---------
if (!isGeneric("getmethod")) {
  setGeneric("getmethod", function(x,w,...)
    standardGeneric("getmethod"))
}


setMethod('getmethod', signature(x='character'), 
          function(x,w,...) {
            #dot <- list(...)
            if (missing(w)) w <- 'sdm'
            if (w == 'sdm') {
              if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
              x <- .methodFix(x)
              if (!is.na(x)) .sdmMethods$Methods[[x]]
              else stop('the specified method does not exist!')
            }
            #n <- getmethodNames('sdm',FALSE)
          }
)

if (!isGeneric("getmethodNames")) {
  setGeneric("getmethodNames", function(w,...)
    standardGeneric("getmethodNames"))
}


setMethod('getmethodNames', signature(w='ANY'), 
          function(w,alt,distribution=NULL,...) {
            if (missing(w)) w <- 'sdm'
            if (missing(alt)) alt <- TRUE
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            if (w == 'sdm') {
              m <- .sdmMethods$getMethodNames(alt=alt)
              if (!is.null(distribution)) {
                if (length(distribution) != 1L) stop('specify one distribution')
                d <- .distributionNames(distribution)
                n <- if (is.list(m)) names(m) else m
                m <- m[n %in% .methodsForDistribution(n,d)]
              }
              
              if (is.list(m)) data.frame(Methods=names(m),Aliases=sapply(m,function (x) paste(x,collapse = ', ')))
              else m
            }
          }
)



.addMethods <- function() {
  methodInfo <- NULL
  #n <- getmethodNames('sdm',alt=FALSE)
  n <- .sdmMethods$getMethodNames(alt=FALSE)
  lst <- list.files(system.file("methods/sdm", package="sdm"),pattern='R$',full.names = TRUE)
  unavailable <- character()
  builtins <- character()
  for (l in lst) {
    source(l,local=TRUE)
    builtins <- c(builtins,methodInfo$name[1])
    pkg <- methodInfo$packages
    pkg <- pkg[!pkg == '.tmp']
    if (!all(.is.installed(pkg))) unavailable <- c(unavailable,methodInfo$name)
    else if (!methodInfo$name[1] %in% n) {
      try(.sdmMethods$addMethod(do.call(.create.sdmCorrelativeMethod,methodInfo),echo=FALSE),silent=TRUE)
    }
  }
  .sdmOptions$addOption('unavailableMethods',unique(tolower(unavailable)))
  .sdmOptions$addOption('builtinMethods',unique(builtins))
  .sdmOptions$addOption('sdmLoaded',TRUE)
}



# Keep the registered function with its wrapper, including on workers.
.methodFunction <- function(fun) {
  force(fun)
  function(params) do.call(fun,params)
}
# Keep registration independent of the installed methods' search order.
# A named package function is resolved only when its method is used.
.namedMethodFunction <- function(name,packages) {
  force(name)
  force(packages)
  fun <- NULL
  function(params) {
    if (is.null(fun)) {
      if (grepl('::',name,fixed=TRUE)) {
        pair <- strsplit(name,':::?',perl=TRUE)[[1]]
        if (grepl(':::',name,fixed=TRUE))
          fun <<- get(pair[2],envir=asNamespace(pair[1]),inherits=FALSE,mode='function')
        else fun <<- getExportedValue(pair[1],pair[2])
      } else {
        for (pkg in packages) {
          if (name %in% getNamespaceExports(pkg)) {
            fun <<- getExportedValue(pkg,name)
            break
          }
        }
        if (is.null(fun) && !length(packages))
          fun <<- get0(name,mode='function',envir=parent.env(asNamespace('sdm')),inherits=FALSE)
        if (!is.function(fun)) stop('Cannot find method function ',name,
          '. Supply the function itself or a package-qualified name.')
      }
    }
    # Some methods have unevaluated defaults, e.g. polyreg in mda.
    do.call(fun,params,envir=if (is.primitive(fun)) baseenv() else environment(fun))
  }
}
#---------
.methodCallback <- function(m,fun,stage) {
  pkgs <- setdiff(m@packages,'.temp')
  if (is.character(fun) && length(fun)==1L && !is.na(fun) && nzchar(fun)) {
    if (fun=='predict') f <- .methodFunction(predict)
    else if (!grepl('::',fun,fixed=TRUE) && exists(fun,envir=asNamespace('sdm'),inherits=FALSE,mode='function'))
      f <- .methodFunction(get(fun,envir=asNamespace('sdm'),inherits=FALSE))
    else f <- .namedMethodFunction(fun,pkgs)
  } else if (!is.function(fun)) stop(stage,'Function cannot be identified!')
  if (is.function(fun)) {
    if (is.null(m@.temp.env)) m@.temp.env <- new.env(parent=emptyenv())
    assign(paste0(m@name,'_',stage),fun,envir=m@.temp.env)
    m@packages <- unique(c(m@packages,'.temp'))
    f <- .methodFunction(fun)
  }
  if (stage=='fit') m@fitFunction <- f
  else m@predictFunction <- f
  m
}
#---------
.modelTypes <- function(modelTypes) {
  if (is.null(modelTypes)) return(NULL)
  types <- list(po=c('po','presenceonly','presence-only','presence'),
                pa=c('pa','presenceabsence','presence-absence','binomial'),
                pb=c('pb','presenceb','presence-background','presence-pseudo','presence-pseudoabsence','ppa','psa'),
                ab=c('ab','abundance','poisson'),
                gaussian=c('gaussian','normal','numeric','numerical','continuous'),
                n=c('n','nominal','multinominal','multinomial'))
  modelTypes <- tolower(modelTypes)
  for (i in seq_along(modelTypes)) {
    w <- vapply(types,function(x) modelTypes[i] %in% x,logical(1))
    if (any(w)) modelTypes[i] <- names(types)[w]
    else {
      warning(paste('modelType',modelTypes[i],'is unknown, it is ignored!'))
      modelTypes[i] <- NA
    }
  }
  modelTypes
}
#--------
.methodsForDistribution <- function(methods,distribution) {
  types <- switch(distribution,binomial=c('pa','pb','po'),poisson='ab',gaussian='gaussian',multinomial='n')
  ok <- vapply(methods,function(m) {
    t <- .sdmMethods$Methods[[m]]@modelTypes
    if (is.null(t)) return(distribution == 'binomial')
    any(t %in% types)
  },logical(1))
  methods[ok]
}
#--------
.create.sdmCorrelativeMethod <- function(name,packages=NULL,modelTypes=NULL,fitParams,fitSettings=NULL,settingRules=NULL,fitFunction,predictParams=NULL,predictSettings=NULL,predictFunction=NULL,tuneParams=NULL,metadata=NULL,...) {
  m <- new('sdmCorrelativeMethod',name=name[1])
  if (length(name) > 1) m@aliases <- name[2:length(name)]
  
  if (is.character(packages)) m@packages <- packages

  if (!is.null(modelTypes)) m@modelTypes <- .modelTypes(modelTypes)

  #-------
  if (is.list(fitParams)) {
    n <- names(fitParams)
    if (is.null(n)) stop('fitParams is not appropriately defined; example: list(formula="standard.formula",data="sdmDataFrame")')
    m@fitParams <- fitParams
  } else stop('fitParams should be a list')
  #------
  if (!is.null(fitSettings)) {
    if (!is.list(fitSettings)) stop('fitSettings should be a list!')
    n <- names(fitSettings)
    if (is.null(n)) stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
    if ('' %in% n) {
      w <- which(n == '')
      for (ww in w) {
        if (is.character(n[ww])) names(fitSettings)[ww] <- n[w]
        else stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
      }
    }
    m@fitSettings <- fitSettings
  }
  #------
  if (!is.null(settingRules)) {
    if (!is.function(settingRules)) stop('settingRules should be a function!')
    m@settingRules <- settingRules
  }
  #-----
  
  m <- .methodCallback(m,fitFunction,'fit')
  #---------
  if (!is.null(predictFunction)) {
    m <- .methodCallback(m,predictFunction,'predict')
    #---------
    if (!is.null(predictParams)) {
      if (is.list(predictParams)) {
        n <- names(predictParams)
        if (is.null(n)) stop('predictParams is not appropriately defined; example: list(newdata="sdmDataFrame")')
        m@predictParams <- predictParams
      } else stop('predictParams should be a list')
    }
    if (!is.null(predictSettings)) {
      if (is.list(predictSettings)) m@predictSettings <- predictSettings
      else stop('predictSettings should be a list!')
    }
  }
  #-------- 
  if (!is.null(tuneParams)) {
    if (!is.list(tuneParams)) stop('tuneParams should be a list; example: list(ntrees=seq(500,3000,by=200))')
    n <- names(tuneParams)
    if (is.null(n)) stop('tuneParams is not appropriately defined; example: list(ntrees=seq(500,3000,by=200))')
    m@tuneParams <- tuneParams
  } 
  #------------  
  if (inherits(metadata,'.Metadata')) m@metadata <- metadata
  else m@metadata <- .newMetadata(...)
  
  m
}
#--------

.update.sdmCorrelativeMethod <- function(m,...) {
  name=NULL;packages=NULL;modelTypes=NULL;fitParams=NULL;fitSettings=NULL;settingRules=NULL;fitFunction=NULL;predictParams=NULL;predictSettings=NULL;predictFunction=NULL;tuneParams=NULL;metadata=NULL
  
  dot <- list(...)
  n <- tolower(names(dot))
  for (i in seq_along(n)) {
    if (any(!is.na(pmatch(c("nam"),n[i])))) name <- dot[[i]]
    else if (any(!is.na(pmatch(c("pac"),n[i])))) packages <- dot[[i]]
    else if (any(!is.na(pmatch(c("mod"),n[i])))) modelTypes <- dot[[i]]
    else if (any(!is.na(pmatch(c("fits"),n[i])))) fitSettings <- dot[[i]]
    else if (any(!is.na(pmatch(c("fitp"),n[i])))) fitParams <- dot[[i]]
    else if (any(!is.na(pmatch(c("set"),n[i])))) settingRules <- dot[[i]]
    else if (any(!is.na(pmatch(c("fitf"),n[i])))) fitFunction <- dot[[i]]
    else if (any(!is.na(pmatch(c("predicts"),n[i])))) predictSettings <- dot[[i]]
    else if (any(!is.na(pmatch(c("predictp"),n[i])))) predictParams <- dot[[i]]
    else if (any(!is.na(pmatch(c("predictf"),n[i])))) predictFunction <- dot[[i]]
    else if (any(!is.na(pmatch(c("tun"),n[i])))) tuneParams <- dot[[i]]
    else if (any(!is.na(pmatch(c("met"),n[i])))) metadata <- dot[[i]]
  }
  #--------
  if (length(name) > 1) m@aliases <- name[2:length(name)]
  
  if (is.character(packages)) m@packages <- packages

  if (!is.null(modelTypes)) m@modelTypes <- .modelTypes(modelTypes)

  #-------
  if (is.list(fitParams)) {
    n <- names(fitParams)
    if (is.null(n)) stop('fitParams is not appropriately defined; example: list(formula="standard.formula",data="sdmDataFrame")')
    m@fitParams <- fitParams
  } else stop('fitParams should be a list')
  #------
  if (!is.null(fitSettings)) {
    if (!is.list(fitSettings)) stop('fitSettings should be a list!')
    n <- names(fitSettings)
    if (is.null(n)) stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
    if ('' %in% n) {
      w <- which(n == '')
      for (ww in w) {
        if (is.character(n[ww])) names(fitSettings)[ww] <- n[w]
        else stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
      }
    }
    m@fitSettings <- fitSettings
  }
  #------
  if (!is.null(settingRules)) {
    if (!is.function(settingRules)) stop('settingRules should be a function!')
    m@settingRules <- settingRules
  }
  #-----
  
  m <- .methodCallback(m,fitFunction,'fit')
  #---------
  if (!is.null(predictFunction)) {
    m <- .methodCallback(m,predictFunction,'predict')
    #---------
    if (!is.null(predictParams)) {
      if (is.list(predictParams)) {
        n <- names(predictParams)
        if (is.null(n)) stop('predictParams is not appropriately defined; example: list(newdata="sdmDataFrame")')
        m@predictParams <- predictParams
      } else stop('predictParams should be a list')
    }
    if (!is.null(predictSettings)) {
      if (is.list(predictSettings)) m@predictSettings <- predictSettings
      else stop('predictSettings should be a list!')
    }
  }
  #-------- 
  if (!is.null(tuneParams)) {
    if (!is.list(tuneParams)) stop('tuneParams should be a list; example: list(ntrees=seq(500,3000,by=200))')
    n <- names(tuneParams)
    if (is.null(n)) stop('tuneParams is not appropriately defined; example: list(ntrees=seq(500,3000,by=200))')
    m@tuneParams <- tuneParams
  } 
  #------------  
  if (inherits(metadata,'.Metadata')) m@metadata <- metadata
  else m@metadata <- .newMetadata(...)
  
  m
}
#########
# .update.sdmCorrelativeMethod <- function(m,...) {
#   name=NULL;packages=NULL;modelTypes=NULL;fitParams=NULL;fitSettings=NULL;settingRules=NULL;fitFunction=NULL;predictParams=NULL;predictSettings=NULL;predictFunction=NULL;tuneParams=NULL;metadata=NULL
#   
#   dot <- list(...)
#   n <- tolower(names(dot))
#   for (i in seq_along(n)) {
#     if (any(!is.na(pmatch(c("nam"),n[i])))) name <- dot[[i]]
#     else if (any(!is.na(pmatch(c("pac"),n[i])))) packages <- dot[[i]]
#     else if (any(!is.na(pmatch(c("mod"),n[i])))) modelTypes <- dot[[i]]
#     else if (any(!is.na(pmatch(c("fits"),n[i])))) fitSettings <- dot[[i]]
#     else if (any(!is.na(pmatch(c("fitp"),n[i])))) fitParams <- dot[[i]]
#     else if (any(!is.na(pmatch(c("set"),n[i])))) settingRules <- dot[[i]]
#     else if (any(!is.na(pmatch(c("fitf"),n[i])))) fitFunction <- dot[[i]]
#     else if (any(!is.na(pmatch(c("predicts"),n[i])))) predictSettings <- dot[[i]]
#     else if (any(!is.na(pmatch(c("predictp"),n[i])))) predictParams <- dot[[i]]
#     else if (any(!is.na(pmatch(c("predictf"),n[i])))) predictFunction <- dot[[i]]
#     else if (any(!is.na(pmatch(c("tun"),n[i])))) tuneParams <- dot[[i]]
#     else if (any(!is.na(pmatch(c("met"),n[i])))) metadata <- dot[[i]]
#   }
#   #--------
#   if (!is.null(name)) {
#     if (length(name) > 1) m@aliases <- name[2:length(name)]
#   }
#   
#   if (!is.null(packages) && is.character(packages)) {
#     m@packages <- packages
#     w <- rep(FALSE,length(m@packages))
#     for (i in seq_along(m@packages)) w[i] <- require(m@packages[i],character.only=TRUE)
#     if (!all(w)) print(paste('warning: packages (',paste(m@packages[!w],collapse=', '),') need to be installed to get this method working!',sep=''))
#   }
#   
#   if (!is.null(modelTypes)) {
#     modelTypes <- tolower(modelTypes)
#     for (i in seq_along(modelTypes)) {
#       if (modelTypes[i] %in% c('po','presenceonly','presence-only','presence')) modelTypes[i] <- 'po'
#       else if (modelTypes[i] %in% c('pa','presenceabsence','presence-absence')) modelTypes[i] <- 'pa'
#       else if (modelTypes[i] %in% c('pb','presenceb','presence-background','presence-pseudo','presence-pseudoabsence','ppa','psa')) modelTypes[i] <- 'pb'
#       else if (modelTypes[i] %in% c('ab','abundance')) modelTypes[i] <- 'ab'
#       else if (modelTypes[i] %in% c('n','nominal','multinominal')) modelTypes[i] <- 'n'
#       else {
#         warning(paste('modelType',modelTypes[i],'is unknown, it is ignored!'))
#         modelTypes[i] <- NULL
#       }
#     }
#     m@modelTypes <- modelTypes
#   }
#   
#   #-------
#   if (!is.null(fitParams) && is.list(fitParams)) {
#     n <- names(fitParams)
#     if (is.null(n)) stop('fitParams is not appropriately defined; example: list(formula="standard.formula",data="sdmDataFrame")')
#     m@fitParams <- fitParams
#   }
#   #------
#   if (!is.null(fitSettings) && is.list(fitSettings)) {
#     n <- names(fitSettings)
#     if (is.null(n)) stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
#     if ('' %in% n) {
#       w <- which(n == '')
#       for (ww in w) {
#         if (is.character(n[ww])) names(fitSettings)[ww] <- n[w]
#         else stop('fitSettings is not appropriately defined; example: list(family=link(binomial),ntrees=1000)')
#       }
#     }
#     m@fitSettings <- fitSettings
#   }
#   #------
#   if (!is.null(settingRules)) {
#     if (!is.function(settingRules)) stop('settingRules should be a function!')
#     m@settingRules <- settingRules
#   }
#   #-----
#   if (!is.null(fitFunction) && exists(as.character(substitute(fitFunction)),mode='function')) {
#     if (class(substitute(fitFunction)) == 'name') {
#       fn <- as.character(substitute(fitFunction))
#       if (environmentName(environment(fitFunction)) == "R_GlobalEnv") {
#         # assign to the environment in the container of methods!
#         if (is.null(m@.temp.env)) m@.temp.env <- new.env()
#         assign(fn,fitFunction,envir = m@.temp.env) ####
#         m@packages <- unique(c(m@packages,'.temp'))
#         # when environment if attached, the conflict with the existing object in .GlobalEnv should be resolved!
#       } 
#       m@fitFunction <- eval(parse(text=paste("function(params) {do.call(",fn,",params)}")))
#       
#     } else if (class(substitute(fitFunction)) == 'call') {
#       
#       if (environmentName(environment(fitFunction)) == "R_GlobalEnv" || environmentName(environment(fitFunction)) == "sdm") {
#         if (is.null(m@.temp.env)) m@.temp.env <- new.env()
#         if (!paste(m@name,'.fit',sep='') %in% ls(envir=m@.temp.env)) fn <- paste(m@name,'.fit',sep='') ####
#         else stop('the user defined function in fitFunction cannot be registered because an object with a similar name exists in the container!')
#         
#         assign(fn,fitFunction,envir = m@.temp.env) ####
#         m@packages <- unique(c(m@packages,'.temp'))
#       } else {
#         if (as.character(substitute(fitFunction))[1] == "::") fn <- as.character(substitute(fitFunction))[3]
#         else stop('fitFunction cannot be identified!')
#       }
#       
#       m@fitFunction <- eval(parse(text=paste("function(params) {do.call(",fn,",params)}")))
#     } else stop('fitFunction cannot be identified!')
#     
#   } 
#   #---------
#   
#   if (!is.null(predictFunction)) {
#     if (exists(as.character(substitute(predictFunction)),mode='function')) {
#       
#       if (class(substitute(predictFunction)) == 'name') {
#         fn <- as.character(substitute(predictFunction))
#         if (environmentName(environment(predictFunction)) == "R_GlobalEnv" || environmentName(environment(predictFunction)) == "sdm") {
#           # assign to the environment in the container of methods!
#           if (is.null(m@.temp.env)) m@.temp.env <- new.env()
#           assign(fn,predictFunction,envir = m@.temp.env) ####
#           m@packages <- unique(c(m@packages,'.temp'))
#           # when environment if attached, the conflict with the existing object in .GlobalEnv should be resolved!
#         } 
#         m@predictFunction <- eval(parse(text=paste("function(params) {do.call(",fn,",params)}")))
#         
#       } else if (class(substitute(predictFunction)) == 'call') {
#         
#         if (environmentName(environment(predictFunction)) == "R_GlobalEnv") {
#           if (is.null(m@.temp.env)) m@.temp.env <- new.env()
#           if (!paste(m@name,'.predict',sep='') %in% ls(envir=m@.temp.env)) fn <-paste(m@name,'.predict',sep='') ####
#           else stop('the user defined function in predictFunction cannot be registered because an object with a similar name exists in the container!')
#           assign(fn,predictFunction,envir = m@.temp.env) ####
#           m@packages <- unique(c(m@packages,'.temp'))
#         } else {
#           if (as.character(substitute(predictFunction))[1] == "::") fn <- as.character(substitute(predictFunction))[3]
#           else stop('predictFunction cannot be identified!')
#         } 
#         
#         m@predictFunction <- eval(parse(text=paste("function(params) {do.call(",fn,",params)}")))
#       } else stop('predictFunction cannot be identified!')
#       
#     } else stop(paste("Function",as.character(substitute(predictFunction)),"is not found!"))
#     
#     if (!is.null(predictParams)) {
#       if (is.list(predictParams)) {
#         n <- names(predictParams)
#         if (is.null(n)) stop('predictParams is not appropriately defined; example: list(newdata="sdmDataFrame")')
#         m@predictParams <- predictParams
#       } else stop('predictParams should be a list')
#     }
#     
#     if (!is.null(predictSettings)) {
#       if (is.list(predictSettings)) m@predictSettings <- predictSettings
#       else stop('predictSettings should be a list!')
#     }
#   }
#   #-------- 
#   if (!is.null(tuneParams)) {
#     if (!is.list(tuneParams)) stop('tuneParams should be a list; example: list(ntrees=seq(500,3000,by=200))')
#     n <- names(tuneParams)
#     if (is.null(n)) stop('tuneParams is not appropriately defined; example: list(ntrees=seq(500,3000,by=200))')
#     m@tuneParams <- tuneParams
#   } 
#   #------------  
#   if (inherits(metadata,'.Metadata')) m@metadata <- metadata
#   else  me <- .newMetadata(...)
#   if(!is.null(me)) m@metadata <- me
#   m
# }
#-----------
.movEnv <- function(e1,e2) {
  n1 <- ls(envir = e1)
  for (n in n1) assign(n,e1[[n]],envir = e2)
  rm(list=n1,envir = e1)
  e2
}
#----------
.movEnv2sdm <- function(e) {
  n1 <- ls(envir = e)
  for (n in n1) {
    if (!exists(n,envir = as.environment("package:sdm"))) assign(n,e[[n]],envir = as.environment("package:sdm"))
  } 
  rm(list=n1,envir = e)
}
#---------

.newMetadata <- function(...) {
  dot <- list(...)
  if (length(dot) > 0) {
    w <- unlist(lapply(dot, function(x) inherits(x,'.Metadata')))
    if (any(w)) return(dot[[which(w)]])
    else {
      ndot <- unlist(lapply(tolower(names(dot)),function(x) paste(strsplit(x,'')[[1]][1:3],collapse='')))
      w <- ndot %in% c('ful','cre','aut','web','cit','hel','des','dat','lic','url')
      if (any(w)) {
        m <- new(".Metadata")
        
        w <- which(ndot == 'aut')
        if (length(w) > 0) {
          if (is.list(dot[[w]])) m@authors <- dot[[w]]
          else if (is.character(dot[[w]])) m@authors <- list(dot[[w]])
        }
        
        w <- which(ndot == 'cre')
        if (length(w) > 0) {
          if (is.list(dot[[w]])) m@creators <- dot[[w]]
          else if (is.character(dot[[w]])) m@creators <- list(dot[[w]])
        }
        
        w <- which(ndot == 'tit')
        if (length(w) > 0) m@title <- dot[[w]]
        
        w <- which(ndot == 'url' | ndot == 'web')
        if (length(w) > 0) m@url <- dot[[w]]
        
        w <- which(ndot == 'cit')
        if (length(w) > 0 && !is.null(dot[[w]])) m@citations <- dot[[w]]
        
        w <- which(ndot == 'hel')
        if (length(w) > 0) m@Help <- dot[[w]]
        
        w <- which(ndot == 'des')
        if (length(w) > 0) m@description <- dot[[w]]
        
        w <- which(ndot == 'dat')
        if (length(w) > 0) m@date <- dot[[w]]
        
        w <- which(ndot == 'lic')
        if (length(w) > 0) m@licence <- dot[[w]]
        return(m)
      }
    }
  }
}


#################################################

###############
.sdmMethods <- new('.sdmMethodsContainer')


# 
# #################
# .sdmMethods$getFitFunctions(c('glm','brt'))
# 
# 

# 
# 
# 
# 
# 
# 
# 
# m@fitFunction
# m@predictFunction
# m@.temp.env
# m@metadata
# m@settingRules
# m <- eval(m)
# saveRDS(m,'glm_model.rds')
# saveRDS(.create.sdmCorrelativeMethod(name='glm',modelTypes = 'pa',fitParams = list(formula='sdmFormula',data='sdmDataFrame'),
#                                      fitSettings = list(family=binomial(link='logit'),weights=NULL,model=FALSE),fitFunction = glm,
#                                      predictParams=list(object='sdmModel',newdata='sdmDataFrame'),
#                                      predictSettings=list(type='response'),predictFunction=predict.glm),file='glm_model.rds')
# 
# readRDS('glm_model.rds')
# save(m,file='glm_model.RData')
# eval(get(load('glm_model.RData')))
# rm(m)
# sa
# m
# 
# #############
# m <- .create.sdmCorrelativeMethod(name='glm',modelTypes = 'pa',fitParams = list(formula='sdmFormula',data='sdmDataFrame'),
#                                   fitSettings = list(family=binomial(link='logit'),weights=NULL,model=FALSE),fitFunction = glm,
#                                   predictParams=list(object='sdmModel',newdata='sdmDataFrame'),
#                                   predictSettings=list(type='response'),predictFunction=predict.glm)
# 
# 
# a <- .sdmMethods$new()
# 
# a$addMethod(m)
# a$getPredictFunctions()


