# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 2.12
# Licence GPL v3

.newFormulaFunction <- function(cls,name,args,setFrame=NULL,getFeature=NULL) {
  new('.formulaFunction',cls=cls,name=name,args=args,setFrame=setFrame,getFeature=getFeature)
}

# adding the classes of formula functions into the corresponding container:
# for each function, a specific class is defined in which the name of feature, 
# and its arguments as well as the function to generate the feature from dataset is specified

.sdmFormulaFuncs <- new('.formulaFunctions')

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.auto',
                                                            representation(x='character',
                                                                           features='character',
                                                                           stat='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('auto','Auto'),args=c('x','features','stat')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.hinge',
                                                            representation(x='character',
                                                                           k='numericORnull',
                                                                           thresholds='numericORnull',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ),
                                                            prototype(
                                                              k=20
                                                            ))),
                                         name=c('hinge','h','H','Hinge','hing','Hing'),
                                         args=c('x','k','clamp'),
                                         setFrame = function(x,param) {
                                           x@thresholds <- seq(param$min,param$max,length=x@k)
                                           x@feature.name <- c(paste0(x@x,'_hi_',x@thresholds[-length(x@thresholds)]),paste0(x@x,'_hd_',x@thresholds[-1]))
                                           x
                                         },
                                         getFeature = function(x,.var) {
                                           d <- .getHinge(.var,x@thresholds,clamp=isTRUE(x@term$clamp))
                                           colnames(d) <- x@feature.name
                                           d
                                         }))


.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.quad',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('quad','q','Q','Quad','quadratic','Quadratic'),args=c('x'),
                                         getFeature = function(x) {
                                           x * x
                                         }))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.cubic',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('cubic','c','C','Cubic'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.factor',
                                                            representation(x='character',
                                                                           levels='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('factor','f','F','Factor','fact','Fact'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.threshold',
                                                            representation(x='character',
                                                                           k='numeric',
                                                                           thresholds='numericORnull',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ),
                                                            prototype(
                                                              k=20
                                                            ))),
                                         name=c('threshold','th','Th','thereshold','thresh','Thresh'),args=c('x','k')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.poly',
                                                            representation(x='character',
                                                                           degree='numeric',
                                                                           raw='logical',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ),
                                                            prototype(
                                                              degree=3,
                                                              raw=TRUE
                                                            ))),
                                         name=c('poly','Po','po','Poly'),args=c('x','degree','raw')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.interaction',
                                                            representation(x='character',
                                                                           depth='numeric',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ),
                                                            prototype(
                                                              depth=1
                                                            ))),
                                         name=c('int','interaction','in','In','Int','INT'),args=c('x','depth')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.product',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('product','p','P','Product','prod','Prod','pr'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.func',
                                                            representation(x='call',
                                                                           varName='characterORnull',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('I'),args=c('x')))



.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.simple.func',
                                                            representation(x='name',
                                                                           varName='characterORnull',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('FUN'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.log',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('log'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.log10',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('log10'),args=c('x')))

.sdmFormulaFuncs$add(.newFormulaFunction(cls=quote(setClass('.exp',
                                                            representation(x='character',
                                                                           feature.name='characterORnull',
                                                                           term='call'
                                                            ))),
                                         name=c('exp'),args=c('x')))



.sdmFormulaFuncs$setClasses() # set the classes
# 

########################################################

#------ split a formula (f) based on the sep
.split.formula <- function(f,sep='~') {
  # based on split_formula in the package Formula by Achim Zeileis
  o <- list()
  if (length(f) > 2) {
    while (length(f) > 2 && f[[1]] == sep) {
      o <- c(f[[3]],o)
      f <- f[[2]]
    }
    c(f,o)
  } else  if (length(f) == 2) {
    o[[1]] <- f[[2]]
    o
  } else {
    o[[1]] <- f
    o
  }
}
#-------
.split.formula.for.select <- function(x) {
  x <- .split.formula(x)[[1]]
  .n <- x[[1]]
  .x <- .split.formula(x,.n)
  
  if (length(.x) > 1 && length(.x[[1]]) > 1) {
    o <-.x[-1]
    n <- rep(as.character(.n),length(.x)-1)
  } else {
    o <- .x
    n <- rep(as.character(.n),length(.x))
  }
  
  while (length(.x) > 1) {
    if (length(.x[[1]]) > 1) {
      .n <- .x[[1]][[1]]
      .x <- .split.formula(.x[[1]],.n)
      
      if (length(.x) > 1 && length(.x[[1]]) > 1) {
        o <- c(.x[-1],o)
        n <- c(rep(as.character(.n),length(.x)-1),n)
      } else {
        if (length(.x) > 1) {
          o <- c(.x,o)
          n <- c(rep(as.character(.n),length(.x)),n)
        } else {
          o <- c(.x,o)
          n <- c(as.character(.n),n)
        }
      }
      
    } else {
      break
    } 
  }
  
  if (any(n == '-')) {
    .k <- as.character(o[which(n != '-')])
    if (length(.k) == 0) .k <- as.character(o[1])
    return(list(select=.k,keep = as.character(o[which(n[-1] == '-')+1])))
  } else {
    return(list(select=as.character(o)))
  }
}
#----

.fixFormula <- function(formula) {
  if (length(formula) == 3) {
    nsp <- trim(unlist(strsplit(as.character(formula[2]),'[+|]')))
    nsp <- nsp[nsp != '']
    if ('.' %in% nsp) {
      nsp <- nsp[nsp != '.']
      if (length(nsp) == 0) formula <- as.formula(paste(formula[1],formula[3]),env = parent.frame())
      else formula <- as.formula(paste(paste(nsp,collapse='+'),formula[1],formula[3]),env = parent.frame())
    }
  }
  formula
}
#------- excludes items in y from x
.excludeVector <- function(x,y) {
  w <- unlist(lapply(y,function(z){which(x == z)}))
  if (length(w) > 0) x <- x[-w]
  if (length(x) == 0) x <- NULL
  x
}
#-------

.getRhsFromFormula <- function(f,env=parent.frame()) {
  if (length(f) == 3) as.formula(paste('~',deparse(f[[3]])),env=env)
  else if (length(f) == 2) f
  else as.formula(paste('~',deparse(f)),env=env)
}
#------

# remove coords term from formula!
.rmCoordsInFormula <- function(f,namesOnly=FALSE) {
  
  sf <- .split.formula(f)
  lhs <- rhs <- NULL
  if (length(sf) > 2) stop('Nested formulas are unsupported. Use one ~ and add predictor terms with +.')
  
  if (length(sf) == 1) rhs <- sf[[1]]
  else {
    lhs <- sf[[1]]
    rhs <- sf[[2]]
  }
  
  if (length(rhs) == 2) rhsi <- list(rhs)
  else rhsi <- .split.formula(rhs,'+')
  #-----
  temp <- unlist(lapply(rhsi,function(x) as.character(x)[[1]] %in% c('coords','coord','coordinates','coordinate','xy','geom','coods','crds','crd','cords','cord')))
  if (namesOnly) {
    if (!any(temp)) return(NULL)
    if (sum(temp) != 1) stop('Specify a single pair of coordinate columns.')
    return(.exCoords(rhsi[[which(temp)]])@xy)
  }
  if (any(temp)) {
    #.nxy <- as.character(.split.formula(rhsi[[which(temp)]][[2]],'+'))
    if (is.null(lhs)) as.formula(paste('~',paste(rhsi[-which(temp)],collapse = '+')))
    else {
      
      if (length(lhs) > 1 && lhs[[1]] == '+') {
        
        as.formula(paste(paste(.split.formula(lhs,'+'),collapse = '+'),'~',paste(rhsi[-which(temp)],collapse = '+')),env = parent.frame())
      } else {
        as.formula(paste(as.character(lhs),'~',paste(rhsi[-which(temp)],collapse = '+')),env = parent.frame())
      }
      
    }
  } else f
  
}


#-----------

.getDataParams <- function(data,nf=NULL,nFact=NULL,id=NULL) {
  if (!is.null(id)) data <- data[id,,drop=FALSE]
  
  if (all(c(is.null(nf),is.null(nFact)))) {
    nf <- colnames(data)
    nFact <- nf[.where(is.factor,data)]
    nFact <- c(nFact,nf[.where(is.character,data)])
    
    if (length(nFact) == 0) nFact <- NULL
    
    nf <- .excludeVector(nf,nFact)
    
    nt <- nf[.where(.is.Date,data[,nf,drop=FALSE])]
    
    if (length(nt) > 0 && all(is.na(nt))) nt <- NULL
    
    nf <- .excludeVector(nf,nt)
  }
  
  if (!is.null(nf)) {
    x <- data[,nf,drop=FALSE]
    if (is.matrix(x)) x <- as.data.frame(x)
    # Summarise each numeric column without making a matrix copy of the table.
    type <- function(v) {
      v <- v[!is.na(v)]
      if (all((v - round(v,0)) == 0)) "integer" else "numeric"
    }
    df <- data.frame(names=nf,min=vapply(x,min,numeric(1),na.rm=TRUE),
                     max=vapply(x,max,numeric(1),na.rm=TRUE),
                     mean=vapply(x,mean,numeric(1),na.rm=TRUE),
                     sd=vapply(x,sd,numeric(1),na.rm=TRUE),
                     type=vapply(x,type,character(1)),
                     unique_count=vapply(x,function(v) length(unique(v)),integer(1)))

  }
  
  if (!is.null(nFact)) {
    dFact <- list()
    for (n in nFact) {
      .tab <- table(data[,n])
      dFact[[n]] <- data.frame(levels=names(.tab),count=as.vector(.tab))
    }
  }
  
  if (any(c(is.null(nf),is.null(nFact)))) {
    if (is.null(nf)) dFact
    else df
  } else {
    list(continuous = df, categorical = dFact)
  }
  
}
#------


# Check calls before collecting their variables or evaluating any arguments.
# A model inside the formula has no fitted feature generator.
.checkFormulaCalls <- function(x,inside=FALSE) {
  if (!is.call(x)) return(invisible(NULL))
  op <- x[[1]]
  if (is.call(op)) {
    if (!inside || !as.character(op[[1]]) %in% c('::',':::'))
      stop('Use a simple function name or put a row-wise expression inside I().')
    op <- op[[3]]
  }
  fun <- as.character(op)
  if (fun %in% c('m','M','mo','model','mod','MODEL','Model'))
    stop('Nested models such as m(z ~ a) are unsupported. Fit a separate model or specify predictor terms directly.')
  if (fun %in% c('auto','Auto'))
    stop('Automatic feature selection with auto() is unsupported. Specify the predictor terms explicitly.')
  if (fun == '~') stop('Nested formulas are unsupported. Use one ~ and add predictor terms with +.')
  if (inside && fun %in% c('scale','poly','hinge','threshold','pca','prcomp','princomp','offset',
                            'quad','q','Q','cubic','int','interaction','product'))
    stop('Use ',fun,'() as a separate formula term. I() is for row-wise expressions.')
  if (fun %in% c('mean','median','sd','var','sum','min','max','range','quantile','rank','cumsum','cumprod') &&
      length(all.vars(x)))
    stop(fun,'() depends on other records. Use a fixed training value or a row-wise transformation.')
  for (i in seq_along(x)[-1]) {
    if (!is.call(x[[i]])) next
    arg <- x[[i]]
    # select(~a+b) uses a one-sided formula to name a group of predictors.
    if (is.call(arg) && identical(arg[[1]],quote(`~`)) && length(arg)==2L &&
        fun %in% c('select','se','sel','SEL','SELECT','SE')) arg <- arg[[2]]
    if (is.call(arg)) .checkFormulaCalls(arg,inside=TRUE)
  }
  invisible(NULL)
}
#----------
# Store scale in the matched call. Older .pcaSetting objects have no scale slot.
.exPCA <- function(x) {
  if (length(names(x))) names(x) <- tolower(names(x))
  term <- match.call(function(formula,n,scale) NULL,x)
  if (is.null(term$formula)) stop('Supply predictor names or . in pca(), for example pca(.,n=2).')
  vars <- .split.formula(term$formula,'+')
  if (!all(vapply(vars,is.name,logical(1))) ||
      (is.call(term$formula) && !identical(term$formula[[1]],as.name('+'))))
    stop('Use predictor names separated by + in pca(), for example pca(a+b,n=1).')
  vars <- as.character(vars)
  if (anyDuplicated(vars) || ('.' %in% vars && length(vars)>1L))
    stop('Supply distinct predictors or . in pca().')
  if ('scale' %in% names(term) &&
      (!is.logical(term$scale) || length(term$scale)!=1L || is.na(term$scale)))
    stop('Use scale=TRUE or scale=FALSE in pca().')
  n <- term$n
  if (is.null(n)) n <- 3
  new('.pcaSetting',vars=vars,n=n,term=term)
}
#--------
.exScale <- function(x) {
  a <- c('formula','method')
  s <- list()
  if (length(x) == 1) {
    n <- new('.scaleSetting',vars='.',method="minmax")
  } else {
    n <- names(x)
    if (length(n) > 0) {
      for (i in seq_along(n)) {
        if (n[i] != '') {
          .w <- .pmatch(tolower(n[i]),a)
          if (!is.na(.w)) n[i] <- .w
        }
      }
    } else n <- rep('',length(x))
    
    if (length(n[n != '']) > 0 && !all(n[n != ''] %in% a)) stop('some arguments in the scale function is unknown!')
    if (length(x) > 3) stop('the arguments in the scale function are not correct!')
    for (i in 2:length(n)) {
      if (n[i] != '') s[[n[i]]] <- x[[i]]
      else s[[a[i-1]]] <- x[[i]]
    }
    
    if (length(s[['formula']]) > 1) {
      if (s[['formula']][[1]] != '+') stop('something in `scale` is wrong; example: scale(var1+var2+var3,method="minmax")...')
      else {
        l <- .split.formula(s[['formula']],'+')
        if (any(unlist(lapply(l,function(x) {length(x) > 1})))) stop('something is wrong in the scale function in formula; example: scale(var1+var2+var3,method="minmax")')
      }
    } else l <- list(s[['formula']])
    
    n <- new('.scaleSetting',term=x)
    
    if (!is.null(s[['method']])) n@method <- s[['method']]
    else n@method <- 'minmax'
    if (any(as.character(l) %in% c("NULL","."))) n@vars <- '.'
    else n@vars <- as.character(l)
  }
  n
}
#----

.exInteraction <- function(x) {
  a <- .sdmFormulaFuncs$getFuncs('int')$int@args
  s <- list()
  
  n <- names(x)
  if (length(n) > 0) {
    for (i in seq_along(n)) {
      if (n[i] != '') {
        .w <- .pmatch(tolower(n[i]),a)
        if (!is.na(.w)) n[i] <- .w
      }
    }
  } else n <- rep('',length(x))
  
  if (length(n[n != '']) > 0 && !all(n[n != ''] %in% a)) stop('Some arguments in the interaction function in the formula is unknown!')
  if (length(x) > 3) stop('Arguments in the interaction function in the formula are not correct!')
  for (i in 2:length(n)) {
    if (n[i] != '') s[[n[i]]] <- x[[i]]
    else s[[a[i-1]]] <- x[[i]]
  }
  
  if (length(s[['x']]) > 1) {
    if (s[['x']][[1]] != '+') stop('something in `interaction` is wrong: Examples: int(., depth=2); int(x1 + x2 + x3, depth=3) !')
    else {
      l <- .split.formula(s[['x']],'+')
      if (any(unlist(lapply(l,function(x) {length(x) > 1})))) stop('something wrong with scale; example: scale(var1+var2+var3,method="minmax")')
    }
  } else l <- list(s[['x']])
  
  n <- new('.interaction',term=x)
  
  if (!is.null(s[['depth']])) {
    if (is.numeric(s[['depth']]) && s[['depth']] > 0) n@depth <- ceiling(s[['depth']])
  } else n@depth <- 1
  
  if (any(as.character(l) %in% c("NULL","."))) n@x <- '.'
  else n@x <- as.character(l)
  n
}

#--------- detect the class of the term in the formula
.term <- function(x) {
  if (is.call(x)) {
    .checkFormulaCalls(x)
    if (length(x)==1) stop('Supply a predictor or expression in ',as.character(x[[1]]),'().')
  }
  if (length(x) == 1) {
    if (x == '.') return(new('.all.vars',names=as.character(x)))
    else return(new('.var',name=as.character(x)))
  } else if (length(x) > 1) {
    if (as.character(x[[1]]) %in% c('select','se','sel','SEL','SELECT','SE')) {
      .select.terms(x)
    } else if (as.character(x[[1]]) %in% c('coords','coord','coordinates','coordinate','xy','geom','coods','crds','crd','cords','cord') || any(!is.na(pmatch(c("co"),tolower(as.character(x[[1]])))))) {
      .exCoords(x)
    } else if (as.character(x[[1]]) %in% c('g','G','gr','group','Group','GROUP','GR','gro','grop','grp')) {
      .exGroup(x)
    } else if (as.character(x[[1]]) %in% c('time','Time','tim','TIME','Tim')) {
      .exTime(x)
    } else if (as.character(x[[1]]) %in% c('info','Info','inf','INFO')) {
      .exInfo(x)
    } else if (as.character(x[[1]]) %in% c('*',':','product','p','P','Product','prod','Prod','pr','pro','Pro')) {
      .exProduct(x)
    } else if (as.character(x[[1]]) %in% c('scale','SCALE','sc')) {
      .exScale(x)
    } else if (as.character(x[[1]]) %in% c('int','INT','interaction','Int','in','In')) {
      .exInteraction(x)
    } else if (as.character(x[[1]]) %in% c('pca','PCA','prcomp','princomp')) {
      .exPCA(x)
    } else .exFunc(x)
  }
}
#-------
.exGroup <- function(x) {
  new('.grouping',group.var=as.character(x[[2]]),term=x)
}
#------
.exTime <- function(x) {
  xx <- as.character(x[[1]])
  s <- list()
  n <- names(x)
  if (!is.null(n)) {
    for (i in 2:length(n)) {
      if (n[i] != '') s[[n[i]]] <- x[[i]]
      else s[[(i-1)]] <- x[[i]]
    }
  } else {
    for (i in 2:length(x)) s[[(i-1)]] <- x[[i]]
  }
  new('.time',name=xx,terms=s,term=x)
}
#--------
.exInfo <- function(x) {
  n <- NULL
  if (length(x[[2]]) > 1 && as.character(x[[2]][[1]]) %in% c('|','+')) {
    if (as.character(x[[2]][[1]]) == '+') n <- as.character(.split.formula(x[[2]],'+'))
    else n <- as.character(.split.formula(x[[2]],'|'))
  } else {
    n <- as.character(x[[2]])
  } 
  if (!is.null(n)) new('.Info',names=n)
}


#---------
.exFunc <- function(x) {
  term <- x
  xx <- as.character(x[[1]])
  if (xx=='I') {
    if (length(x)!=2L || !is.call(x[[2]]))
      stop('Supply one expression in I(), such as I(a^2). Use bare predictor names directly.')
  } else if (any(vapply(as.list(x)[-1],is.call,logical(1)))) {
    stop('Use a predictor name in ',xx,'() or put a row-wise calculation inside I(), such as I(log(a+1)).')
  }
  mn <- .sdmFormulaFuncs$funcNames
  names(mn) <- mn
  if (xx %in% mn) xx <- names(mn)[mn == xx]
  else {
    mnlist <- lapply(mn,function(x) .sdmFormulaFuncs$funcs[[x]]@name)
    u <- unlist(lapply(mnlist,function(x) xx %in% x))
    if (any(u)) xx <- names(u)[which(u)]
    else xx <- NULL
  }
  if (!is.null(xx)) {
    ss <- .sdmFormulaFuncs$getFuncs(xx)
    a <- ss[[xx]]@args
    cls <- new(ss[[xx]]@cls[[2]])
    # Store clamp in the formula call so old .hinge objects need no new slot.
    if (xx == 'hinge' && ('clamp' %in% names(x) || length(x) > 3)) {
      term <- match.call(function(x,k,clamp) NULL,x)
      if (!is.logical(term$clamp) || length(term$clamp) != 1 || is.na(term$clamp))
        stop('clamp in hinge should be TRUE or FALSE')
      x <- term
      x$clamp <- NULL
    }
    n <- names(x)
    n <- n[2:length(n)]
    
    if (!is.null(n)) {
      if (length(n[n != ''] > 0) && !all(n[n != ''] %in% a)) stop(paste0('some arguments in function ',xx, ' is unknown!'))
      for (i in 1:length(n)) {
        if (n[i] != '') {
          if (inherits(x[[i+1]],'name')) {
            slot(cls,n[i]) <- as.character(x[[i+1]])
          } else slot(cls,n[i]) <- x[[i+1]]
        } else {
          if (inherits(x[[i+1]],'name')) slot(cls,a[i]) <- as.character(x[[i+1]])
          else slot(cls,a[i]) <- x[[i+1]]
        }
      }
    } else {
      for (i in 2:length(x)) {
        if (inherits(x[[i]],'name')) slot(cls,a[i-1]) <- as.character(x[[i]])
        else slot(cls,a[i-1]) <- x[[i]]
      }
    }
  } else {
    if (exists(as.character(x[[1]]),mode='function')) {
      cls <- new('.simple.func')
      cls@x <- x[[2]]
      cls@varName <- all.vars(x)
    } else stop(paste(as.character(x[[1]]),'is not a known function!'))
  }
  
  cls@term <- term
  cls
}
#--------
.exProduct <- function(x) {
  cls <- new('.product')
  if (as.character(x[[1]]) %in% c('*',':')) {
    terms <- .split.formula(x,as.character(x[[1]]))
  } else if (length(x)==2 && is.call(x[[2]]) && as.character(x[[2]][[1]]) %in% c('+','*',':')) {
    terms <- .split.formula(x[[2]],as.character(x[[2]][[1]]))
  } else terms <- as.list(x)[-1]
  if (!all(vapply(terms,is.name,logical(1))))
    stop('Products require predictor names. Use I(a * log(b)) for a transformed product.')
  cls@x <- unique(as.character(terms))
  
  cls@term <- x
  cls
}
#--------
.exCoords <- function(x) {
  if (length(x[[2]]) > 1 && as.character(x[[2]][[1]]) %in% c('|','+')) {
    xy <- as.character(x[[2]])[2:3]
  } else if (length(x) == 3) {
    xy <- c(as.character(x[[2]]),as.character(x[[3]]))
  } else stop('in formula, coordinates are not properly defined; Example: ~...+coords(x+y)+...')
  new('.coord.vars',xy=xy)
}


#-------------

.select.terms <- function(x) {
  a <- c('formula','method','th')
  s <- list()
  n <- names(x)
  if (length(n) > 0) {
    for (i in seq_along(n)) {
      if (n[i] != '') {
        .w <- .pmatch(tolower(n[i]),a)
        if (!is.na(.w)) n[i] <- .w
      }
    }
  } else n <- rep('',length(x))
  
  if (length(n[n != '']) > 0 && !all(n[n != ''] %in% a)) stop('some arguments in select function is unknown!')
  if (length(x) > 5) stop('the arguments in select function are not match!')
  for (i in 2:length(n)) {
    if (n[i] != '') s[[n[i]]] <- x[[i]]
    else s[[a[i-1]]] <- x[[i]]
  }
  
  if (length(s[['formula']]) > 1) {
    l <- .split.formula.for.select(s[['formula']])
    
  } else l <- list(select=as.character(s[['formula']]))
  
  n <- new('.selectFrame',term=x)
  
  if (!is.null(s[['th']])) n@th <- s[['th']]
  if (!is.null(s[['method']])) n@method <- s[['method']]
  
  n@vars <- l$select
  n@keep <- l$keep
  n
}
#----

########

# Keep exposure as a required data column, but never fit a slope for it.
.offsetName <- function(f) {
  if (is.null(f) || !'offset' %in% all.names(f,functions=TRUE)) return(NULL)
  if (!any(grepl('offset[[:space:]]*[(]',deparse(f)))) return(NULL)
  terms <- .split.formula(f[[length(f)]],'+')
  if (is.call(f[[length(f)]]) && identical(f[[length(f)]][[1]],quote(offset))) terms <- list(f[[length(f)]])
  w <- which(vapply(terms,function(x) is.call(x) && identical(x[[1]],quote(offset)),logical(1)))
  msg <- 'Use a single additive offset(log(effort)) with a named positive effort column.'
  if (length(w) != 1L || length(terms[[w]]) != 2L) stop(msg)
  x <- terms[[w]][[2]]
  if (!is.call(x) || !identical(x[[1]],quote(log)) || length(x)!=2L || !is.name(x[[2]])) stop(msg)
  name <- as.character(x[[2]])
  if (any(vapply(terms[-w],function(z) name %in% all.vars(z) || 'offset' %in% all.names(z),logical(1))))
    stop('The effort column may occur only in the offset term.')
  name
}
#-----
.offsetFrame <- function(frame,name) {
  force(frame)
  force(name)
  function(x) {
    v <- x[[name]]
    if (!is.numeric(v) || any(!is.na(v) & (!is.finite(v) | v <= 0)))
      stop('The effort column must contain positive finite numbers.')
    z <- frame(x)
    if (!name %in% names(z) || !identical(v,z[[name]]))
      stop('Keep the effort column untransformed outside offset(log(effort)).')
    z
  }
}
#-----
# .exFormula extract terms in formula and detect what each term is. it may be a model.term (including a
# variable, a function, etc.) or a data.term (including coordinates, select function, group, etc.)
.exFormula <- function(f,data,detect=TRUE,species=NULL) {
  
  f <- .fixFormula(f)
  original <- f
  effort <- .offsetName(f)
  if (!is.null(effort)) {
    if (!effort %in% names(data) || !is.numeric(data[[effort]]) ||
        any(!is.na(data[[effort]]) & (!is.finite(data[[effort]]) | data[[effort]] <= 0)))
      stop('Supply a positive numeric effort column for offset(log(effort)).')
    replaceOffset <- function(x) {
      if (!is.call(x)) return(x)
      if (identical(x[[1]],quote(offset))) return(as.name(effort))
      if (identical(x[[1]],as.name('+'))) {
        x[[2]] <- replaceOffset(x[[2]])
        x[[3]] <- replaceOffset(x[[3]])
      }
      x
    }
    f[[length(f)]] <- replaceOffset(f[[length(f)]])
  }
  v <- colnames(data)
  
  nFact <- nf <- ng <- ni <- nt <- nxy <- nsp <- NULL
  
  nall <- n <- all.vars(f)
  
  if ('.' %in% n) {
    n <- n[-which(n == '.')]
    # A dot in a fitted setting must not select other response columns.
    nall <- unique(c(v[!v %in% species],n))
  }
  
  nFact <- v[.where(is.factor,data)]
  nFact <- c(nFact,v[.where(is.character,data)])
  
  if (length(nFact) == 0) nFact <- NULL
  else {
    if (any(nFact %in% nall)) nFact <- nFact[nFact %in% nall]
    else nFact <- NULL
  }
  
  sf <- .split.formula(f)
  lhs <- rhs <- NULL
  if (length(sf) > 2) stop('Nested formulas are unsupported. Use one ~ and add predictor terms with +.')
  f <- new('sdmFormula',formula=original)
  if (length(sf) == 1) rhs <- sf[[1]]
  else {
    lhs <- sf[[1]]
    rhs <- sf[[2]]
  }
  
  if (!is.null(lhs)) {
    lhs <- .split.formula(lhs,'+')
    nsp <- as.character(lhs)
    nall <- .excludeVector(nall,nsp)
    n <- .excludeVector(n,nsp)
    nFact <- .excludeVector(nFact,nsp)
  } else {
    if (detect) {
      w <- which(unlist(lapply(data,.isBinomial)))
      if (length(w) > 0) {
        nsp <- v[w]
        nsp <- nsp[!nsp %in% n]
        nall <- .excludeVector(nall,nsp)
        nFact <- .excludeVector(nFact,nsp)
        lhs <- as.list(nsp)
      } else nsp <- NULL
    } else nsp <- NULL
    
  }
  #f@vars <- nall
  
  
  #f@species <- as.character(lhs)
  
  if (length(rhs) == 2) rhsi <- list(rhs)
  else rhsi <- .split.formula(rhs,'+')
  
  
  temp <- unlist(lapply(rhsi,function(x) as.character(x)[[1]] %in% c('coords','coord','coordinates','coordinate','xy','geom','coods','crds','crd','cords','cord')))
  if (any(temp)) nxy <- as.character(.split.formula(rhsi[[which(temp)]][[2]],'+'))
  
  vars <- .excludeVector(nall,c(n,nxy,nFact))
  
  w <- unlist(lapply(rhsi,function(x) x == '.'))
  if (any(w)) {
    if (!is.null(vars)) rhsi <- c(rhsi[!w],.split.formula(as.formula(paste('~',paste(vars,collapse='+')))[[2]],'+')) 
    else rhsi <- rhsi[!w]
  }
  
  if (!is.null(nFact)) {
    for (i in seq_along(rhsi)) {
      if (length(as.character(rhsi[[i]])) == 1) {
        if (any(nFact == as.character(rhsi[[i]]))) {
          rhsi[[i]] <- as.formula(paste('~f(',nFact[nFact == as.character(rhsi[[i]])],')'))[[2]]
        }
      }
    }
  }
  
  nf <- .excludeVector(nall,c(nxy,nFact))
  
  func.cls <- unlist(lapply(.sdmFormulaFuncs$funcNames,function(x) .sdmFormulaFuncs$funcs[[x]]@cls[[2]]))
  temp <- lapply(rhsi,.term)
  .fc <- unlist(lapply(temp,class)) # classes of the items in formula
  #---
  if ('.selectFrame' %in% .fc) {
    if (!is.null(temp[[which(.fc == '.selectFrame')]]@keep)) {
      w <- FALSE
      for (.k in temp[[which(.fc == '.selectFrame')]]@keep) {
        wt <- sapply(rhsi,function(x) x == as.name(.k))
        if (!any(wt)) {
          rhsi <- c(rhsi,as.name(.k))
          w <- TRUE
        }
      }
      if (w) {
        temp <- lapply(rhsi,.term)
        .fc <- unlist(lapply(temp,class)) # classes of the items in formula
      }
    }
  }
  #----
  wt <- which(.fc %in% c('.var',func.cls))
  if (length(wt) > 0) f@model.terms <- temp[wt]
  wt <- which(.fc %in% c('.coord.vars','.grouping','.Info','.time','.scaleSetting','.selectFrame','.pcaSetting'))
  
  if (length(wt) > 0) {
    f@data.terms <- c(f@data.terms,temp[wt])
    w <- unlist(lapply(f@data.terms,class))
    
    if (".grouping" %in% w) {
      wt <- f@data.terms[which(w == ".grouping")]
      ng <- sapply(wt,function(x) x@group.var)
      nf <- .excludeVector(nf,ng)
      nFact <- .excludeVector(nFact,ng)
    }
    #---
    if ('.Info' %in% w) {
      wt <- f@data.terms[which(w == ".Info")]
      ni <- sapply(wt,function(x) as.character(x@names))
      nf <- .excludeVector(nf,ni)
      nFact <- .excludeVector(nFact,ni)
    }
    #----
    if ('.time' %in% w) {
      wt <- f@data.terms[which(w == ".time")]
      nt <- sapply(wt,function(x) as.character(x@terms[1]))
      nf <- .excludeVector(nf,nt)
      nFact <- .excludeVector(nFact,nt)
    } else {
      if (!is.null(nf)) nt <- nf[.where(.is.Date,data[,nf])]
      if (length(nt) > 0) {
        nf <- .excludeVector(nf,nt)
        nt <- nt[1]
        for (i in 1:length(f@model.terms)) {
          if (inherits(f@model.terms[[i]], '.var') && f@model.terms[[i]]@name == nt ) {
            f@model.terms <- f@model.terms[-i]
            f@data.terms <- c(f@data.terms,.exTime(.split.formula(as.formula(paste('~time(',nt,')')))[[1]]))
            break
          }
        }
      } else nt <- NULL
    }
    #----
  } else {
    if (!is.null(nf)) nt <- nf[.where(.is.Date,data[,nf])]
    if (length(nt) > 0) {
      nf <- .excludeVector(nf,nt)
      nt <- nt[1]
      for (i in 1:length(f@model.terms)) {
        if (inherits(f@model.terms[[i]], '.var') && f@model.terms[[i]]@name == nt ) {
          f@model.terms <- f@model.terms[-i]
          f@data.terms <- c(f@data.terms,.exTime(.split.formula(as.formula(paste('~time(',nt,')')))[[1]]))
          break
        }
      }
    } else nt <- NULL
  }
  #-----
  if (!is.null(f@model.terms)) {
    w <- unlist(lapply(f@model.terms,class))
    if ('.factor' %in% w) {
      wi <- which(w == '.factor')
      for (i in wi) {
        w <- as.character(f@model.terms[[i]]@x)
        w <- .excludeVector(w,'+')
        nFact <- unique(c(nFact,w))
        if (is.factor(data[,w])) f@model.terms[[i]]@levels <- levels(data[,w])
        else f@model.terms[[i]]@levels <- sort(unique(as.character(data[,w])))
      }
    }
  }
  
  nf <- .excludeVector(nf,nFact)
  
  if (!is.null(nf)) w1 <- .getDataParams(data,nf=nf)
  else w1 <- NULL
  if (!is.null(nFact)) w2 <- .getDataParams(data,nFact=nFact)
  else w2 <- NULL
  
  if (any(!is.null(c(nxy,ng,ni,nt)))) {
    #w3 <- data.frame(name='xxx',type='xxx',details='xxx')[0,]
    w3 <- data.frame(name='xxx',type='xxx')[0,]
    if (!is.null(nxy)) {
      #w3 <- rbind(w3,data.frame(name=nxy,type=c('x_coordinate','y_coordinate'),details=c(paste('mean:',round(mean(data[,nxy[1]],na.rm=T),2)),paste('mean:',round(mean(data[,nxy[2]],na.rm=T),2)))))
      w3 <- rbind(w3,data.frame(name=nxy,type=c('x_coordinate','y_coordinate')))
    }
    
    if (!is.null(nt)) {
      #w3 <- rbind(w3,data.frame(name=nt,type='Date/Time',details=paste0('range: ',paste(range(data[,nt]),collapse=':'))))
      w3 <- rbind(w3,data.frame(name=nt,type='Date/Time'))
    }
    
    if (!is.null(ng)) {
      w3 <- rbind(w3,data.frame(name=ng,type=rep('group',length(ng))))
    }
    
    if (!is.null(ni)) {
      w3 <- rbind(w3,data.frame(name=ni,type=rep('Info',length(ni))))
    }
  } else w3 <- NULL
  
  f@vars <- new('.variables',names=c(nsp,nf,nFact,nxy,nt,ng,ni),
                species=nsp,numeric=w1,categorical=w2,others=w3)
  if (!is.null(w2)) {
    nFact <- names(w2)
    w <- which(sapply(f@model.terms,class) == '.factor')
    if (length(w) > 0) {
      w <- which(!nFact %in% sapply(f@model.terms[w],function(x) x@x))
      if (length(w) > 0) {
        for (i in w) {
          f@model.terms <- c(f@model.terms,
                             new('.factor',x=nFact[i],levels=w2[[nFact[i]]]$levels))
        }
      }
    } else {
      for (i in 1:length(nFact)) {
        n <- nFact[i]
        f@model.terms <- c(f@model.terms,
                           new('.factor',x=n,levels=w2[[n]]$levels,term=.eval(paste0("call('f',substitute(",n,'))'),environment())))
      }
    }
  }
  
  f
}
#-----------
###################

