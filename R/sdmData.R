# Author: Babak Naimi, naimi.b@gmail.com
# Date of last update :  Dec. 2026
# Version 3.23
# Licence GPL v3

#------
# create a .group class # .newgroup('training','test',list(test=30:40))
.newgroup <- function(name,values,index) {
  g <- new('.group',name=name)
  if (!is.null(values)) {
    if ((length(values) != length(index)) || !is.list(index)) stop('group values and index list are not match')
    g@values <- data.frame(indexID=1:length(values),values=values)
    g@indices <- index
  } else if (!is.null(index) && is.list(index) && !is.null(names(index))) {
    g@values <- data.frame(indexID=1:length(index),values=names(index))
    g@indices <- index
  }
  g
}
#-------
.getGroupNames <- function(d,levels=FALSE) {
  if (levels) {
    if (!is.null(names(d@groups))) {
      nn <- c()
      for (n in names(d@groups)) nn <- c(nn,as.character(d@groups[[n]]@values[,2]))
      nn
    } else NULL
  } else names(d@groups)
}
#-----
# .newgroup creates a new group class, and .newGroup call it and add it to the data object!
.newGroup <- function(d,name,values=NULL,index=NULL) {
  d@groups[[name]] <- .newgroup(name,values,index)
  d
}
#-----
.getGroupLevels <- function(d,g=NULL) {
  if (!is.null(g)) {
    g <- .pmatch(g,.getGroupNames(d))
    g <- g[!is.na(g)][1]
    if (is.na(g)) stop(paste('group',g,'does not exist!'))
    as.character(d@groups[[g]]@values[,2])
  }
}
#-----

###################

# tbl <- c(122,'test','train') (example1 : tbl is vector)
# 
# tbl <- data.frame(matrix(NA,ncol=3,nrow=3)) (example 2: tbl is data.frame)
# tbl[,1] <- c(4,5,6)
# tbl[,2] <- rep('test',3)
# tbl[,3] <- rep('train',3)
# x: sdmdata
# the group for the specified ids will be changed from the first group to the second
.updateGroup <- function(x,tbl,sp=NULL) {
  if (is.vector(tbl)) {
    id <- as.numeric(tbl[1])
    g1 <- tbl[2]
    g2 <- tbl[3]
  } else {
    id <- as.numeric(tbl[,1])
    g1 <- tbl[,2]
    g2 <- tbl[,3]
  }
  gr <- .getGroupNames(x)
  for (g in gr) {
    for (i in seq_along(id)) {
      if (g1[i] %in% names(x@groups[[g]]@indices)) {
        if (id[i] %in% .getGroupIndex(x,g1[i])) {
          x@groups[[g]]@indices[[g1[i]]] <- x@groups[[g]]@indices[[g1[i]]][-which(x@groups[[g]]@indices[[g1[i]]] == id[i])]
          x@groups[[g]]@indices[[g2[i]]] <- c(x@groups[[g]]@indices[[g2[i]]] , id[i])
        }
      }
    }
  }
  x
}
#-----------
#######################
.getSpeciesNames <- function(d,n=NULL) {
  if (is.null(n)) d@species.names
  else d@species.names[d@species.names %in% n]
}

# Older saved species objects do not have the numerical slot.
.getNumericalRecords <- function(x) {
  if (.hasSlot(x,'numerical')) x@numerical
}

#-----
# convert the sdmData to a data.frame (if list is TRUE, for multi-species, a list is returned)
.getSpeciesDF <- function(d,sp,id,list=TRUE) {
  if (missing(sp)) sp <- d@species.names
  if (missing(id)) id <- d@features$rID
  o <- list()
  for (s in sp) {
    o[[s]] <- data.frame(rID=id,value=NA)
    if (d@species[[s]]@type == 'Presence-Absence') {
      o[[s]][id %in% d@species[[s]]@presence,2] <- 1
      o[[s]][id %in% d@species[[s]]@absence,2] <- 0
    } else if (d@species[[s]]@type == 'Presence-Only') {
      o[[s]][id %in% d@species[[s]]@presence,2] <- 1
    } else if (d@species[[s]]@type == 'Presence-Background') {
      o[[s]][id %in% d@species[[s]]@presence,2] <- 1
      o[[s]][id %in% d@species[[s]]@background,2] <- 0
    } else if (d@species[[s]]@type == 'Abundance') {
      w <- match(id,d@species[[s]]@abundance$rID)
      o[[s]]$value <- d@species[[s]]@abundance$abundance[w]
    } else if (!is.null(.getNumericalRecords(d@species[[s]]))) {
      w <- match(id,d@species[[s]]@numerical$rID)
      o[[s]]$value <- d@species[[s]]@numerical$value[w]
    } else if (d@species[[s]]@type == 'Absence-Only!') {
      o[[s]][id %in% d@species[[s]]@absence,2] <- 0
    } else if (d@species[[s]]@type == 'Abundance-constant!') {
      o[[s]][id %in% d@species[[s]]@abundance$rID,2] <- d@species[[s]]@abundance[1,2]
    }
  }
  
  for (i in 1:length(o)) {
    o[[i]] <- o[[i]][!is.na(o[[i]]$value),]
  }

  if (list) {
    o
  } else {
    .o <- o[[1]]
    if ('species' %in% colnames(.o)) .o[['species____name']] <- names(o)[1]
    else .o[['species']] <- names(o)[1]
    
    if (length(o) > 1) {
      for (i in 2:length(o)) {
        .o2 <- o[[i]]
        if ('species' %in% colnames(.o2)) .o[['species____name']] <- names(o)[i]
        else .o2[['species']] <- names(o)[i]
        
        .o <- rbind(.o,.o2)
      }
    }
    .o
  }
  
}

#-----
.getSpeciesIndex <- function(d,sp=NULL) {
  id <- c()
  sp <- .getSpeciesNames(d,sp)
  for (i in seq_along(sp)) {
    x <- d@species[[sp[i]]]
    id <- c(id,x@presence,x@absence,x@abundance[,1],.getNumericalRecords(x)$rID,x@background,x@Multinomial[,1])
  }
  sort(unique(id))
}
#-----
.getGroupIndex=function(d,g=NULL) {
  if (!is.null(g)) {
    id <- c()
    for (gg in g) {
      gl <- unlist(lapply(unlist(strsplit(gg,':')),.trim))
      if (length(gl) > 1) {
        if (!gl[1] %in% .getGroupNames(d)) stop(paste('group',gl[1],'does not exist!'))
        if (!gl[2] %in% .getGroupNames(d,TRUE)) stop(paste('group level',gl[2],'does not exist!'))
        id <- c(id,d@groups[[gl[1]]]@indices[[gl[2]]])
      } else {
        if (!gl %in% c(.getGroupNames(d),.getGroupNames(d,TRUE))) stop(paste(gl,' is neither a group nor a group level!'))
        if (gl %in% .getGroupNames(d)) {
          for (gv in d@groups[[gl]]@values[,2]) id <- c(id,d@groups[[gl]]@indices[[gv]])
        } else {
          for (gn in .getGroupNames(d)) {
            if (gl %in% d@groups[[gn]]@values[,2]) id <- c(id,d@groups[[gn]]@indices[[gl]])
          }
        }
      }
    }
    unique(id)
  }
}
#-----
.getTimeIndex <- function(d,.t=NULL) {
  if (!is.null(d@info) && !is.null(d@info@time)) {
    tm <- d@info@time
    if (is.null(.t)) return(tm[,1])
    # Numeric indices select record IDs. Dates select values in the time column.
    if (is.numeric(.t)) return(tm[tm[,1] %in% .t,1])
    tm[tm[,2] %in% .t,1]
  }
}
#-----
.getIndex <- function(d,sp=NULL,groups=NULL,time=NULL) {
  id1 <- id2 <- id3 <- NULL
  if (is.null(sp)) id1 <- d@features$rID
  else {
    id1 <- .getSpeciesIndex(d,sp)
  }
  
  if (!is.null(groups)) {
    id2 <- .getGroupIndex(d,groups)
  }
  
  if (!is.null(time)) {
    id3 <- .getTimeIndex(d,time)
  }
  
  if (is.null(id2)) id <- id1
  else id <- id1[id1 %in% id2]
  
  if (is.null(id3)) id
  else id[id %in% id3]
}

#-----------

if (!isGeneric('.addLog<-')) {
  setGeneric('.addLog<-', function(d,value)
    standardGeneric('.addLog<-'))
}
#---
setReplaceMethod('.addLog','sdmdata', 
                 function(d,value) {
                   d@errorLog <- c(d@errorLog,value)
                   d
                 }
)
#----------

# Detect binary labels before distinguishing non-negative counts from continuous responses.
.speciesType <- function(x) {
  u <- unique(x)
  if (is.numeric(x)) {
    if (any(!is.finite(u))) stop('species response values must be finite!')
    if (length(u) == 2 && 1 %in% u && any(u %in% c(0,-1))) return('Presence-Absence')
    if (length(u) == 1) {
      if (u == 1) return('Presence-Only')
      else if (u == 0 || u == -1) return('Absence-Only!')
    }
    if (any(u < 0) || any(u != round(u))) return('Numeric')
    return('Abundance')
  } else if (is.logical(x)) {
    if (length(u) == 2) return('Presence-Absence')
    else {
      if (u) return('Presence-Only')
      else return('Absence-Only!')
    }
  } else {
    x <- as.character(x)
    u <- unique(x)
    if (length(u) > 2) return('Presence-Only')
    else if (length(u) == 2) {
      if (all(sort(u) == c('0','1')) || all(sort(u) == c('-1','1'))) return('Presence-Absence')
      else return('Presence-Only')
    } else return('Presence-Only')
  }
}

#----------


# An explicit response type applies to both samples before they are combined.
.responseTypes <- function(x,nsp) {
  if (is.null(x)) return(NULL)
  if (!is.character(x) || !length(x) || anyNA(x) || !is.null(dim(x)))
    stop('responseType should be a character vector')
  x <- tolower(x)
  if (!all(x %in% c('occurrence','count','continuous')))
    stop('responseType should be occurrence, count or continuous')
  if (!length(nsp)) stop('specify the species on the left of the formula when using responseType')
  if (is.null(names(x))) {
    if (length(x) != 1L) stop('name each responseType by species')
    x <- rep(x,length(nsp))
    names(x) <- nsp
  } else if (anyDuplicated(names(x)) || !all(names(x) %in% nsp)) {
    stop('responseType names should be unique species names from the formula')
  }
  x
}
#-------
.checkResponse <- function(x,type,n,sample) {
  if (type == 'occurrence') {
    if (is.factor(x)) x <- as.character(x)
    if (is.logical(x)) x <- as.numeric(x)
    if (!all(x %in% c(-1,0,1))) stop(paste('occurrence for',n,'in',sample,'should use 0/1 or -1/1'))
    return(as.numeric(x == 1))
  }
  if (!is.numeric(x) || any(!is.finite(x))) stop(paste(type,'response for',n,'in',sample,'should be finite numeric values'))
  if (type == 'count' && any(x < 0 | x != floor(x)))
    stop(paste('count response for',n,'in',sample,'should contain non-negative whole numbers'))
  x
}
#-------
# get species data.frame from the input data:
.getSpecies <- function(data,nsp,bg=FALSE,id.train=NULL,id.test=NULL,responseType=NULL) {
  species <- list()
  for (n in nsp) {
    if (n %in% names(responseType)) {
      typ <- switch(responseType[[n]],count='Abundance',continuous='Numeric',
                    occurrence=.speciesType(data[,n]))
    } else if (!is.null(id.test)) {
      typ1 <- .speciesType(data[id.train,n])
      typ2 <- .speciesType(data[id.test,n])
      # A numeric test sample can contain only integers or even a single value.
      if (typ1 == typ2 || typ1 == 'Numeric') typ <- typ1
      else if (typ1 == 'Abundance' && all(data[id.test,n] %in% 0:1)) typ <- typ1
      else stop('train and test data seem different (for example, one is presence-only and the other is presence-absence...)!')
    } else typ <- .speciesType(data[,n])
    
    if (typ == 'Presence-Absence') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      w <- data[,n]
      if (is.factor(w)) w <- as.character(w)
      w <- as.numeric(w)
      species[[n]]@presence <- data$rID[which(w == 1)]
      if (bg) {
        species[[n]]@background <- data$rID[which(w %in% c(0,-1))]
        species[[n]]@type <- 'Presence-Background'
      } else {
        species[[n]]@absence <- data$rID[which(w %in% c(0,-1))]
        species[[n]]@type <- typ
      }
    } else if (typ == 'Presence-Only') {
      if (is.numeric(data[,n]) || is.logical(data[,n])) {
        species[[n]] <- new('.species.data')
        species[[n]]@name <- n
        species[[n]]@presence <- data$rID
        species[[n]]@type <- typ
      } else {
        w <- as.character(data[,n])
        u <- unique(w)
        if ('0' %in% u) {
          u <- u[u != '0']
          bg <- data$rID[which(w == '0')]
        } else bg <- NULL
        for (uu in u) {
          species[[uu]] <- new('.species.data')
          species[[uu]]@name <- uu
          species[[uu]]@presence <- data$rID[which(w == uu)]
          species[[uu]]@type <- typ
        }
        if (!is.null(bg)) {
          for (uu in u) {
            species[[uu]]@background <- bg
            species[[uu]]@type <- 'Presence-Background'
          }
        }
      }
    } else if (typ == 'Abundance') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      species[[n]]@abundance <- data.frame(rID=data$rID,abundance=data[,n])
      species[[n]]@type <- typ
    } else if (typ == 'Numeric') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      species[[n]]@numerical <- data.frame(rID=data$rID,value=data[,n])
      species[[n]]@type <- typ
    } else if (typ == 'Abundance_constant!') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      species[[n]]@abundance <- data.frame(rID=data$rID,abundance=data[,n])
      species[[n]]@type <- typ
      warning(paste('for species',n,', the variance in abundance data is ZERO!'))
    } else if (typ == 'Multinomial') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      species[[n]]@multinomial <- data.frame(rID=data$rID,name=data[,n])
      species[[n]]@type <- typ
    } else if (typ == 'Absence-Only!') {
      species[[n]] <- new('.species.data')
      species[[n]]@name <- n
      if (bg) {
        species[[n]]@background <- data$rID
        species[[n]]@type <- 'Background'
      } else {
        species[[n]]@absence <- data$rID
        species[[n]]@type <- typ
      }
      warning(paste('for species',n,', there is no presence record (all values are 0 or absence)!'))
    }
  }
  species
}

#----------
# remove duplicate records, and the rows that species columns contain NA OR all (or any) columns contain NA
.dataClean <- function(x,nsp,ANY=TRUE,keep.duplicates=FALSE,fields=names(x)) {
  # ANY: whether a record should be removed if only one/some predictor variable is/are NA, or all should be NA to be removed?
  rm.na <-0; rm.duplicate <- 0
  w <- nrow(x)
  if (!keep.duplicates) x <- unique(x)
  if (nrow(x) < w) rm.duplicate <- w - nrow(x)
  
  w <- nrow(x)
  if (!missing(nsp)) {
    ww <- which(!stats::complete.cases(x[,nsp,drop=FALSE]))
    if (length(ww) > 0) {
      x <- x[-ww,]
      rm.na <- w - nrow(x)
    }
  } else {
    if (ANY) ww <- which(!stats::complete.cases(x[,fields,drop=FALSE]))
    else ww <- which(rowSums(!is.na(x[,fields,drop=FALSE]))==0)
    if (length(ww) > 0) {
      x <- x[-ww,]
      rm.na <- w - nrow(x)
    }
  }
  list(x,c(na=rm.na,duplicate=rm.duplicate))
}
#----------


.speciesDetect <- function(data) {
  # to detect species columns with presence/absence data
  # also detect factors, and lon/lat coordinate columns
  nsp <-  nxy <- nFact <- nf <- nt <- NULL
  w <- which(unlist(lapply(data,.isBinomial)))
  if (length(w) == 0) {
    stop ('No species variable is detected, spcify the species variable in the formula or use an appropriate data structure...')
  } else {
    varNames <- colnames(data)
    nsp <- varNames[w]
    if (length(varNames) > length(nsp)) {
      nf <- varNames[-w]
      w <- which(unlist(lapply(data[,nf],function(x) class(x) %in% c("POSIXct","POSIXt","Date","yearmon","yearqtr"))))
      if (length(w) > 0) {
        nt <- nf[w]
        nf <- .excludeVector(nf,nt)
      }
      w <- which(unlist(lapply(data[,nf],function(x) class(x) %in% c('character','factor'))))
      if (length(w) > 0) {
        nFact <- nf[w]
        nf <- .excludeVector(nf,nFact)
      }
    }
    w <- .which.is.coords(nf)
    
    if (length(w == 2)) {
      nxy <- w
      nf <- .excludeVector(nf,nxy)
    }
  }
  list(nsp=nsp,nf=nf,nFact=nFact,nxy=nxy,nt=nt)
}
#--------

.selectData <- function(d) {
  
  nf <- d@sdmFormula@vars@numeric$names
  
  # the Formula in select term should be in the form of either all variables - those to keep (e.g., ~. - v1 - v2)
  # or list of variables to be checked for selection (e.g., ~ v1 + v2 + v3 ; OR: ~ .  [all numeric variables])
  if (!is.null(d@sdmFormula@data.terms)) {
    .cls <- sapply(d@sdmFormula@data.terms,class)
    #function(x) inherits(x,'.selectFrame')
    if ('.selectFrame' %in% .cls) {
      .slf <- d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]
      if ('.' %in% .slf@vars || length(.slf@vars) == 0 || is.null(.slf@vars)) .svar <- nf
      else .svar <- .slf@vars
      #----
      .svar <- .svar[.svar %in% nf]
      if (all(nf %in% .svar)) {
        if (!is.null(.slf@keep) || length(.slf@keep) != 0) {
          .slf@keep <- .slf@keep[.slf@keep %in% nf]
          if (length(.slf@keep) == 0) {
            .slf@keep <- NULL
            warning('The variables specified in keep in the select argument in Formula are ignored because either they do not exist or they are not numeric variables!')
            .addLog(d) <- 'The variables specified in keep in the select argument in Formula are ignored because either they do not exist or they are not numeric variables!'
          }
        }
      } else {
        .slf@keep <- nf[!nf %in% .svar]
        .svar <- nf # among all nf variables check collinearity and keep those specified in keep!
      }
      #----
      if (length(.svar) < 2) {
        .slf@method <- ""
        warning('select is ignored: The number of variables specified for select in Formula should be at least 2 variables!')
        .addLog(d) <- 'select is ignored: The number of variables specified for select in Formula should be at least 2 variables!'
      } else {
        if (!tolower(.slf@method) %in% c('vifstep','vifcor','vif')) {
          .w <- .pmatch(tolower(.slf@method),c('vifstep','vifcor','vif'))
          if (is.na(.w)) {
            .addLog(d) <- 'The method in the select argument in formula is not identified (should be either vifstep or vifcor) so it is ignored!'
            warning('The method in the select argument in formula is not identified (should be either vifstep or vifcor) so it is ignored!')
          } else {
            if (.w == 'vif') {
              .w <- 'vifstep'
              .addLog(d) <- '"vifstep" is assumed for the method in the select argument in formula!'
            }
            d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@method <- .slf@method <- .w
          }
        } else {
          if (tolower(.slf@method) == 'vif') {
            d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@method <- .slf@method <- 'vifstep'
            .addLog(d) <- '"vifstep" is assumed for the method in the select argument in formula!'
          } else d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@method <- .slf@method <- tolower(.slf@method)
        }
      }
      #------
      
      
      if (.slf@method %in% c('vifstep','vifcor')) {
        if (is.null(.slf@keep) || length(.slf@keep) == 0) {
          if (.require('usdm')) {
            if (.slf@method == 'vifstep') {
              if (is.null(.slf@th) || length(.slf@th) == 0) {
                d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@th <- .slf@th <- 10
              } else {
                if (.slf@th < 1) {
                  warning('Are you sure the right threshold is specified for the vifstep method in the select argument in the Formula?! (for vifstep, a commonly used threshold is between 5 to 10)')
                  .addLog(d) <-'Are you sure the right threshold is specified for the vifstep method in the select argument in the Formula?! (for vifstep, a commonly used threshold is between 5 to 10)'
                }
              }
              #----
              
              # vifstep
              .v <- .eval("usdm::vifstep(d@features[,.svar],th=.slf@th,size=nrow(d@features)+1)",env=environment())
              # exclude based on vifstep:
              if (!inherits(.v,'try-error')) {
                if (length(.v@excluded) > 0) {
                  if (length(.v@excluded) == 1) .addLog(d) <- paste0('One variable had collinearity problem and so, it is excluded. Its name is: ',.v@excluded)
                  else .addLog(d) <- paste0(length(.v@excluded),' variables had collinearity problems and they are excluded. They include: ',paste(.v@excluded,collapse = ', '))
                  #----
                  .v <- .eval('usdm::exclude(d@features,.v)',env=environment())
                  if (!inherits(.v,'try-error')) {
                    d@features <- .v
                  } else {
                    .addLog(d) <- .v
                  }
                  
                } else {
                  .addLog(d) <- 'No input variables from those specified in the select argument in Formula had collinearity problem so none of them are excluded! '
                }
              } else {
                .addLog(d) <- .v
              }
              #-----
            } else {
              if (is.null(.slf@th) || length(.slf@th) == 0) {
                d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@th <- .slf@th <- 0.9
              } else {
                if (.slf@th >= 1) {
                  warning('A wrong threshold is specified for the vifcor method in the select argument in the Formula. It is changed to 0.9!')
                  .addLog(d) <-'A wrong threshold is specified for the vifcor method in the select argument in the Formula. It is changed to 0.9!'
                }
              }
              #----
              # vifcor:
              .v <- .eval("usdm::vifcor(d@features[,.svar],th=.slf@th,size=nrow(d@features)+1)",env=environment())
              # exclude based on vifcor:
              if (!inherits(.v,'try-error')) {
                if (length(.v@excluded) > 0) {
                  if (length(.v@excluded) == 1) .addLog(d) <- paste0('One variable had collinearity problem and so, it is excluded. Its name is: ',.v@excluded)
                  else .addLog(d) <- paste0(length(.v@excluded),' variables had collinearity problems and they are excluded. They include: ',paste(.v@excluded,collapse = ', '))
                  #----
                  .v <- .eval('usdm::exclude(d@features,.v)',env=environment())
                  if (!inherits(.v,'try-error')) {
                    d@features <- .v
                  } else {
                    .addLog(d) <- .v
                  }
                  
                } else {
                  .addLog(d) <- 'No input variables from those specified in the select argument in Formula had collinearity problem so none of them are excluded! '
                }
              } else {
                .addLog(d) <- .v
              }
            }
            
          } else {
            warning('usdm package is required for multicollinearity check but it is not installed!')
          }
        } else { # when keep is specified in select(...)
          #-------
          
          if (.require('usdm')) {
            if (.slf@method == 'vifstep') {
              if (is.null(.slf@th) || length(.slf@th) == 0) {
                d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@th <- .slf@th <- 10
              } else {
                if (.slf@th < 1) {
                  warning('Are you sure the right threshold is specified for the vifstep method in the select argument in the Formula?! (for vifstep, a commonly used threshold is between 5 to 10)')
                  .addLog(d) <-'Are you sure the right threshold is specified for the vifstep method in the select argument in the Formula?! (for vifstep, a commonly used threshold is between 5 to 10)'
                }
              }
              #----
              
              # vifstep
              .v <- .eval("usdm::vifstep(d@features[,.svar],th=.slf@th,keep=.slf@keep,size=nrow(d@features)+1)",env=environment())
              # exclude based on vifstep:
              if (!inherits(.v,'try-error')) {
                if (length(.v@excluded) > 0) {
                  if (length(.v@excluded) == 1) .addLog(d) <- paste0('One variable had collinearity problem and so, it is excluded. Its name is: ',.v@excluded)
                  else .addLog(d) <- paste0(length(.v@excluded),' variables had collinearity problems and they are excluded. They include: ',paste(.v@excluded,collapse = ', '))
                  #----
                  .v <- .eval('usdm::exclude(d@features,.v)',env=environment())
                  if (!inherits(.v,'try-error')) {
                    d@features <- .v
                  } else {
                    .addLog(d) <- .v
                  }
                  
                } else {
                  .addLog(d) <- 'No input variables from those specified in the select argument in Formula had collinearity problem so none of them are excluded! '
                }
              } else {
                .addLog(d) <- .v
              }
              #-----
            } else {
              if (is.null(.slf@th) || length(.slf@th) == 0) {
                d@sdmFormula@data.terms[[which(.cls == '.selectFrame')]]@th <- .slf@th <- 0.9
              } else {
                if (.slf@th >= 1) {
                  warning('A wrong threshold is specified for the vifcor method in the select argument in the Formula. It is changed to 0.9!')
                  .addLog(d) <-'A wrong threshold is specified for the vifcor method in the select argument in the Formula. It is changed to 0.9!'
                }
              }
              #----
              # vifcor:
              .v <- .eval("usdm::vifcor(d@features[,.svar],th=.slf@th,keep=.slf@keep,size=nrow(d@features)+1)",env=environment())
              # exclude based on vifcor:
              if (!inherits(.v,'try-error')) {
                if (length(.v@excluded) > 0) {
                  if (length(.v@excluded) == 1) .addLog(d) <- paste0('One variable had collinearity problem and so, it is excluded. Its name is: ',.v@excluded)
                  else .addLog(d) <- paste0(length(.v@excluded),' variables had collinearity problems and they are excluded. They include: ',paste(.v@excluded,collapse = ', '))
                  #----
                  .v <- .eval('usdm::exclude(d@features,.v)',env=environment())
                  if (!inherits(.v,'try-error')) {
                    d@features <- .v
                  } else {
                    .addLog(d) <- .v
                  }
                  
                } else {
                  .addLog(d) <- 'No input variables from those specified in the select argument in Formula had collinearity problem so none of them are excluded! '
                }
              } else {
                .addLog(d) <- .v
              }
            }
            
          } else {
            warning('usdm package is required for multicollinearity check but it is not installed!')
          }
          
          
          #--------
        }
        
      }
      
      #*****
    } 
    #++++
  }
  d
}
#----

# create sdmdata object:
.createSdmdata <- function(train,formula=NULL,test,bg=NULL,crs=NULL,author=NULL,website=NULL,citation=NULL,help=NULL,description=NULL,date=NULL,license=NULL,responseType=NULL) {
  if (missing(test)) test <- NULL
  
  nFact <- nf <- nxy <- nsp <- ng <- nt <- ni <- NULL
  
  if (is.null(formula)) {
    nnFact <- nnf <- nnxy <- nnt <- NULL
    w <- .speciesDetect(train)
    if (!is.null(w$nFact)) {
      nFact <- w$nFact
      nnFact <- paste(paste('f(',w$nFact,')',sep=''),collapse='+')
    }
    if (!is.null(w$nf)) {
      nf <- w$nf
      nnf <- paste(w$nf,collapse='+')
    }
    if (!is.null(w$nxy)) {
      nxy <- w$nxy
      nnxy <- paste(paste('coords(',paste(w$nxy,collapse='+'),')',sep=''),collapse='+')
    }
    if (!is.null(w$nt)) {
      nt <- w$nt
      nnt <- paste(paste('time(',w$nt,')',sep=''),collapse='+')
    }
    formula <- as.formula(paste(paste(w$nsp,collapse="+"),'~',paste(c(nnf,nnFact,nnxy,nnt),collapse='+')),env = parent.frame())
  }
  
  exf <- .exFormula(formula,train)
  nall <- c(exf@vars@names)
  
  
  if (!.varExist(train,nall)) stop('one (or more) variable(s) specified in the formula does not exist in the train data...!')
  
  nsp <- exf@vars@species
  responseType <- .responseTypes(responseType,nsp)
  if (!is.null(bg) && any(responseType %in% c('count','continuous')))
    stop('background points cannot supply measured counts or continuous responses')
  
  d <- new('sdmdata')
  
  d@sdmFormula <- exf
  
  # Missing entries in discarded columns do not invalidate a record.
  # Keep the original full-row duplicate test and implicit site/time fields.
  fields <- nall
  if (is.null(exf@vars@others) && is.null(bg)) {
    extra <- setdiff(names(train),nall)
    xy <- .which.is.coords(extra)
    dates <- extra[vapply(train[,extra,drop=FALSE],function(z)
      inherits(z,c('POSIXct','POSIXt','Date','yearmon','yearqtr')),logical(1))]
    if (!is.null(test)) {
      if (!all(xy %in% names(test))) xy <- NULL
      dates <- intersect(dates,names(test))
    }
    if (length(xy)) nxy <- xy
    if (length(dates)) nt <- dates
    fields <- unique(c(fields,nxy,nt))
  }
  w <- .dataClean(train,fields=fields)
  if (any(w[[2]] > 0)) {
    train <- w[[1]]
    ww <- c()
    if (w[[2]][1] > 0) .addLog(d) <- paste(w[[2]][1],'records with NA from the train data are removed')
    if (w[[2]][2] > 0) .addLog(d) <- paste(w[[2]][2],'duplicated records from the train data are removed')
  }
  
  if (nrow(train) == 0) stop('no complete records remain in the train data!')
  train$rID <- 1:nrow(train)
  
  train <- .int.to.numeric(train)
  for (n in names(responseType)) {
    train[[n]] <- .checkResponse(train[[n]],responseType[[n]],n,'train')
    if (responseType[[n]] != 'occurrence' && length(unique(train[[n]])) == 1)
      warning(paste('the training response for',n,'has no variation'))
  }

  if (!is.null(bg)) {
    # Intentional replacement draws are separate background records.
    .bgReplace <- isTRUE(attr(bg,'sdm.bg.replace',exact=TRUE))
    w <- which(nsp %in% colnames(bg))
    if (length(w) > 0) {
      for (nnsp in nsp[w]) bg[,nnsp] <- 0
    }
    
    w <- which(!nsp %in% colnames(bg))
    if (length(w) > 0) {
      nnsp <- nsp[w]
      nnsp <- matrix(0,nrow=nrow(bg),ncol=length(nnsp))
      colnames(nnsp) <- nsp[w]
      bg <- cbind(bg,nnsp)
    }
    bg <- as.data.frame(bg)
    
    if (!.varExist(data.frame(bg),nall)) stop('One (or more) predictor variable(s) does not exist in the background data...!')
    
    w <- .dataClean(bg,keep.duplicates=.bgReplace,fields=nall)
    if (any(w[[2]] > 0)) {
      bg <- w[[1]]
      ww <- c()
      if (w[[2]][1] > 0) .addLog(d) <- paste(w[[2]][1],'records with NA from the background data are removed')
      if (w[[2]][2] > 0) .addLog(d) <- paste(w[[2]][2],'duplicated records from the background data are removed')
    }
    
    
    for (n in nsp) {
      if (is.factor(train[,n]) || is.character(train[,n])) {
        train[,n] <- as.character(train[,n])
        bg[,n] <- as.character(bg[,n])
      }
    }
    
    if (!nrow(bg)) stop('no complete records remain in the background data!')
    bg$rID <- (nrow(train)+1):(nrow(bg)+nrow(train))
    train <- rbind(train[,c('rID',nall)],bg[,c('rID',nall)])
    bg <- bg$rID
    exf <- .exFormula(formula,train[,-which(colnames(train) == 'rID')])
    d@sdmFormula <- exf
  }
  
  if (!is.null(test)) {
    if (!.varExist(test,nall)) stop('One (or more) variable(s) specified in the formula does not exist in the test data...!')
    w <- .dataClean(test,fields=fields)
    if (any(w[[2]] > 0)) {
      test <- w[[1]]
      ww <- c()
      if (w[[2]][1] > 0) .addLog(d) <- paste(w[[2]][1],'records with NA from the test data are removed')
      if (w[[2]][2] > 0) .addLog(d) <- paste(w[[2]][2],'duplicated records from the test data are removed')
    }
    
    if (nrow(test) == 0) stop('no complete records remain in the test data!')
    for (n in names(responseType)) test[[n]] <- .checkResponse(test[[n]],responseType[[n]],n,'test')
    test$rID <- (nrow(train)+1):(nrow(test)+nrow(train))
    
    if (!is.null(bg)) {
      w <- unlist(lapply(nsp,function(x) .speciesType(test[,x])))
      w <- unique(w)
      if (length(w) > 1) stop(paste('The independent test dataset has different types of records including',paste(w,collapse=', ')))
      else if (w == "Presence-Only") {
        d <- .newGroup(d,'training',index=list(train=train$rID,test=c(test$rID,bg)))
        cat('WARNING:\n The independent test dataset contains only presence records, thus, the background (pseuso-absences) is used as "Absence" in the dataset...!\n')
      } else d <- .newGroup(d,'training',index=list(train=train$rID,test=test$rID))
    } else d <- .newGroup(d,'training',index=list(train=train$rID,test=test$rID))
    test <- .int.to.numeric(test)
  } else {
    d <- .newGroup(d,'training',index=list(train=train$rID))
  }
  
  #-------
  
  if (is.null(nf) & is.null(nFact)) {
    nf <- exf@vars@numeric$names
    nFact <- names(exf@vars@categorical)
    
    nf <- .excludeVector(nf,nFact)
    if (!is.null(exf@vars@others)) {
      if ("x_coordinate" %in% exf@vars@others$type) nxy <- exf@vars@others$name[exf@vars@others$type %in% c("x_coordinate","y_coordinate")]
      if ("Date/Time" %in% exf@vars@others$type) nt <- exf@vars@others$name[exf@vars@others$type %in% c("Date/Time")]
      if ("group" %in% exf@vars@others$type) ng <- exf@vars@others$name[exf@vars@others$type %in% c("group")]
      if ("Info" %in% exf@vars@others$type) ni <- exf@vars@others$name[exf@vars@others$type %in% c("Info")]
    }
    nf <- .excludeVector(nf,nxy)
    nFact <- .excludeVector(nFact,nxy)
  }
  #-------
  nall <- c(nsp,nf,nFact,nxy,ng,ni,nt,'rID')
  if (!is.null(test)) {
    train <- rbind(train[,nall],test[,nall])
    rm(test)
    species <- .getSpecies(train,nsp,responseType=responseType,bg=!is.null(bg),id.train = d@groups$training@indices$train,id.test = d@groups$training@indices$test)
  } else {
    train <- train[,nall]
    species <- .getSpecies(train,nsp,responseType=responseType,bg=!is.null(bg))
  }
  #----
  
  # A separate background sample can accompany observed training absences.
  # Preserve this distinction before the two types of zero become indistinguishable.
  if (!is.null(bg)) {
    original <- setdiff(d@groups$training@indices$train,bg)
    for (sp in names(species)) {
      attr(species[[sp]],'backgroundIDs') <- bg
      if (any(species[[sp]]@background %in% original))
        attr(species[[sp]],'mixedBackground') <- TRUE
    }
  }
  if (!is.null(ng)) {
    for (n in ng) {
      ww <- as.character(train[,n])
      u <- unique(ww)
      if (length(u) == 1) warning(paste('the grouping variable',n,'is ignored; it is constant!'))
      else {
        w <- list()
        for (uu in u) {
          w[[uu]] <- train$rID[which(ww == uu)]
        }
        d <- .newGroup(d,n,index=w)
      }
    }
  }
  #------
  if (!is.null(c(nxy,ni,nt,website,help,description,date,license)) || !is.null(c(citation,author))) {
    d@info <- new('.info')
    if (!is.null(nxy)) {
      d@info@coords <- as.matrix(train[,c('rID',nxy)])
      if (!is.null(crs) && is.character(crs)) d@info@crs <- crs
    }
    if (!is.null(ni)) d@info@info <- train[,c('rID',ni)]
    
    if (!is.null(nt)) {
      dt <- data.frame(rID=train$rID)
      for (n in nt) {
        if ((class(train[,n]) %in% c("POSIXct","POSIXt","Date","yearmon","yearqtr"))[1]) {
          dt <- cbind(dt,train[,n])
          colnames(dt)[ncol(dt)] <- n
        } else {
          w <- unlist(lapply(exf@data.terms,class))
          w <- exf@data.terms[which(w == ".time")]
          w <- w[[which(unlist(lapply(w,function(x) x@terms[[1]] == n)))]]
          if (length(w@terms) > 1 && is.null(names(w@terms)) && length(names(w@terms)) == length(w@terms)) {
            w <- do.call(.char2time,c(list(d=train[,n]),w@terms[2:length(w@terms)]))
            if ((class(w) %in% c("POSIXct","POSIXt","Date","yearmon","yearqtr"))[1]) dt[,n] <- w
            else warning(paste('a time-based format is not detected for variable',n,", so it is IGNORED; it must have a detectable character format, or being one of time-based classes including: 'POSIXct', 'POSIXt', 'Date', 'yearmon','yearqtr'"))
          } else {
            w <- .char2time(train[,n])
            if ((class(w) %in% c("POSIXct","POSIXt","Date","yearmon","yearqtr"))[1]) dt[,n] <- w
            else warning(paste('a time-based format is not detected for variable',n,", so it is IGNORED; it must have a detectable character format, or being one of time-based classes including: 'POSIXct', 'POSIXt', 'Date', 'yearmon','yearqtr'"))
          }
        }
      }
      if (ncol(dt) > 1) d@info@time <- dt
    }
    
    if (!is.null(c(website,help,description,date,license)) || !is.null(c(citation,author))) {
      d@info@metadata <- .newMetadata(authors=author,web=website,cit=citation,desc=description,date=date,license=license,help=help)
    }
  }
  #----------
  
  d@features.name <- c(nf,nFact)
  if (!is.null(nFact)) d@factors <- nFact
  d@species <- species
  d@species.names <- names(species)
  for (n in nFact) train[,n] <- factor(train[,n])
  d@features <- train[,c('rID',nf,nFact),drop=FALSE]
  #---
  d <- .selectData(d)
  
  if (!is.null(d@features.name) && !all(d@features.name %in% colnames(d@features))) {
    d@features.name <- d@features.name[d@features.name %in% colnames(d@features)]
    .rem <- !(d@sdmFormula@vars@numeric$names %in% colnames(d@features))
    if (any(.rem)) {
      d@sdmFormula@vars@names <- .excludeVector(d@sdmFormula@vars@names,d@sdmFormula@vars@numeric$names[.rem])
      d@sdmFormula@vars@numeric <- d@sdmFormula@vars@numeric[!.rem,]
    }
  }
  d
}
#-------

.Extract <- function(x,cells,factors) {
  n <- names(x)
  
  if (length(factors) == 1) {
    x2 <- values(x[[factors]])[cells]
  } else x2 <- values(x[[factors]])[cells,]
  
  if (length(n) > length(factors)) {
    x1 <- x[[-factors]][cells]
    d <- data.frame(x1,x2)
    colnames(d) <- c(n[-factors],n[factors])
  } else {
    d <- data.frame(x2)
    colnames(d) <- n[factors]
  }
  
  for (.n in n[factors]) d[,.n] <- factor(d[,.n])
  return(d )
}
#---------


# Store only the completed object, including spatial extraction logs.
.saveSdmData <- function(d,filename,...,overwrite=FALSE) {
  if (!is.null(filename)) write.sdm(d,filename,overwrite=overwrite)
  d
}

if (!isGeneric("sdmData")) {
  setGeneric("sdmData", function(formula, train, predictors, test,bg, filename, crs,impute,metadata,responseType=NULL,...)
    standardGeneric("sdmData"))
}


setMethod('sdmData', signature(train='data.frame',predictors='missing'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute,metadata,responseType=NULL,...) {
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL
            if(missing(formula)) formula <- NULL
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            #---
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            
            #---
            if (!.sdmOptions$getOption('sdmLoaded')) suppressMessages(.addMethods())
            #---
            if (is.null(metadata)) metadata <- list()
            if (!is.list(metadata)) {
              warning('metadata is ignored (it should be a list)!')
              metadata <- list()
            }
            
            n <- tolower(names(metadata))
            for (i in seq_along(n)) {
              if (any(!is.na(pmatch(c("aut"),n[i])))) n[i] <- 'author'
              else if (any(!is.na(pmatch(c("web"),n[i])))) n[i] <- 'website'
              else if (any(!is.na(pmatch(c("cit"),n[i])))) n[i] <- 'citation'
              else if (any(!is.na(pmatch(c("hel"),n[i])))) n[i] <- 'help'
              else if (any(!is.na(pmatch(c("des"),n[i])))) n[i] <- 'description'
              else if (any(!is.na(pmatch(c("dat"),n[i])))) n[i] <- 'date'
              else if (any(!is.na(pmatch(c("lic"),n[i])))) n[i] <- 'license'
            }
            names(metadata) <- n
            author <- metadata[['author']]
            website <- metadata[['website']]
            citation <- metadata[['citation']]
            help <- metadata[['help']]
            description <- metadata[['description']]
            date <- metadata[['date']]
            license <- metadata[['license']]
            #-----------
            ############
            
            if (inherits(train,'sf')) {
              # Preserve the response and geometry separately, even with no attributes.
              v <- vect(train)
              if (nzchar(terra::crs(v))) crs <- terra::crs(v)
              nxy <- if (!is.null(formula)) .rmCoordsInFormula(formula,namesOnly=TRUE)
              if (is.null(nxy)) {
                used <- unique(c(names(train),names(test)))
                nxy <- utils::tail(make.unique(c(used,'X','Y')),2)
              }
              .sfTable <- function(x,v) {
                xy <- crds(v)
                if (terra::geomtype(v) != 'points' || nrow(xy) != nrow(x)) stop('A single point is required for each record.')
                if (nzchar(terra::crs(v)) && !is.null(crs) && nzchar(crs)) xy <- .alignXY(xy,terra::crs(v),crs)
                colnames(xy) <- nxy
                d <- as.data.frame(x)
                d[[attr(x,'sf_column')]] <- NULL
                if (!ncol(d)) {
                  d <- data.frame(SPECIES=rep(1,nrow(x)))
                  if (length(formula) == 3) names(d) <- as.character(formula[[2]])[1]
                }
                data.frame(d,xy)
              }
              train <- .sfTable(train,v)
              if (inherits(test,'sf')) test <- .sfTable(test,vect(test))
              if (is.null(formula)) formula <- as.formula('~ .')
              if (!all(nxy %in% all.vars(formula))) {
                if ('.' %in% all.vars(formula)) {
                  ww <- .exFormula(formula,train)
                  nw <- .excludeVector(colnames(train),c(ww@vars@species,nxy))
                  if (!length(nw)) {
                    formula <- as.formula(paste(paste(ww@vars@species,collapse='+'),'~ coords(',paste(nxy,collapse='+'),')'))
                  } else {
                    w <- as.character(.exFormula(formula,train,FALSE)@vars@species)
                    if (length(w) == 0) formula[[2]] <- terms.formula(formula,data=train[,nw,drop=FALSE])[[2]]
                    else formula[[3]] <- terms.formula(formula,data=train[,nw,drop=FALSE],simplify=TRUE)[[3]]
                  }
                }
                if (!all(nxy %in% all.vars(formula))) formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
              }
            }
            #----
            d <- .createSdmdata(train = train, formula = formula, test = test,bg=bg,crs = crs,author=author,website=website,citation=citation,help=help,description=description,date=date,license=license,responseType=responseType)
            .saveSdmData(d,filename,...)
          }
)

#-------  

setMethod('sdmData', signature(formula='data.frame',train='formula',predictors='missing'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute,metadata,responseType=NULL,...) {
            # to make it user friendly
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            
            #---
            
            sdmData(formula=train, train=formula,test=test,bg=bg,filename=filename,crs=crs,metadata=metadata,responseType=responseType,...)
          }
)

setMethod('sdmData', signature(formula='data.frame',train='missing',predictors='missing'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute,metadata,responseType=NULL,...) {
            # to make it user friendly
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            #---
            
            sdmData(train=formula,test=test,bg=bg,filename=filename,crs=crs,metadata=metadata,responseType=responseType,...)
          }
)

setMethod('sdmData', signature(train='SpatialPoints',predictors='missing'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute=TRUE,metadata=NULL,responseType=NULL,...) {
            
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL
            else {
              if (is.character(crs)) {
                if (crs(train,asText=TRUE) == "" || is.na(crs(train,asText=TRUE))) crs(train) <- crs
                #---
                if (!is.null(test) && inherits(test,'Spatial') && is.na(crs(test,asText=TRUE))) crs(test) <- crs
              }
            }
            
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            
            #---
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            
            #---
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            #---
            if (!is.na(projection(train))) crs <- projection(train)
            else {
              if (!is.null(crs) && is.character(crs)) projection(train) <- crs
            }
            #-----
            
            nxy <- coordnames(train)
            
            .cls <- as.character(class(train))
            
            if (!is.null(test)) {
              .cls0 <- as.character(class(test))
              
              if (.cls == .cls0) {
                nxyt <- coordnames(test)
                if (.cls0 == 'SpatialPoints') test <- data.frame(SPECIES=rep(1,length(test)),as(test,'data.frame'))
                else test <- as(test,'data.frame')
                if (all(nxy != nxyt)) {
                  colnames(test)[unlist(lapply(nxyt,function(x) which(colnames(test) ==x)))] <- nxy
                } 
              }
            }
            
            
            if (.cls == 'SpatialPoints') train <- data.frame(SPECIES=rep(1,length(train)),as(train,'data.frame'))
            else train <- as(train,'data.frame')
            
            if (!missing(formula)) {
              if (!all(nxy %in% all.vars(formula))) {
                if ('.' %in% all.vars(formula)) {
                  ww <- .exFormula(formula,train)
                  nw <- .excludeVector(colnames(train),c(ww@vars@species,nxy))
                  if (length(nw) > 0) {
                    w <- as.character(.exFormula(formula,train,FALSE)@vars@species)
                    if (length(w) == 0) formula[[2]] <- terms.formula(formula,data=train[,nw,drop=FALSE])[[2]]
                    else {
                      formula[[3]] <- terms.formula(formula,data=train[,nw,drop=FALSE],simplify = TRUE)[[3]]
                      if (colnames(train)[1] == 'SPECIES') {
                        colnames(train)[1] <- w[1]
                        if (!is.null(test) && colnames(test)[1] == 'SPECIES') colnames(test)[1] <- w[1]
                      }
                    }
                     
                  }
                }
                
                formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
              }
            } else formula <- as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep=''))
            
            #------
            if (is.null(metadata)) metadata <- list()
            if (!is.list(metadata)) {
              warning('metadata is ignored (it should be a list)!')
              metadata <- list()
            }
            
            n <- tolower(names(metadata))
            for (i in seq_along(n)) {
              if (any(!is.na(pmatch(c("aut"),n[i])))) n[i] <- 'author'
              else if (any(!is.na(pmatch(c("web"),n[i])))) n[i] <- 'website'
              else if (any(!is.na(pmatch(c("cit"),n[i])))) n[i] <- 'citation'
              else if (any(!is.na(pmatch(c("hel"),n[i])))) n[i] <- 'help'
              else if (any(!is.na(pmatch(c("des"),n[i])))) n[i] <- 'description'
              else if (any(!is.na(pmatch(c("dat"),n[i])))) n[i] <- 'date'
              else if (any(!is.na(pmatch(c("lic"),n[i])))) n[i] <- 'license'
            }
            names(metadata) <- n
            author <- metadata[['author']]
            website <- metadata[['website']]
            citation <- metadata[['citation']]
            help <- metadata[['help']]
            description <- metadata[['description']]
            date <- metadata[['date']]
            license <- metadata[['license']]
            #-----------
            
            
            d <- .createSdmdata(train = train, formula = formula, test = test,bg=bg,crs = crs,author=author,website=website,citation=citation,help=help,description=description,date=date,license=license,responseType=responseType)
            .saveSdmData(d,filename,...)
          }
)


# Align point coordinates before lookup. A supplied CRS applies only to unlabelled points.
.knownCRS <- function(x) {
  # terra::crs on legacy sp and raster objects can return a CRS object.
  if (inherits(x,'CRS')) {
    wkt <- sp::wkt(x)
    x <- if (length(wkt) && !is.na(wkt) && nzchar(wkt)) wkt else x@projargs
  }
  is.character(x) && length(x) == 1 && !is.na(x) && nzchar(trimws(x))
}
.pointCRS <- function(source,supplied=NULL,label='train') {
  if (.knownCRS(source)) return(source)
  if (is.null(supplied) || (length(supplied) == 1 && is.na(supplied))) return('')
  if (is.character(supplied) && length(supplied) == 1 && !nzchar(trimws(supplied))) return('')
  if (!.knownCRS(supplied)) stop(paste('Invalid CRS for',label,'points.'))
  source <- try(suppressWarnings(terra::crs(supplied)),silent=TRUE)
  if (inherits(source,'try-error') || !.knownCRS(source)) stop(paste('Invalid CRS for',label,'points.'))
  source
}
# Without a raster CRS, two labelled point sets in different systems cannot
# both use their original coordinates for the same grid.
.checkPointCRS <- function(train,test,target) {
  if (!.knownCRS(target) && .knownCRS(train) && .knownCRS(test) && !terra::same.crs(train,test))
    stop('Training and test points use different CRSs. Define the predictor raster CRS before extracting values.')
}
# Keep a declared point CRS when all stored coordinates come from labelled
# points in the same CRS. Never assign that CRS to an unlabelled raster.
.storedPointCRS <- function(target,source,test,bg) {
  if (.knownCRS(target)) return(target)
  if (!is.null(bg) || !.knownCRS(source) || (!is.null(test) && !.knownCRS(test))) return('')
  source
}

# These checks flag suspicious overlap. They cannot establish a CRS.
.pointRisk <- function(cells,source,target,xy,predictors) {
  inside <- sum(!is.na(cells))
  total <- length(cells)
  if (!is.null(xy)) {
    finite <- is.finite(xy[,1]) & is.finite(xy[,2])
    total <- sum(finite)
  }
  if (inside*2 < total) return(paste('Only',inside,'of',total,'finite locations fall inside the grid.'))
  if (is.null(xy) || is.null(predictors)) return(NULL)
  bounds <- as.vector(terra::ext(predictors))
  width <- bounds[2]-bounds[1]
  height <- bounds[4]-bounds[3]
  # Allow a small margin around the poles and 0 to 360 longitude grids.
  if (.knownCRS(source)) {
    if (isTRUE(terra::is.lonlat(source)) &&
        (width>361 || bounds[3]< -91 || bounds[4]>91))
      return('The grid extent is inconsistent with longitude and latitude in degrees.')
    return(NULL)
  }
  xr <- range(xy[finite,1])
  yr <- range(xy[finite,2])
  angular <- all(abs(xr)<=360) && all(abs(yr)<=90)
  if (.knownCRS(target) && isTRUE(terra::is.lonlat(target))) {
    if (!angular) return('Some point coordinates are outside the longitude and latitude range.')
  } else if (angular && (width>3600 || height>1800) &&
             diff(xr)<width/100 && diff(yr)<height/100) {
    return('The points resemble degrees but occupy less than one percent of each grid axis. Check for a difference in units.')
  }
  NULL
}

# Check actual cells, not the bounding rectangle of the point cloud.
.pointOverlap <- function(cells,source,target,label,xy=NULL,predictors=NULL) {
  if (!any(!is.na(cells))) stop(paste('No spatial overlap between',label,'records and the predictors. Check the coordinates and CRS.'))
  if (.knownCRS(source) && .knownCRS(target)) return(list())
  msg <- paste('Missing CRS for',if (.knownCRS(source)) 'the predictor raster.' else
               if (.knownCRS(target)) paste(label,'points.') else paste(label,'points and the predictor raster.'),
               'Using overlapping',label,'coordinates without transformation.')
  risk <- .pointRisk(cells,source,target,xy,predictors)
  if (!is.null(risk)) {
    msg <- paste(msg,risk,'Check that the coordinate systems match.')
    warning(msg,call.=FALSE)
  }
  list(msg)
}

.alignXY <- function(xy,source,target) {
  if (!is.numeric(xy) || ncol(xy) != 2) stop('Point coordinates must be numeric x and y values.')
  if (!.knownCRS(source) || !.knownCRS(target)) return(xy)
  if (!terra::same.crs(source,target)) {
    w <- is.finite(xy[,1]) & is.finite(xy[,2])
    if (any(w)) {
      z <- terra::project(xy[w,,drop=FALSE],from=source,to=target)
      if (nrow(z) != sum(w) || any(!is.finite(z))) stop('Some points could not be projected to the predictor CRS.')
      xy[w,] <- z
    }
  }
  xy
}
#---------
.rasterPointData <- function(x,predictors,source,label,impute,po,nxy) {
  target <- crs(predictors)
  if (inherits(x,'SpatVector')) {
    xy <- crds(x)
    if (terra::geomtype(x) != 'points' || nrow(xy) != nrow(x)) stop('A single point is required for each record.')
    if (po) d <- data.frame(SPECIES=rep(1,nrow(xy)))
    else {
      d <- as.data.frame(x)
      if (!ncol(d)) stop(paste('No species information in',label,'data.'))
      # The geometry is authoritative if old coordinate columns are also present.
      d <- d[,!names(d) %in% nxy,drop=FALSE]
    }
  } else if (is.data.frame(x)) {
    cols <- c('x','y')
    if (!all(cols %in% names(x))) stop('The test table must contain x and y coordinates.')
    xy <- as.matrix(x[,cols,drop=FALSE])
    d <- x[,!names(x) %in% cols,drop=FALSE]
  } else stop('test data should be a data.frame or a SpatVector.')
  xy <- .alignXY(xy,source,target)
  colnames(xy) <- nxy
  cells <- cellFromXY(predictors,xy)
  keep <- !is.na(cells)
  log <- .pointOverlap(cells,source,target,label,xy,predictors)
  if (!all(keep)) {
    log <- c(log,paste(sum(!keep),'records were removed from the',label,'dataset outside the predictor extent.'))
    d <- d[keep,,drop=FALSE]
    xy <- xy[keep,,drop=FALSE]
    cells <- cells[keep]
  }
  p <- predictors[cells]
  w <- which(!stats::complete.cases(p))
  if (length(w) && impute == 'neighbor') {
    p <- .imputeNeighbours(predictors,cells,p,w)
    w <- which(!stats::complete.cases(p))
  }
  if (length(w)) {
    log <- c(log,paste(length(w),'records were removed from the',label,'dataset because of missing predictor values.'))
    d <- d[-w,,drop=FALSE]
    xy <- xy[-w,,drop=FALSE]
    p <- p[-w,,drop=FALSE]
  }
  w <- names(d) %in% names(p)
  if (any(w)) {
    log <- c(log,paste('Variables already present in predictors were removed from',label,'data:',paste(names(d)[w],collapse=', ')))
    d <- d[,!w,drop=FALSE]
  }
  list(data=data.frame(d,xy),predictors=p,log=log)
}
#---------
setMethod('sdmData', signature(train='SpatialPoints',predictors='Raster'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute,metadata=NULL,responseType=NULL,...) {
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL

            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            #---
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            
            #---
            if (!.sdmOptions$getOption('sdmLoaded')) suppressMessages(.addMethods())
            #---
            #-----------------------
            # Keep the original point CRS until both input tables have been aligned.
            .spCRS <- function(x) {
              p <- sp::wkt(x)
              if (!length(p) || is.na(p) || p == "") p <- projection(x)
              if (.knownCRS(p)) p else ''
            }
            target <- .spCRS(predictors)
            source <- .pointCRS(.spCRS(train),crs,'train')
            nxy <- coordnames(train)[1:2]
            if (any(nxy %in% names(predictors)) ||
                (!missing(formula) && length(formula)==3 && any(nxy %in% all.vars(formula[[2]])))) {
              stop('Coordinate names must differ from response and raster layer names.')
            }
            .spTable <- function(x,from) {
              xy <- coordinates(x)[,1:2,drop=FALSE]
              colnames(xy) <- nxy
              xy <- .alignXY(xy,from,target)
              if (inherits(x,'SpatialPointsDataFrame')) {
                # Coordinate attributes can still contain the original (unprojected) values.
                w <- !colnames(x@data) %in% nxy
                data.frame(x@data[,w,drop=FALSE],xy,check.names=FALSE)
              } else as.data.frame(xy)
            }
            #----
            trainc <- as.character(class(train))
            errLog <- list()
            wF <- is.factor(predictors)

            if (!is.null(test)) {
              if (inherits(test,'SpatialPoints')) {
                from <- .pointCRS(.spCRS(test),crs,'test')
                test <- .spTable(test,from)
              } else if (is.data.frame(test)) {
                if (!all(nxy %in% colnames(test))) stop('the coordinate names in the train and test datasets do not match!')
                from <- .pointCRS(NULL,crs,'test')
                test[,nxy] <- .alignXY(as.matrix(test[,nxy,drop=FALSE]),from,target)
              } else stop('test data should be a data.frame or in the same class as the train data!')

              if (nxy[1] %in% colnames(test) & nxy[2] %in% colnames(test)) {
                .checkPointCRS(source,from,target)
                cells <- cellFromXY(predictors,test[,nxy,drop=FALSE])
                errLog <- .pointOverlap(cells,from,target,'test',test[,nxy,drop=FALSE],predictors)
                cNA <- is.na(cells)
                if (any(cNA)) {
                  wNA <- which(cNA)
                  test <- test[-wNA,,drop=FALSE]
                  cells <- cells[-wNA]
                  errLog <- c(errLog,paste(length(wNA),'records were removed from the test dataset because of no overlap with the predictors.'))
                  rm(wNA)
                }
                rm(cNA)
                if (!any(wF)) test.p <- data.frame(predictors[cells])
                else test.p <- .Extract(predictors,cells,which(wF))
                rm(cells)
                colnames(test.p) <- names(predictors)
                
                w <- colnames(test) %in% colnames(test.p)
                if (any(w)) {
                  test <- test[,colnames(test)[!w]]
                  errLog <- c(errLog,paste('WARNING: The variables',colnames(test)[w],'were removed from the test dataset as they exist in the predictors as well.'))
                }
              } else stop('the coordinate names in the train and test datasets do not match!')
            }
            
            
            
            train <- .spTable(train,source)
            crs <- .storedPointCRS(target,source,if (!is.null(test)) from,bg)
            cells <- cellFromXY(predictors,train[,nxy,drop=FALSE])
            errLog <- c(errLog,.pointOverlap(cells,source,target,'train',train[,nxy,drop=FALSE],predictors))
            cNA <- is.na(cells)
            if (any(cNA)) {
              wNA <- which(cNA)
              train <- train[-wNA,,drop=FALSE]
              cells <- cells[-wNA]
              errLog <- c(errLog,paste(length(wNA),'records were removed from the train dataset as they had no overlap with the predictors.'))
            }
            rm(cNA)
            
            if (!any(wF)) train.p <- data.frame(predictors[cells])
            else train.p <- .Extract(predictors,cells,which(wF))
            rm(cells)
            colnames(train.p) <- names(predictors)
            w <- colnames(train) %in% colnames(train.p)
            if (any(w)) {
              train <- train[,colnames(train)[!w]]
              errLog <- c(errLog,paste('WARNING: The variables',colnames(train)[w],'were removed from the train dataset as they exist in the predictors as well.'))
            }
            
            if (trainc == 'SpatialPointsDataFrame') {
              train <- data.frame(train,train.p)
              rm(train.p)
              if (!is.null(test)) {
                test <- data.frame(test,test.p)
                rm(test.p)
              }
              
              if (!missing(formula)) {
                if (!all(nxy %in% all.vars(formula))) {
                  if ('.' %in% all.vars(formula)) {
                    ww <- .exFormula(formula,train)
                    nw <- .excludeVector(colnames(train),c(ww@vars@species,nxy))
                    w <- as.character(.exFormula(formula,train,FALSE)@vars@species)
                    if (length(w) == 0) formula[[2]] <- terms.formula(formula,data=train[,nw,drop=FALSE])[[2]]
                    else formula[[3]] <- terms.formula(formula,data=train[,nw,drop=FALSE],simplify = TRUE)[[3]]
                  }
                  formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
                }
              } else formula <- as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep=''))
            } else {
              if (!missing(formula)) {
                ww <- as.character(.exFormula(formula,train.p,FALSE)@vars@species)
                if (length(ww) > 1) {
                  warning('While SpatialPoints can be used for only 1 species, more names are defined in the formula! The first name is considered!')
                  errLog <- c(errLog,'WARNING: While SpatialPoints can be used for only 1 species, more names are defined in the formula! The first name is considered!')
                  w <- ww[1]
                } else if (length(ww) == 0) w <- 'SPECIES'
                else w <- ww[1]
                
                if (!all(nxy %in% all.vars(formula))) {
                  
                  if ('.' %in% all.vars(formula)) {
                    if (length(ww) == 0) formula[[2]] <- terms.formula(formula,data=train.p)[[2]]
                    else formula[[3]] <- terms.formula(formula,data=train.p,simplify = TRUE)[[3]]
                  }
                  formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
                }
              } else {
                formula <- as.formula(paste('SPECIES ~ . + coords(',paste(nxy,collapse='+'),')',sep=''))
                w <- 'SPECIES'
              }
              
              train <- data.frame(SPECIES=rep(1,nrow(train)),train)
              colnames(train)[1] <- w
              train <- data.frame(train,train.p)
              rm(train.p)
              
              if (!is.null(test)) {
                test <- data.frame(SPECIES=rep(1,nrow(test)),test,test.p)
                colnames(test)[1] <- w
                rm(test.p)
              }
            } 
            ###################################
            
            if (!is.null(bg)) {
              if (inherits(bg,'list')) {
                ww <- .exFormula(formula,train)
                #--
                # Training presence locations for distance sampling or explicit exclusion.
                nsp <- ww@vars@species # name of species
                if (length(nsp) > 0) {
                  w <- c()
                  for (n in nsp) {
                    w <- c(w,which(train[,n] == 1))
                  }
                  w <- unique(w)
                  .p <- train[w,nxy]
                } else .p <- train[,nxy] # assuming all records are presence-only!
                #----
                #.p 
                bg <- .pseudo.Raster(predictors,bg = bg,p = .p,factors = names(ww@vars@categorical))
                colnames(bg)[1:2] <- nxy
              } else if (is.numeric(bg)) {
                bg <- .pseudo_gRandom.Raster(predictors,n=bg[1])
                colnames(bg)[1:2] <- nxy
              } else if (is.data.frame(bg) || is.matrix(bg)) bg <- data.frame(bg)
              else {
                bg <- NULL
                warning('bg is not recognised so (ignored)! It should be either a list (settings of generating background), or a single number (number of background), or a data.frame (background records)')
              }
            }
            
            #################################
            
            #-----------
            if (is.null(metadata)) metadata <- list()
            if (!is.list(metadata)) {
              warning('metadata is ignored (it should be a list)!')
              metadata <- list()
            }
            
            n <- tolower(names(metadata))
            for (i in seq_along(n)) {
              if (any(!is.na(pmatch(c("aut"),n[i])))) n[i] <- 'author'
              else if (any(!is.na(pmatch(c("web"),n[i])))) n[i] <- 'website'
              else if (any(!is.na(pmatch(c("cit"),n[i])))) n[i] <- 'citation'
              else if (any(!is.na(pmatch(c("hel"),n[i])))) n[i] <- 'help'
              else if (any(!is.na(pmatch(c("des"),n[i])))) n[i] <- 'description'
              else if (any(!is.na(pmatch(c("dat"),n[i])))) n[i] <- 'date'
              else if (any(!is.na(pmatch(c("lic"),n[i])))) n[i] <- 'license'
            }
            names(metadata) <- n
            author <- metadata[['author']]
            website <- metadata[['website']]
            citation <- metadata[['citation']]
            help <- metadata[['help']]
            description <- metadata[['description']]
            date <- metadata[['date']]
            license <- metadata[['license']]
            #-----------
            
            d <- .createSdmdata(train = train, formula = formula, test = test,bg=bg,crs = crs,author=author,website=website,citation=citation,help=help,description=description,date=date,license=license,responseType=responseType)
            
            if (length(errLog) > 0) {
              for (i in seq_along(errLog)) .addLog(d) <- errLog[[i]]
            }
            .saveSdmData(d,filename,...)
          }
)
#-----------
setMethod('sdmData', signature(train='SpatVector',predictors='SpatRaster'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute=TRUE,metadata=NULL,responseType=NULL,...) {
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            
            if(missing(crs)) crs <- NULL
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            
            # the current imputation method is "neighbor"!
            if(missing(impute)) impute <- "neighbor"
            else if (is.null(impute)) impute <- "none"
            else if (is.logical(impute)) {
              if (impute) impute <- "neighbor"
              else impute <- "none"
            } else if (is.character(impute)) {
              if (impute %in% c('neigh','neighbor','neighbour','neighCell')) impute <- 'neighbor'
              else if (impute != 'none') {
                warning('Currently, the only available imputation method is "neighbor", so the impute is changed to it...')
                impute <- 'neighbor'
              }
            }
            
            #---
            if (!.sdmOptions$getOption('sdmLoaded')) suppressMessages(.addMethods())
            #---
            nxy <- c('x','y')
            .PO <- ncol(train) == 0
            if (inherits(test,'sf') || inherits(test,'SpatialPoints')) test <- vect(test)
            # Preserve a response or predictor called x or y when assigning geometry.
            vars <- names(predictors)
            if (!missing(formula)) {
              if (length(formula) == 3) vars <- c(vars,all.vars(formula[[2]]))
              if (is.null(.rmCoordsInFormula(formula,namesOnly=TRUE))) {
                vars <- c(vars,intersect(all.vars(formula),names(train)))
              }
            }
            if (any(nxy %in% vars)) {
              used <- unique(c(names(train),names(test),vars))
              nxy <- utils::tail(make.unique(c(used,'.sdmX','.sdmY')),2)
            }
            # A missing cell in an unrequested layer must not trigger imputation.
            pointLayers <- predictors
            if (!missing(formula) && !is.null(formula)) {
              rhs <- all.vars(formula[[length(formula)]])
              layers <- intersect(names(predictors),rhs)
              if (!'.' %in% rhs && length(layers)) pointLayers <- predictors[[layers]]
            }
            .testPO <- .PO && inherits(test,'SpatVector') && ncol(test) == 0
            errLog <- list()
            source <- .pointCRS(crs(train),crs,'train')
            if (!is.null(test)) {
              from <- .pointCRS(if (inherits(test,'SpatVector')) crs(test) else NULL,crs,'test')
              .checkPointCRS(source,from,crs(predictors))
              z <- .rasterPointData(test,pointLayers,from,'test',impute,.testPO,nxy)
              test.df <- z$data
              test.p <- z$predictors
              errLog <- z$log
            }
            z <- .rasterPointData(train,pointLayers,source,'train',impute,.PO,nxy)
            train.df <- z$data
            train.p <- z$predictors
            errLog <- c(errLog,z$log)
            crs <- .storedPointCRS(crs(predictors),source,if (!is.null(test)) from,bg)
            rm(z)
            #-----------
            if (!.PO) {
              train <- data.frame(train.df,train.p)
              #rm(train.p,train.df)
              if (!is.null(test)) {
                test <- data.frame(test.df,test.p)
                rm(test.p,test.df)
              }
              
              if (!missing(formula)) {
                #if ((length(formula) == 3 && formula[[2]] == '.') || length(formula) == 2) nsp <- as.character(.exFormula(formula,train.df)@vars@species)
                if (!all(nxy %in% all.vars(formula))) {
                  if ('.' %in% all.vars(formula)) {
                    ww <- .exFormula(formula,train)
                    nw <- .excludeVector(colnames(train),c(ww@vars@species,nxy))
                    w <- as.character(.exFormula(formula,train,FALSE)@vars@species)
                    nw <- nw[nw %in% colnames(train.p)]
                    if (length(w) == 0) formula[[2]] <- terms.formula(formula,data=train[,nw,drop=FALSE])[[2]]
                    else formula[[3]] <- terms.formula(formula,data=train[,nw,drop=FALSE],simplify = TRUE)[[3]]
                  }
                  formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
                }
              } else formula <- as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep=''))
            } else {
              if (!missing(formula)) {
                ww <- as.character(.exFormula(formula,train.p,FALSE)@vars@species)
                if (length(ww) > 1) {
                  warning('While SpatialPoints can be used for only 1 species, more names are defined in the formula! The first name is considered!')
                  errLog <- c(errLog,'WARNING: While SpatialPoints can be used for only 1 species, more names are defined in the formula! The first name is considered!')
                  w <- ww[1]
                } else if (length(ww) == 0) w <- 'SPECIES'
                else w <- ww[1]
                
                if (!all(nxy %in% all.vars(formula))) {
                  
                  if ('.' %in% all.vars(formula)) {
                    if (length(ww) == 0) formula[[2]] <- terms.formula(formula,data=train.p)[[2]]
                    else formula[[3]] <- terms.formula(formula,data=train.p,simplify = TRUE)[[3]]
                  }
                  formula <- update(formula,as.formula(paste('~ . + coords(',paste(nxy,collapse='+'),')',sep='')))
                }
              } else {
                formula <- as.formula(paste('SPECIES ~ . + coords(',paste(nxy,collapse='+'),')',sep=''))
                w <- 'SPECIES'
              }
              
              colnames(train.df)[1] <- w
              train <- data.frame(train.df,train.p)

              if (!is.null(test)) {
                if (.testPO) colnames(test.df)[1] <- w
                test <- data.frame(test.df,test.p)
                rm(test.p,test.df)
              }
            } 
            #--------------------------
            rm(train.p,train.df)
            
            if (!is.null(bg)) {
              if (inherits(bg,'list')) {
                ww <- .exFormula(formula,train)
                #--
                # Training presence locations for distance sampling or explicit exclusion.
                nsp <- ww@vars@species # name of species
                if (length(nsp) > 0) {
                  w <- c()
                  for (n in nsp) {
                    w <- c(w,which(train[,n] == 1))
                  }
                  w <- unique(w)
                  .p <- train[w,nxy]
                } else .p <- train[,nxy] # assuming all records are presence-only!
                #----
                #.p 
                bg <- .pseudo.terra(predictors,bg = bg,p = .p,factors = names(ww@vars@categorical))
                colnames(bg)[1:2] <- nxy
              } else if (is.numeric(bg)) {
                bg <- .pseudo_gRandom.Terra(predictors,n=bg[1])
                colnames(bg)[1:2] <- nxy
              } else if (is.data.frame(bg) || is.matrix(bg)) bg <- data.frame(bg)
              else {
                bg <- NULL
                warning('bg is not recognised so (ignored)! It should be either a list of settings used to generate background, or a data.frame of background records')
              }
            }
            ########################
            if (is.null(metadata)) metadata <- list()
            if (!is.list(metadata)) {
              warning('metadata is ignored (it should be a list)!')
              metadata <- list()
            }
            
            n <- tolower(names(metadata))
            for (i in seq_along(n)) {
              if (any(!is.na(pmatch(c("aut"),n[i])))) n[i] <- 'author'
              else if (any(!is.na(pmatch(c("web"),n[i])))) n[i] <- 'website'
              else if (any(!is.na(pmatch(c("cit"),n[i])))) n[i] <- 'citation'
              else if (any(!is.na(pmatch(c("hel"),n[i])))) n[i] <- 'help'
              else if (any(!is.na(pmatch(c("des"),n[i])))) n[i] <- 'description'
              else if (any(!is.na(pmatch(c("dat"),n[i])))) n[i] <- 'date'
              else if (any(!is.na(pmatch(c("lic"),n[i])))) n[i] <- 'license'
            }
            names(metadata) <- n
            author <- metadata[['author']]
            website <- metadata[['website']]
            citation <- metadata[['citation']]
            help <- metadata[['help']]
            description <- metadata[['description']]
            date <- metadata[['date']]
            license <- metadata[['license']]
            #-----------
            
            d <- .createSdmdata(train = train, formula = formula, test = test,bg=bg,crs = crs,author=author,website=website,citation=citation,help=help,description=description,date=date,license=license,responseType=responseType)
            
            if (length(errLog) > 0) {
              for (i in seq_along(errLog)) .addLog(d) <- errLog[[i]]
            }
            .saveSdmData(d,filename,...)
          }
)
#---------

setMethod('sdmData', signature(train='data.frame',predictors='SpatRaster'), 
          function(formula,train,predictors,test=NULL,bg=NULL,filename=NULL,crs=NULL,impute=TRUE,metadata=NULL,responseType=NULL,...) {
            if(missing(test)) test <- NULL
            if(missing(filename)) filename <- NULL
            if(missing(crs)) crs <- NULL
            
            if(missing(bg)) bg <- NULL
            if(missing(metadata)) metadata <- NULL
            
            # Pass impute unchanged. The SpatVector method handles it once.
            #---
            if (inherits(train,'sf')) {
              
              train <- vect(train)
              
              if (!is.null(test)) {
                if (inherits(test,'sf') || inherits(test,'SpatialPoints')) {
                  test <- vect(test)
                } else if (inherits(test,'data.frame')) {
                  nxy <- .which.is.coords(colnames(test))
                  from <- .pointCRS(NULL,crs,'test')
                  test <- vect(test,geom=nxy,crs=from)
                } else if (!inherits(test,'SpatVector')) stop('(Independent) test data should be either data.frame (with coordinates) or a spatial points object (e.g., SpatVector, sf, SpatialPoints)')
              }
              
            } else {
              if (!missing(formula)) {
                crs <- .pointCRS(NULL,crs,'train')
                # Read only the coordinate term. No raster sampling is required.
                nxy <- .rmCoordsInFormula(formula,namesOnly=TRUE)
                if (length(nxy) == 2) {
                  train <- vect(train,geom=nxy,crs=crs)
                  
                  if (!is.null(test)) {
                    if (inherits(test,'sf') || inherits(test,'SpatialPoints')) {
                      test <- vect(test)
                    } else if (inherits(test,'data.frame')) {
                      if (!all(nxy %in% colnames(test))) stop('coordinates columns do not exist in test data!')
                      test <- vect(test,geom=nxy,crs=crs)
                    } else {
                      if (!inherits(test,'SpatVector')) stop('test data should be either data.frame (with coordinates) or a spatial points object (e.g., SpatVector, sf, SpatialPoints)')
                    }
                  }
                  formula <- .rmCoordsInFormula(formula)
                } else stop("You need to have coordinates (which should be introduced in the formula using 'coords(x+y)') in the species data.frame (train) when predictors is a Raster object!")
            } else stop('Since train data is a data.frame, you need to specify coordinates columns in the formula argument...!')
            #----
            }
            
            sdmData(formula=formula, train=train,predictors=predictors,test=test,bg=bg,filename=filename,crs=crs,metadata=metadata,impute=impute,responseType=responseType,...)
          }
)

# sf objects use S3 data.frame inheritance, which S4 method selection may not see.
if (!isClass('sf')) setOldClass('sf')
setMethod('sdmData',signature(train='sf',predictors='missing'),
          getMethod('sdmData',signature(train='data.frame',predictors='missing')))
setMethod('sdmData',signature(train='sf',predictors='SpatRaster'),
          getMethod('sdmData',signature(train='data.frame',predictors='SpatRaster')))
