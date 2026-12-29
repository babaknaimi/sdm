# Training records and linked views for gui(sdmdata)
# Date (last update): Dec. 2026
# Version 1.1
# Licence GPL v3
#--------

.guiExploreVars <- function(x) {
  setdiff(x@features.name,.offsetName(x@sdmFormula@formula))
}

.guiValid <- function(v) {
  if (is.numeric(v)) is.finite(v) else !is.na(v)
}

# Keep the response and coordinates separate from predictors. An rID can be
# non-consecutive and several records can have the same location.
.guiResponse <- function(x,sp,id) {
  s <- x@species[[sp]]
  z <- .getSpeciesRecords(x,sp=sp,grp='training:train')
  y <- z[[sp]][match(id,z$rID)]
  if (!is.null(s@abundance) || !is.null(.getNumericalRecords(s))) return(y)
  if (!is.null(s@Multinomial)) return(factor(y))
  bg <- attr(s,'backgroundIDs',exact=TRUE)
  if (is.null(bg)) bg <- s@background
  factor(ifelse(id %in% bg,'Background',ifelse(y==1,'Presence','Recorded zero')),
         levels=c('Presence','Recorded zero','Background'))
}

.guiExploreGroups <- function(x) {
  g <- setdiff(names(x@groups),'training')
  choices <- c('Response'='response')
  if (length(g)) choices <- c(choices,stats::setNames(paste0('g',seq_along(g)),g))
  f <- intersect(x@factors,.guiExploreVars(x))
  if (length(f)) choices <- c(choices,stats::setNames(paste0('f',seq_along(f)),paste('Factor',f)))
  if (!is.null(x@info) && !is.null(x@info@time) && ncol(x@info@time)>1L)
    choices <- c(choices,'Year'='year')
  choices
}

.guiExploreData <- function(x,sp,group='response') {
  if (!sp %in% x@species.names) stop('Unknown species.')
  d <- .guiTrain(x,c('rID',.guiExploreVars(x)))
  id <- d$rID
  y <- .guiResponse(x,sp,id)
  xy <- NULL
  if (!is.null(x@info) && !is.null(x@info@coords)) {
    a <- x@info@coords
    xy <- a[match(id,a[,1]),2:3,drop=FALSE]
  }
  g <- NULL
  if (group=='year') {
    a <- x@info@time
    g <- format(a[[2]][match(id,a$rID)],'%Y')
  } else if (startsWith(group,'f')) {
    f <- intersect(x@factors,.guiExploreVars(x))
    k <- match(group,paste0('f',seq_along(f)))
    if (is.na(k) || !length(f)) stop('Unknown factor.')
    g <- as.character(d[[f[k]]])
  } else if (group!='response') {
    n <- names(.guiExploreGroups(x))[match(group,.guiExploreGroups(x))]
    if (is.na(n)) stop('Unknown group.')
    a <- x@groups[[n]]@indices
    g <- rep(NA_character_,length(id))
    for (k in names(a)) g[match(a[[k]],id,nomatch=0L)] <- k
  }
  if (!is.null(g)) g[is.na(g)] <- '(unassigned)'
  s <- x@species[[sp]]
  occurrence <- is.null(s@abundance) && is.null(.getNumericalRecords(s)) && is.null(s@Multinomial)
  list(id=id,d=d[,-1,drop=FALSE],y=y,xy=xy,group=g,occurrence=occurrence)
}

.guiExploreKeep <- function(z,role='all',groups=NULL) {
  ok <- .guiValid(z$y)
  if (length(groups) && !is.null(z$group)) ok <- ok & z$group %in% groups
  if (z$occurrence && role!='all') {
    if (role=='observed') ok <- ok & z$y!='Background'
    else ok <- ok & z$y==role
  }
  ok
}

.guiExploreSubset <- function(z,ok) {
  if (is.logical(ok) && length(ok)==length(z$id) && all(ok)) return(z)
  z$d <- z$d[ok,,drop=FALSE]
  z$id <- z$id[ok]
  z$y <- z$y[ok]
  if (!is.null(z$xy)) z$xy <- z$xy[ok,,drop=FALSE]
  if (!is.null(z$group)) z$group <- z$group[ok]
  z
}

# A shared numeric scale for factors makes row selection and plotting agree.
.guiAxis <- function(v,limit=24L) {
  if (is.numeric(v)) return(list(v=v,labels=NULL))
  lev <- levels(droplevels(factor(v)))
  if (length(lev)>limit) stop('Too many categories to label. Choose a predictor with at most ',limit,' levels.')
  list(v=match(as.character(v),lev),labels=lev)
}

.guiPair <- function(z,vars) {
  if (length(vars)!=2L || anyDuplicated(vars) || !all(vars %in% names(z$d)))
    stop('Choose two different predictors.')
  a <- .guiAxis(z$d[[vars[1]]])
  b <- .guiAxis(z$d[[vars[2]]])
  if (!any(is.finite(a$v) & is.finite(b$v))) stop('No complete records for this pair.')
  list(x=a$v,y=b$v,xlab=vars[1],ylab=vars[2],xlevels=a$labels,ylevels=b$labels)
}

.guiCor <- function(x,y,method) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok)<2L || !diff(range(x[ok])) || !diff(range(y[ok]))) return(NA_real_)
  cor(x[ok],y[ok],method=method)
}

.guiPairStats <- function(p,group,selected=NULL,method='pearson') {
  f <- function(x,y,name) {
    ok <- is.finite(x) & is.finite(y)
    d <- data.frame(Sample=name,Complete=sum(ok),Missing=sum(!ok),stringsAsFactors=FALSE)
    if (!length(p$xlevels) && !length(p$ylevels)) d[[if (method=='pearson') 'Pearson r' else 'Spearman rho']] <-
      .guiCor(x,y,method)
    d
  }
  res <- f(p$x,p$y,'All displayed')
  if (!is.null(selected)) res <- rbind(res,f(p$x[selected],p$y[selected],'Selected'))
  if (length(unique(group))>1L)
    for (g in unique(group)) res <- rbind(res,f(p$x[group==g],p$y[group==g],g))
  res
}

.guiBrush <- function(z,p,b,space) {
  inside <- function(v,lo,hi) is.finite(v) & v>=lo & v<=hi
  x <- if (space=='map') z$xy[,1] else p$x
  y <- if (space=='map') z$xy[,2] else p$y
  ok <- inside(x,b$xmin,b$xmax) & inside(y,b$ymin,b$ymax)
  label <- if (space=='map') 'Sampling coordinates' else paste(p$xlab,'and',p$ylab)
  list(id=z$id[ok],label=label)
}
