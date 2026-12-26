# Ecological niche factor analysis
# Date (last update): Dec. 2026
# Version 1.0
# Licence GPL v3
#---------

.enfaSettings <- function(settings,records,sp) {
  design <- settings$availability
  if (!is.character(design) || length(design)!=1L || !design %in% c('auto','survey','background'))
    stop('ENFA availability should be "auto", "survey" or "background".')
  if (isTRUE(attr(records,'mixedBackground',exact=TRUE)))
    stop('For ENFA use a representative survey or separate presences and background. Mixed absences and background for ',sp,'.')
  if (identical(records@type,'Presence-Only'))
    stop('ENFA needs an availability sample. Supply representative background in sdmData() for ',sp,'.')
  if (design=='auto') {
    design <- if (identical(records@type,'Presence-Background')) 'background' else 'survey'
    if (design=='survey')
      warning('ENFA assumes all surveyed sites for ',sp,' represent availability. For presence and background coded 1 and 0, set availability="background".',call.=FALSE)
  }
  if (design=='survey' && identical(records@type,'Presence-Background'))
    stop('For ENFA on a separate background sample use availability="background".')
  settings$availability <- design
  settings
}

# Work in the subspace perpendicular to marginality. Whiten the used
# environments there and solve the symmetric variance-ratio problem.
.fitENFA <- function(data,v,availability,nf=1) {
  if (length(v@varInfo$categorical)) stop('Select continuous predictors for ENFA.')
  y <- data[[v@response]]
  x <- data[,names(data)!=v@response,drop=FALSE]
  if (!all(y %in% 0:1) || !any(y==0) || !any(y==1)) stop('ENFA needs both presences and zero-coded records.')
  if (!all(vapply(x,is.numeric,logical(1)))) stop('ENFA needs numeric predictors.')
  p <- ncol(x)
  if (p<2L) stop('Select at least two continuous predictors for ENFA.')
  if (!is.numeric(nf) || length(nf)!=1L || !is.finite(nf) || nf<1 || nf!=floor(nf) || nf>=p)
    stop('ENFA nf should be a positive whole number smaller than the number of predictors.')
  x <- as.matrix(x)
  if (!all(is.finite(x))) stop('ENFA needs finite predictor values.')
  ref <- if (availability=='survey') x else x[y==0,,drop=FALSE]
  if (nrow(ref)<=p || sum(y==1)<=p) stop('Too few availability or presence records for ENFA.')
  center <- colMeans(ref)
  ref <- sweep(ref,2,center,'-')
  scale <- sqrt(colMeans(ref^2))
  if (any(!is.finite(scale) | scale<=0)) stop('Remove constant availability predictors for ENFA.')
  ref <- sweep(ref,2,scale,'/')
  used <- sweep(sweep(x[y==1,,drop=FALSE],2,center,'-'),2,scale,'/')
  if (qr(ref)$rank<p || qr(used)$rank<p) stop('Remove linearly dependent ENFA predictors.')
  m <- colMeans(used)
  norm <- sqrt(sum(m^2))
  if (norm<1e-6) stop('ENFA cannot identify a marginality direction for coincident centres.')
  q <- qr.Q(qr(matrix(m,ncol=1)),complete=TRUE)[,-1,drop=FALSE]
  u <- crossprod(used %*% q)/nrow(used)
  if (rcond(u)<1e-10) stop('Unstable specialization axes. Reduce the number of ENFA predictors.')
  b <- q %*% backsolve(chol(u),diag(p-1L))
  s <- eigen(crossprod(ref %*% b)/nrow(ref),symmetric=TRUE)
  a <- b %*% s$vectors[,seq_len(nf),drop=FALSE]
  axes <- cbind(m/norm,sweep(a,2,sqrt(colSums(a^2)),'/'))
  dimnames(axes) <- list(colnames(x),c('Mar',paste0('Spe',seq_len(nf))))
  scores <- used %*% axes
  # The adehabitatHS ENFA distance uses occupied second moments about
  # the availability origin, then distances from the occupied centroid.
  moment <- crossprod(scores)/nrow(scores)
  if (rcond(moment)<1e-10) stop('Ill-conditioned ENFA axes. Reduce nf or remove redundant predictors.')
  list(availability=availability,nf=nf,center=center,scale=scale,axes=axes,
       marginality=m,specialization=s$values,used=colMeans(scores),moment=moment,
       score='relative suitability')
}

.enfaDistance <- function(object,newdata) {
  vars <- names(object$center)
  if (!all(vars %in% colnames(newdata))) stop('Missing ENFA predictors.')
  x <- as.matrix(newdata[,vars,drop=FALSE])
  if (!is.numeric(x)) stop('ENFA needs numeric predictors.')
  x <- sweep(sweep(x,2,object$center,'-'),2,object$scale,'/')
  mahalanobis(x %*% object$axes,object$used,object$moment)
}

.predictENFA <- function(object,newdata) {
  # A decreasing relative index. This transformation does not calibrate prevalence.
  stats::pchisq(.enfaDistance(object,newdata),df=ncol(object$axes),lower.tail=FALSE)
}
