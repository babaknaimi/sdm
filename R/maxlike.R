# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 1.2
# Licence GPL v3

#-------------
.maxlike <- function(formula,data,link='logit',starts,hessian=TRUE,fixed,normalize=TRUE,v=NULL,...) {
  # Based on maxlike by Richard Chandler and Andy Royle.
  link <- .pmatch(link,c("logit","cloglog"))[1]
  if (is.na(link)) stop("link function should be either 'logit' or 'cloglog'")
  call <- match.call()
  # The standard sdm formula refers to the supplied columns. Keeping its calling
  # environment would serialize every intermediate object from the modelling run.
  if (inherits(v,'.sdmVariables')) environment(formula) <- asNamespace('stats')
  call$formula <- formula

  # Use one design for both groups, including the same indicators and column order.
  d <- model.frame(formula,data,na.action='na.omit')
  y <- stats::model.response(d)
  if (!all(y %in% 0:1) || !any(y==1) || !any(y==0))
    stop('Maxlike requires presences (1) and sampled background records (0).')
  terms <- attr(d,'terms')
  m <- model.matrix(terms,d)
  npars <- ncol(m)
  parnames <- colnames(m)
  if (!any(attr(m,'assign')!=0)) stop('Maxlike requires at least one predictor.')

  # Save the scale of these training draws, including repeated bootstrap rows.
  frame <- NULL
  if (normalize) {
    center <- colMeans(m)
    center[attr(m,'assign')==0] <- 0
    divisor <- apply(m,2,sd)
    divisor[!is.finite(divisor) | divisor==0] <- 1
    frame <- list(center=center,divisor=divisor)
    m <- .scaleMatrix(m,frame)
  }
  X <- m[y==1,,drop=FALSE]
  Z <- m[y==0,,drop=FALSE]

  if (missing(starts)) starts <- numeric(npars)
  if (!is.numeric(starts) || !is.null(dim(starts)) || length(starts)!=npars || any(!is.finite(starts)))
    stop('starts must contain one finite value per coefficient.')
  names(starts) <- parnames
  not.fixed <- rep(TRUE,npars)
  if (!missing(fixed)) {
    if (!is.numeric(fixed) || !is.null(dim(fixed)) || length(fixed)!=npars || any(is.infinite(fixed) | is.nan(fixed)))
      stop('fixed must contain one finite value or NA per coefficient.')
    not.fixed <- is.na(fixed)
    if (!any(not.fixed)) stop('you cannot fix all parameters in the model')
    starts[!not.fixed] <- fixed[!not.fixed]
  }
  # The reference sum uses the supplied background sample, not the presence rows.
  # Work in log probabilities to keep very small fitted probabilities usable.
  if (link=='logit') logpsi <- function(eta) plogis(eta,log.p=TRUE)
  else logpsi <- function(eta) {
    u <- exp(eta)
    ifelse(u==0,eta,log(-expm1(-u)))
  }
  nll <- function(p) {
    pars <- starts
    pars[not.fixed] <- p
    x <- logpsi(drop(X %*% pars))
    z <- logpsi(drop(Z %*% pars))
    a <- max(z)
    length(x)*(a+log(sum(exp(z-a)))) - sum(x)
  }

  # With zero iterations Nelder-Mead evaluates the starting point but may
  # return unspecified parameters. Keep that point and its curvature together.
  evaluate.only <- isTRUE(list(...)$control$maxit==0)
  fm <- optim(starts[not.fixed],nll,hessian=hessian && !evaluate.only,...)
  if (evaluate.only) {
    fm$par <- starts[not.fixed]
    if (hessian) fm$hessian <- stats::optimHess(fm$par,nll)
  }
  par <- starts
  par[not.fixed] <- fm$par
  fm$par <- par
  vc <- matrix(0,npars,npars,dimnames=list(parnames,parnames))
  vc[not.fixed,not.fixed] <- NA_real_
  if (hessian) {
    h <- fm$hessian
    # Retain the full coefficient order. Curvature is defined only for free terms.
    fm$hessian <- matrix(NA_real_,npars,npars,dimnames=list(parnames,parnames))
    fm$hessian[not.fixed,not.fixed] <- h
    if (!evaluate.only && fm$convergence==0 && all(is.finite(h)) && rcond(h)>.Machine$double.eps) {
      cov <- try(chol2inv(chol(h)),silent=TRUE)
      if (is.matrix(cov) && all(is.finite(cov))) vc[not.fixed,not.fixed] <- cov
    }
  }
  se <- sqrt(diag(vc))
  aic <- 2 * fm$value + 2 * sum(not.fixed)
  new('.maxlikeModel',fit=list(Est=cbind(Est=par,SE=se),vcov=vc,AIC=aic,call=call,optim=fm,
                                not.fixed=not.fixed,link=link,normalize=normalize,frame=frame,
                                terms=stats::delete.response(terms),levels=lapply(d[vapply(d,is.factor,logical(1))],levels),
                                n.presence=nrow(X),n.background=nrow(Z)))
}

#-------------
setMethod('predict', signature(object='.maxlikeModel'),
          function(object,newdata,v=NULL,...) {
            if (missing(newdata)) stop('newdata is missing...')
            fit <- object@fit
            if (is.null(fit$terms)) {
              # Previously saved models used the shared numeric frame.
              formula <- .getRhsFromFormula(fit$call$formula)
              vars <- all.vars(formula)
              if (!all(vars %in% names(newdata))) stop('At least one covariate is missing from newdata.')
              if (fit$normalize) {
                frame <- if (inherits(v,'.sdmVariables')) v@varInfo$numeric else NULL
                newdata <- .normalize(newdata[,vars,drop=FALSE],frame=frame)
              }
              d <- model.frame(formula,newdata,na.action='na.pass')
              Z <- model.matrix(attr(d,'terms'),d)
            } else {
              d <- model.frame(fit$terms,newdata,na.action='na.pass',xlev=fit$levels)
              Z <- model.matrix(fit$terms,d)
              if (fit$normalize) Z <- .scaleMatrix(Z,fit$frame)
            }
            eta <- drop(Z %*% fit$Est[,'Est'])
            if (fit$link=='logit') plogis(eta)
            else if (fit$link=='cloglog') -expm1(-exp(eta))
            else stop("link function should be either 'logit' or 'cloglog'")
          }
)
