# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 2.5
# Licence GPL v3
#-------
.roc <- function(o,p) {
  th <- as.vector(quantile(p,0:100/100,na.rm = TRUE))
  e <- matrix(nrow=length(th),ncol=2)
  colnames(e) <- c('sensitivity','1-specificity')
  
  z <- .thresholdCounts(o,p,th)
  e[,1] <- round(z$TP/(z$TP+z$FN),4)
  e[,2] <- round(z$TN/(z$FP+z$TN),4)
  e[,2] <- 1-e[,2]
  e <- rbind(e,c(0,0))
  e[,c(2,1)]
}
#------------

.getRoc <- function(x,p,...) {
  if (missing(p)) p <- NULL
  wtest <- NULL
  a <- c('species','method','replication','run','w','wtest')
  dot <- list(...)
  ndot <- names(dot)
  if (length(ndot) > 0) {
    ndot <- .pmatch(ndot,a)
    w <- !is.na(ndot)
    ndot <- ndot[w]
    dot <- dot[w]
    names(dot) <- ndot
    if (!'w' %in% ndot) {
      if (!is.null(p) && is.numeric(p) && length(p) == 1) dot[['w']] <- p
    }
    if ('wtest' %in% ndot) {
      wtest <- dot[['wtest']]
      dot <- dot[-which(ndot == 'wtest')]
      if (is.character(wtest))  wtest <- .pmatch(wtest,c("training","dep","indep"))
      else if (is.numeric(wtest) && any(wtest %in% 1:3)) wtest <- c("training","dep","indep")[wtest[wtest %in% 1:3]]
      
      wtest <- unlist(lapply(wtest,function(x) {
        if (x == 'dep') 'test.dep'
        else if (x == 'indep') 'test.indep'
        else 'training'})
      )
    } else {
      wtest <- names(x@models[[1]][[1]][[1]]@evaluation)
    }
    
  } else if (!is.null(p) && is.numeric(p) && length(p) == 1) {
    dot[['w']] <- p
    wtest <- names(x@models[[1]][[1]][[1]]@evaluation)
  }
  if (is.null(wtest)) stop('there is no evaluation in the model object!')
  names(wtest) <- wtest
  
  dot[['x']] <- x
  mi <- do.call(.getModel.info,dot)
  o <- list()
  for (sp in unique(mi[,2])) {
    for (m in unique(mi[,3])) {
      if (!is.na(unique(mi[,4])[1])) {
        for (r in unique(mi[,4])) {
          rr <- .getModel.info(x,species=sp,method=m,replication=r)[,1]
          names(rr) <- rr
          o[[sp]][[m]][[r]] <- lapply(rr,function(i) {
            lapply(wtest,function (j) {
              if (inherits(x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]],'sdmEvaluate')) {
                .roc(x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]]@observed,x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]]@predicted)
              } else NA
            })
          })
        }
      } else {
        rr <- .getModel.info(x,species=sp,method=m)[,1]
        names(rr) <- rr
        o[[sp]][[m]][['no_replication']] <- lapply(rr,function(i) {
          lapply(wtest,function (j) {
            if (inherits(x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]],'sdmEvaluate')) {
              .roc(x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]]@observed,x@models[[sp]][[m]][[as.character(i)]]@evaluation[[j]]@predicted)
            } else NA
          })
        })
      }
    }
  }
  o
}


#-----------
# The summary is the mean of the empirical coordinates at each score
# quantile. Smoothing is for display only. Preserve the two endpoints.
.rocDisplay <- function(z,smooth) {
  if (!smooth || length(unique(z[,1]))<4L) return(z)
  s <- try(supsmu(z[,1],z[,2]),silent=TRUE)
  if (inherits(s,'try-error') || any(!is.finite(s$y))) return(z)
  rbind(c(0,0),cbind(s$x,cummax(pmax(0,pmin(s$y,1)))),c(1,1))
}

.rocSeries <- function(curves,auc,smooth) {
  if (is.matrix(curves)) curves <- list(curves)
  if (!length(curves) || any(!vapply(curves,function(z) all(is.finite(z)),logical(1))))
    stop('ROC requires both presences and absences.')
  z <- Reduce('+',curves)/length(curves)
  traces <- if (length(curves)>1L) lapply(curves,.rocDisplay,smooth=smooth)
  list(fit=.rocDisplay(z,smooth),traces=traces,auc=auc)
}

.rocLayout <- function(n,size) {
  # Choose a grid that fits the current device. Continue on a new page
  # instead of dropping models or shrinking text for each successive plot.
  cols <- max(1,min(4,round(size[1]/2.6)))
  rows <- max(1,min(4,round(size[2]/2.5)))
  n <- min(n,cols*rows)
  nc <- max(ceiling(n/rows),min(cols,n,round(sqrt(n*size[1]/size[2]))))
  c(ceiling(n/nc),nc)
}

.rocBase <- function(panel,title,style,args) {
  labels <- style$labels
  n <- length(panel)
  x <- panel[[1]]$fit
  args$x <- x
  args$type <- 'n'
  args$main <- title
  do.call(graphics::plot.default,args)
  if (!identical(args$axes,FALSE)) {
    ticks <- seq(.2,.8,.2)
    abline(h=ticks,v=ticks,col='#E4E9EB',lwd=.8)
  }
  abline(a=0,b=1,lty=2,lwd=1.2,col='#8F9DA3')
  for (j in seq_len(n)) {
    for (z in panel[[j]]$traces) lines(z,col=style$light[j],lwd=style$lwd[j]*.55)
  }
  for (j in seq_len(n)) {
    lines(panel[[j]]$fit,col=style$col[j],lwd=style$lwd[j],lty=style$lty[j],
          type=style$type,pch=args$pch,cex=args$cex)
  }
  if (style$legend) {
    if (style$compact && length(labels))
      labels <- sub('Independent','Indep.',sub('Training','Train',labels))
    scores <- vapply(panel,function(x) sprintf('%.3f',x$auc),character(1))
    prefix <- if (length(panel[[1]]$traces)) 'Mean AUC' else 'AUC'
    key <- if (length(labels)) paste(labels,scores) else paste(prefix,scores)
    heading <- if (length(labels)) prefix
    # Size the key using its actual device width, independently for each panel.
    keySize <- style$legend.cex
    draw <- function(show) graphics::legend('bottomright',legend=key,title=heading,
              lty=style$lty,lwd=style$lwd,col=style$col,cex=keySize,seg.len=1.5,
              x.intersp=.55,y.intersp=1.06,bg=grDevices::adjustcolor('white',.90),
              box.col=NA,text.col='#233943',inset=.014,plot=show)
    box <- draw(FALSE)$rect
    usr <- par('usr')
    keySize <- keySize*min(1,.93*abs(usr[2]-usr[1])/box$w,.80*abs(usr[4]-usr[3])/box$h)
    draw(TRUE)
  }
}

.rocGG <- function(panels,titles,style,args,nc) {
  # Use only static expressions. Data, colours and labels stay in the
  # calling environment, including user-supplied method names.
  paths <- list()
  keys <- style$labels
  if (!length(keys)) keys <- 'ROC'
  for (i in seq_along(panels)) {
    panel <- panels[[i]]
    for (j in seq_along(panel)) {
      z <- panel[[j]]
      curves <- c(list(z$fit),z$traces)
      for (k in seq_along(curves)) {
        paths[[length(paths)+1L]] <- data.frame(x=curves[[k]][,1],y=curves[[k]][,2],
          panel=i,group=paste(j,k),partition=keys[j],average=k==1L)
      }
    }
    if (style$legend) {
      prefix <- if (length(panel[[1]]$traces)) 'Mean AUC' else 'AUC'
      scores <- vapply(panel,function(z) sprintf('%.3f',z$auc),character(1))
      if (style$compact && length(keys)>1) {
        key <- paste(prefix,paste(scores,collapse=' / '))
      } else {
        labels <- if (length(style$labels)) paste(style$labels,scores) else scores
        if (style$compact) labels <- sub('Independent','Indep.',sub('Training','Train',labels))
        key <- paste(prefix,paste(labels,collapse='     '))
      }
      titles[i] <- paste0(titles[i],if (nzchar(titles[i])) '\n',key)
    }
  }
  d <- do.call(rbind,paths)
  d$panel <- factor(d$panel,levels=seq_along(titles))
  d$partition <- factor(d$partition,levels=keys)
  strip <- function(x) titles[as.integer(x)]
  w <- style$lwd[1]*.35
  breaks <- if (style$compact) seq(0,1,.5) else seq(0,1,.2)
  size <- if (style$compact) 9.5 else 11
  p <- .evalPlot('ggplot(d,aes(x=x,y=y,group=group,colour=partition)) +
    geom_abline(slope=1,intercept=0,linetype=2,colour="#8F9DA3") +
    geom_path(data=d[!d$average,],alpha=.2,linewidth=w*.55,show.legend=FALSE) +
    geom_path(data=d[d$average,],linewidth=w,aes(linetype=partition)) +
    scale_colour_manual(values=style$col) + scale_linetype_manual(values=style$lty) +
    facet_wrap(~panel,ncol=nc,labeller=as_labeller(strip)) +
    scale_x_continuous(breaks=breaks) + scale_y_continuous(breaks=breaks) +
    coord_cartesian(xlim=args$xlim,ylim=args$ylim) +
    labs(x=args$xlab,y=args$ylab,colour=NULL,linetype=NULL) +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),strip.text=element_text(face="bold",size=size*style$legend.cex),
      legend.position=if (style$legend && length(keys)>1) "bottom" else "none",
      legend.text=element_text(size=size*style$legend.cex))',environment())
  print(p)
  invisible(p)
}

.drawRoc <- function(panels,labels=NULL,legend=TRUE,gg=FALSE,cex=1,legend.cex=cex,
                     main='ROC',col=c('#006C83','#C75022'),lwd=2.4,lty=1,type='l',
                     xlab='1 - Specificity',ylab='Sensitivity',xlim=c(0,1),ylim=c(0,1),grid=NULL,...) {
  np <- length(panels)
  n <- length(panels[[1]])
  if (length(col)>2L) {
    # Preserve the original four-colour convention for means and replicates.
    light <- col[c(2,4)]
    col <- col[c(1,3)]
  } else light <- NULL
  if (length(col)==1L && n==2L) {
    alt <- if (identical(grDevices::col2rgb(col),grDevices::col2rgb('#C75022'))) '#006C83' else '#C75022'
    col <- c(grDevices::adjustcolor(col),alt)
  }
  col <- rep_len(col,n)
  if (is.null(light)) light <- grDevices::adjustcolor(col,alpha.f=.23)
  else if (is.na(light[2])) light[2] <- grDevices::adjustcolor(col[2],alpha.f=.23)
  style <- list(legend=legend,labels=labels,legend.cex=legend.cex,col=col,light=light,
                lwd=rep_len(lwd,n),lty=rep_len(lty,n),type=type)
  args <- list(xlab=xlab,ylab=ylab,xlim=xlim,ylim=ylim,cex=cex,...)
  size <- grDevices::dev.size('in')
  if (np==1L && !gg) size <- par('fin')
  if (is.null(grid)) grid <- .rocLayout(np,size)
  style$compact <- size[1]/grid[2] < 4
  titles <- if (is.null(main)) rep('',np) else rep_len(main,np)
  if (np>1L && length(main)==1L && !is.null(names(panels))) {
    panelNames <- names(panels)
    if (style$compact) {
      panelNames <- sub('cross validation$','CV',sub('subsampling$','sub',sub('bootstrap$','boot',panelNames)))
    }
    titles <- if (style$compact && identical(main,'ROC')) panelNames else paste(main,panelNames,sep='  /  ')
  }
  if (gg && .sdmOptional('ggplot2') && utils::packageVersion('ggplot2')>='3.4.0') {
    for (i in split(seq_len(np),ceiling(seq_len(np)/prod(grid))))
      p <- .rocGG(panels[i],titles[i],style,args,grid[2])
    return(invisible(p))
  }
  if (gg) warning('Using base graphics. ggplot2 3.4 or newer is required for gg=TRUE.',call.=FALSE)
  if (np>1L) {
    op <- par(no.readonly=TRUE)
    on.exit(par(op),add=TRUE)
    par(mfrow=grid,cex=.91,mar=c(3.2,3.2,2,.8),mgp=c(1.95,.58,0),tcl=-.24)
  } else if (min(size)<3) {
    op <- par(mar=c(3.2,3.2,2,.8),mgp=c(1.95,.58,0),tcl=-.24)
    on.exit(par(op),add=TRUE)
  }
  defaults <- list(bty='l',las=1,col.axis='#41565F',col.lab='#233943',col.main='#233943',
                   xaxs='r',yaxs='r',cex.main=1.12,cex.axis=.88,pch=16)
  args <- c(args,defaults[!names(defaults) %in% names(args)])
  for (i in seq_along(panels)) .rocBase(panels[[i]],titles[[i]],style,args)
  invisible(NULL)
}

# Also used by plot(sdmEvaluate).
.plot.roc <- function(x,y=NULL,auc=NULL,smooth=TRUE,wtest=NULL,legend=TRUE,...) {
  curves <- if (is.null(y)) list(x) else list(x,y)
  panel <- lapply(seq_along(curves),function(i) .rocSeries(curves[[i]],auc[i],smooth))
  .drawRoc(list(panel),labels=wtest,legend=legend && length(auc)>0L,...)
}

#----------
if (!isGeneric("roc")) {
  setGeneric("roc", function(x,p=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,wtest=NULL,smooth=FALSE,legend=TRUE,...)
    standardGeneric("roc"))
}

.rocPairs <- function(x,p) {
  if (length(x)!=length(p)) stop('Observed and predicted vectors should have the same length.')
  keep <- !is.na(x) & !is.na(p)
  x <- .occurrence(x[keep])
  if (!all(x %in% 0:1) || !all(0:1 %in% x)) stop('ROC requires both presences and absences.')
  list(o=x,p=p[keep])
}

setMethod("roc", signature(x='vector',p='vector'),
          function(x,p,species=NULL,method=NULL,replication=NULL,run=NULL,wtest=NULL,smooth=FALSE,legend=TRUE,...) {
            pair <- .rocPairs(x,p)
            .plot.roc(.roc(pair$o,pair$p),auc=.auc(pair$o,pair$p),smooth=smooth,legend=legend,...)
          }
)

setMethod("roc", signature(x='sdmEvaluate'),
          function(x,p=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,wtest=NULL,smooth=FALSE,legend=TRUE,...) {
            if (is.null(x@statistics$AUC)) stop('ROC requires a binomial response.')
            .plot.roc(.roc(x@observed,x@predicted),auc=x@statistics$AUC,smooth=smooth,legend=legend,...)
          }
)

# The explorer may split replicates into separate panels. The public
# interface retains its grouping by method and replication type.
.rocModels <- function(x,p=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,
                       wtest=NULL,smooth=FALSE,legend=TRUE,byID=FALSE,...) {
  mi <- .getModel.info2(x,w=p,species=species,method=method,replication=replication,run=run)
  mi <- mi[mi$success,,drop=FALSE]
  if (!nrow(mi) || length(unique(mi$species))!=1L) stop('Select successful models for one species.')
  sp <- as.character(mi$species[1])
  if (x@setting@distribution[[sp]]!='binomial') stop('ROC requires a binomial response.')
  if (!length(wtest)) {
    groups <- c('training','test.dep','test.indep')
    wtest <- groups[vapply(mi[groups],all,logical(1))]
    if (!length(wtest)) stop('No common ROC evaluation is available.')
  } else {
    wtest <- unique(vapply(wtest,function(g) {
      v <- .evaluationPartition(mi,g)
      if (all(is.na(v))) stop('No requested ROC evaluation is available.')
      v[which(!is.na(v))[1]]
    },character(1)))
  }
  if (length(wtest)>2) wtest <- c('test.dep','test.indep')
  keep <- Reduce('&',mi[wtest])
  mi <- mi[which(keep),,drop=FALSE]
  if (!nrow(mi)) stop('No common ROC evaluation is available.')
  # Exclude an undefined split from both series so means use the same fits.
  panels <- list()
  omitted <- integer()
  for (mo in unique(as.character(mi$method))) {
    runs <- mi[mi$method==mo,,drop=FALSE]
    if (byID) runs$replication <- paste('ID',runs$modelID)
    for (re in unique(as.character(runs$replication))) {
      ids <- runs$modelID[runs$replication %in% re]
      ev <- lapply(ids,function(i) x@models[[sp]][[mo]][[as.character(i)]]@evaluation[wtest])
      ok <- vapply(ev,function(a) all(vapply(a,function(z)
        is(z,'sdmEvaluate') && isTRUE(is.finite(z@statistics$AUC)),logical(1))),logical(1))
      omitted <- c(omitted,ids[!ok])
      if (!any(ok)) next
      name <- if (is.na(re)) mo else paste(mo,gsub('_',' ',re),sep='  /  ')
      panels[[name]] <- lapply(wtest,function(g) {
        curves <- lapply(ev[ok],function(z) .roc(z[[g]]@observed,z[[g]]@predicted))
        auc <- mean(vapply(ev[ok],function(z) z[[g]]@statistics$AUC,numeric(1)))
        .rocSeries(curves,auc,smooth)
      })
    }
  }
  if (!length(panels)) stop('No defined ROC curves. Check for both presences and absences.')
  if (length(omitted)) warning('Undefined ROC omitted for model IDs ',paste(omitted,collapse=', '),call.=FALSE)
  labels <- c(training='Training',test.dep='Test',test.indep='Independent')[wtest]
  .drawRoc(panels,labels=unname(labels),legend=legend,...)
}

setMethod("roc", signature(x='sdmModels'),
          function(x,p=NULL,species=NULL,method=NULL,replication=NULL,run=NULL,wtest=NULL,smooth=FALSE,legend=TRUE,...) {
            .rocModels(x,p,species,method,replication,run,wtest,smooth,legend,...)
          }
)

if (!isGeneric("getRoc")) {
  setGeneric("getRoc", function(x,p,...)
    standardGeneric("getRoc"))
}  

setMethod('getRoc', signature(x='vector',p='vector'),
          function(x, p) {
            pair <- .rocPairs(x,p)
            .roc(pair$o,pair$p)
          }
)


setMethod('getRoc', signature(x='sdmModels'),
          function(x,p,...) {
            if (missing(p)) p <- NULL
            args <- list(...)
            if (length(args)) {
              n <- .pmatch(names(args),c('w','id','species','method','run','replication','wtest','test'))
              if (anyNA(n) || anyDuplicated(n)) stop('Check the names of the ROC selection arguments.')
              names(args) <- n
            }
            if (is.null(args[['w']]) && !is.null(p)) args$w <- p
            if (is.null(args[['w']]) && !is.null(args$id)) args$w <- args$id
            wtest <- args$wtest
            if (is.null(wtest)) wtest <- args$test
            mi <- .getModel.info2(x,w=args[['w']],species=args$species,method=args$method,
                                  replication=args$replication,run=args$run)
            mi <- mi[mi$success,,drop=FALSE]
            if (!nrow(mi) || length(unique(mi$species))!=1L)
              stop('Select successful models for one species.')
            if (x@setting@distribution[[as.character(mi$species[1])]]!='binomial')
              stop('ROC requires a binomial response.')
            groups <- .evaluationPartition(mi,wtest)
            if (all(is.na(groups))) stop('No requested ROC evaluation is available.')
            lapply(which(!is.na(groups)),function(i) {
              sp <- as.character(mi$species[i])
              mo <- as.character(mi$method[i])
              id <- as.character(mi$modelID[i])
              ev <- x@models[[sp]][[mo]][[id]]@evaluation[[groups[i]]]
              .roc(ev@observed,ev@predicted)
            })
          }
)
