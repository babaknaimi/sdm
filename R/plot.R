# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update):  Dec. 2026
# Version 3.8
# Licence GPL v3
#---------------------

# Optional plots can use an installed namespace without attaching it.
.sdmOptional <- function(name) {
  isTRUE(.require(name))
}

# Only expose the plotting functions used in the expression to its evaluation.
.evalPlot <- function(x,env) {
  expr <- parse(text=x)
  calls <- setdiff(all.names(expr),all.names(expr,functions=FALSE))
  symbols <- intersect(calls,getNamespaceExports('ggplot2'))
  functions <- lapply(symbols,function(n) getExportedValue('ggplot2',n))
  names(functions) <- symbols
  eval(expr,envir=functions,enclos=env)
}
#-----
if (!isGeneric("plot")) {
  setGeneric("plot", function(x,y,...)
    standardGeneric("plot"))
}  


setMethod("plot", signature(x='sdmEvaluate'),
          function(x,y,smooth=TRUE,...) {
            if (missing(y)) y <- 'roc'
            else {
              ar <- c('roc','sensitivity','specificity','TSS','Kappa','NMI','phi','ppv','npv','ccr','mcr','or','ommission','commission','predicted.prevalence')
              y <- .pmatch(y,ar)[1]
              if (is.na(y)) stop('when x is a sdmEvaluate object, y should be a statistic to plot, the name in the y is not recognised!')
            }
            
            if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
            
            if (y == 'roc') {
              roc(x,smooth=smooth,...)
            } else {
              r <- .getEvalThresholds(x@observed,x@predicted,y)
              mx <- r[which.max(r[,2]),1]
              if (smooth) {
                rr <- try(supsmu(r[,1],r[,2],bass=0),silent=TRUE)
                if (!inherits(rr,'try-error')) {
                  r <- rr
                  rm(rr)
                }
              }
              dot <- list(...)
              ndot <- names(dot)
              dot[['x']] <- r
              
              if (!'xlab' %in% ndot) dot[['xlab']] <- 'Thresholds'
              if (!'ylab' %in% ndot) dot[['ylab']] <- y
              if (!'main' %in% ndot) dot[['main']] <-  paste('max at:',round(mx,2))
              if (!'type' %in% ndot) dot[['type']] <- 'l'
              do.call(plot,dot)
            }
          }
)
#----------------

setMethod("plot", signature(x='sdmdata'),
          function(x,y,sp=NULL,test=FALSE,col=NULL,xlab=NULL,ylab=NULL,main=NULL,xlim=NULL,
                   ylim=NULL,pch=NULL,...,interactive=FALSE,crs=NULL,target=NULL,
                   legend=TRUE,tiles=TRUE,cex=1) {
            if (missing(y)) y <- 'map'
            if (!is.numeric(cex) || length(cex)!=1 || !is.finite(cex) || cex<=0)
              stop('cex should be one positive point size.')
            if (!all(vapply(list(interactive,legend,tiles),function(z)
              is.logical(z) && length(z)==1L && !is.na(z),logical(1))))
              stop('interactive, legend and tiles should be TRUE or FALSE.')
            backdrop <- NULL
            if (inherits(y,'SpatRaster')) {
              if (nlyr(y)!=1L) stop('Select one raster layer for the map.')
              if (!is.null(target)) stop('For a raster backdrop, its CRS sets the map projection.')
              if (interactive) stop('A raster backdrop is available only on static maps.')
              backdrop <- y
              if (.knownCRS(terra::crs(y))) target <- terra::crs(y)
            } else {
              y <- match.arg(tolower(y),c('map','leaflet'))
              if (y=='leaflet') interactive <- TRUE
            }
            if (interactive && !.sdmOptional('leaflet')) {
              message('Leaflet is unavailable. Drawing a static map. Use installAll("leaflet") for interactive maps.')
              interactive <- FALSE
            }
            if (interactive) {
              if (!is.null(target)) stop('Interactive maps transform locations to longitude and latitude automatically.')
              target <- 'EPSG:4326'
            }
            spec <- .mapLayers(x,sp,test,col,pch,crs,target)
            if (interactive) return(.interactiveMap(spec,tiles,legend,cex))
            .staticMap(spec,backdrop,xlab,ylab,main,xlim,ylim,legend,cex,...)
          }
)

setMethod("plot", signature(x='.sdmCalibration'),
          function(x,y,...) {
            if (missing(y)) y <- NULL
            dot <- list(...)
            ndot <- names(dot)
            
            if (!'xlab' %in% ndot) dot[['xlab']] <- "Predicted Probability of Occurrence"
            if (!'ylab' %in% ndot) dot[['ylab']] <- "Proportion of Observed Occurrences"
            if (!'xlim' %in% ndot) dot[['xlim']] <-  c(0,1)
            if (!'ylim' %in% ndot) dot[['ylim']] <-  c(0,1)
            if (!'main' %in% ndot) dot[['main']] <- 'Calibration Plot'
            if (!'sub' %in% ndot) dot[['sub']] <- paste('statistic = ',round(x@statistic,3),sep='')
            if ('cex' %in% ndot) {
              cex <- dot[['cex']]
              w <- which(ndot == 'cex')
              dot <- dot[-w]
              ndot <- ndot[-w]
            } else cex <- 2
            
            if ('pch' %in% ndot) {
              pch <- dot[['pch']]
              w <- which(ndot == 'pch')
              dot <- dot[-w]
              ndot <- ndot[-w]
            } else pch <- 16
            
            dot[['x']] <- 2
            dot[['y']] <- 1
            do.call(plot,dot)
            abline(a=0,b=1,lty=2)
            points(x@calibration[,1:2],pch=16,cex=2)
            #legend(0.7,0.05,legend = paste('Calibration = ',round(o@statistic,3),sep=''),text.width=0.3)
          }
)
#-------


# Single fits and summaries use the same labels, limits and optional renderer.
.importancePlot <- function(x,y,gg,confidence,dot) {
  metric <- c('corTest','AUCtest')
  if (is.character(y)) y <- .pmatch(y[1],metric)
  else if (is.numeric(y) && y[1] %in% 1:2) y <- metric[y[1]]
  if (!length(y) || !is.character(y) || !y[1] %in% metric) {
    warning('Using correlation importance. Specify corTest or AUCtest.')
    y <- metric[1]
  }
  grouped <- is(x,'.varImportanceList')
  z <- if (grouped) x@varImportanceMean[[y]] else x@varImportance
  if (is.null(z) || !y %in% names(z))
    stop('AUC importance is unavailable for this selection. Use corTest.')
  value <- z[[y]]
  value[!is.finite(value)] <- NA_real_
  horiz <- if (is.null(dot$horiz)) TRUE else dot$horiz
  labels <- if (is.null(dot$names.arg)) as.character(z$variables) else dot$names.arg
  if (!length(labels)) labels <- x@variables
  interval <- grouped && confidence && all(c('lower','upper') %in% names(z))
  caption <- if (interval) attr(x,'interval')
  ok <- if (interval) is.finite(z$lower) & is.finite(z$upper) & z$lower<z$upper else FALSE
  title <- if (y=='corTest') 'Relative importance (correlation)' else 'Relative importance (AUC)'
  if (is.null(dot$col)) dot$col <- '#237E80'
  if (gg && .sdmOptional('ggplot2')) {
    df <- data.frame(variables=factor(labels,levels=unique(labels)),value=value)
    if (interval) {
      df$lower <- z$lower
      df$upper <- z$upper
    }
    colour <- dot$col
    if (is.null(dot$ylab)) dot$ylab <- title
    code <- "ggplot(df,aes(x=variables,y=value)) +
      geom_col(width=.67,fill=colour,na.rm=TRUE) +
      labs(x=dot$xlab,y=dot$ylab,title=dot$main,caption=caption) +
      theme_minimal(base_size=12) +
      theme(panel.grid.minor=element_blank(),plot.caption=element_text(colour='#456170'))"
    if (interval) code <- paste0(code," + geom_errorbar(aes(ymin=lower,ymax=upper),
       width=.24,colour='#152E46',na.rm=TRUE)")
    if (anyNA(value)) code <- paste0(code," + geom_text(data=df[is.na(value),,drop=FALSE],
       aes(y=0),label='NA',colour='#586D79',hjust=0)")
    if (horiz) code <- paste0(code," + coord_flip()")
    return(.evalPlot(code,environment()))
  }
  dot$horiz <- horiz
  dot$names.arg <- labels
  dot$height <- value
  if (is.null(dot$cex.names)) dot$cex.names <- .9
  if (is.null(dot$las)) dot$las <- if (horiz) 1 else 2
  if (is.null(dot$border)) dot$border <- NA
  if (is.null(dot$space)) dot$space <- .46
  lab <- if (horiz) 'xlab' else 'ylab'
  if (is.null(dot[[lab]])) dot[[lab]] <- title
  if (length(caption) && is.null(dot$sub)) {
    dot$sub <- caption
    if (is.null(dot$cex.sub)) dot$cex.sub <- .8
    if (is.null(dot$col.sub)) dot$col.sub <- '#456170'
  }
  lim <- if (horiz) 'xlim' else 'ylim'
  if (is.null(dot[[lim]])) {
    top <- max(c(0,value,if (any(ok)) z$upper[ok]),na.rm=TRUE)
    dot[[lim]] <- c(0,if (top>0) top*1.04 else 1)
  }
  old <- par('mar')
  on.exit(par(mar=old))
  margin <- old
  if ((horiz && dot$las %in% 1:2) || (!horiz && dot$las %in% 2:3)) {
    i <- if (horiz) 2L else 1L
    width <- max(graphics::strwidth(labels,units='inches',cex=dot$cex.names),na.rm=TRUE)
    margin[i] <- max(old[i],min(width+.38,.45*par('fin')[3-i])/(par('csi')*par('mex')))
  }
  if (length(dot$sub)) margin[1] <- max(5.5,margin[1])
  par(mar=margin)
  bar <- do.call(barplot,dot)
  if (identical(dot$plot,FALSE)) return(invisible(bar))
  if (any(ok)) {
    if (horiz) arrows(z$lower[ok],bar[ok],z$upper[ok],bar[ok],lwd=1.5,angle=90,code=3,length=.05,col='#152E46')
    else arrows(bar[ok],z$lower[ok],bar[ok],z$upper[ok],lwd=1.5,angle=90,code=3,length=.05,col='#152E46')
  }
  if (anyNA(value)) {
    at <- bar[is.na(value)]
    if (horiz) text(0,at,'NA',pos=4,col='#586D79',cex=.85)
    else text(at,0,'NA',pos=3,col='#586D79',cex=.85)
  }
  invisible(bar)
}

setMethod("plot", signature(x='.varImportance'),
          function(x,y,gg=FALSE,confidence=FALSE,...) {
            if (missing(y)) y <- 'corTest'
            .importancePlot(x,y,gg,FALSE,list(...))
          }
)
setMethod("plot", signature(x='.varImportanceList'),
          function(x,y,gg=TRUE,confidence=TRUE,...) {
            if (missing(y)) y <- 'corTest'
            .importancePlot(x,y,gg,confidence,list(...))
          }
)

# Each row represents a predictor value. Only fitted models contribute
# to pointwise spread. Refining the plotting grid adds no observations.
.curveData <- function(z,average,interval) {
  p <- as.matrix(z[,-1,drop=FALSE])
  p[!is.finite(p)] <- NA_real_
  if (!average) return(data.frame(Value=rep(z[[1]],ncol(p)),Response=as.vector(p),
      model=factor(rep(colnames(p),each=nrow(p)),levels=colnames(p))))
  n <- rowSums(is.finite(p))
  value <- rowMeans(p,na.rm=TRUE)
  value[n==0L] <- NA_real_
  out <- data.frame(Value=z[[1]],Response=value,n=n)
  if (interval) {
    bounds <- vapply(seq_len(nrow(p)),function(i) {
      if (n[i]<2L) return(c(NA_real_,NA_real_))
      stats::quantile(p[i,],c(.025,.975),na.rm=TRUE,names=FALSE,type=7)
    },numeric(2))
    out$lower <- bounds[1,]
    out$upper <- bounds[2,]
  }
  out
}

# Split the ribbon at missing values, so no interval spans an unsupported gap.
.curveRibbon <- function(z,colour) {
  i <- which(is.finite(z$lower) & is.finite(z$upper))
  if (length(i)) {
    for (j in split(i,cumsum(c(TRUE,diff(i)>1L)))) {
      if (length(j)>1L) graphics::polygon(c(z$Value[j],rev(z$Value[j])),
            c(z$lower[j],rev(z$upper[j])),border=NA,col=grDevices::adjustcolor(colour,alpha.f=.18))
    }
  }
}

.curveGG <- function(data,factor,average,interval,col,lwd,lty,ylab,xlab,main,ylim,cex.axis,cex.lab,caption) {
  df <- do.call(rbind,data)
  df$variable <- base::factor(df$variable,levels=names(data))
  if (factor) df$Value <- base::factor(df$Value,levels=unique(as.character(df$Value)))
  code <- "ggplot(df,aes(x=Value,y=Response)) +
    facet_wrap(~variable,scales='free_x') + coord_cartesian(ylim=ylim) +
    labs(x=xlab,y=ylab,title=main,caption=caption) +
    theme_minimal(base_size=12) +
    theme(axis.text=element_text(size=rel(cex.axis)),axis.title=element_text(size=rel(cex.lab)),
          panel.grid.minor=element_blank(),strip.text=element_text(face='bold',colour='#152E46'),
          strip.background=element_rect(fill='#EAF2F3',colour=NA),
          legend.position='bottom',plot.caption=element_text(colour='#456170'))"
  if (average) {
    if (factor) {
      if (interval) code <- paste0(code," + geom_errorbar(aes(ymin=lower,ymax=upper),
                                      width=.15,colour=col[1],na.rm=TRUE)")
      code <- paste0(code," + geom_point(colour=col[1],size=3,na.rm=TRUE)")
    } else {
      if (interval) {
        df$run <- cumsum(!is.finite(df$lower) | !is.finite(df$upper))
        code <- paste0(code," + geom_ribbon(aes(ymin=lower,ymax=upper,group=run),fill=col[1],
                                             alpha=.18,na.rm=TRUE)")
      }
      code <- paste0(code," + geom_line(colour=col[1],linewidth=lwd,linetype=lty,na.rm=TRUE)")
    }
  } else {
    if (factor) code <- paste0(code," + geom_point(aes(colour=model),position=position_dodge(width=.56),
                                                   size=2.5,na.rm=TRUE)")
    else code <- paste0(code," + geom_line(aes(group=model,colour=model),linewidth=lwd,linetype=lty,na.rm=TRUE)")
    code <- paste0(code," + scale_colour_manual(name='Model',values=col)")
    if (nlevels(df$model)>10L) code <- paste0(code," + guides(colour='none')")
  }
  .evalPlot(code,environment())
}

setMethod("plot", signature(x='.responseCurve'),
          function(x,y,gg=TRUE,mean=TRUE,confidence=TRUE,xlab,ylab,ylim,lty,lwd,col,cex.axis,cex.lab,main,...) {
            n <- x@variables
            if (!missing(y) && !is.null(y)) n <- intersect(y,n)
            if (!length(n)) stop('Select at least one predictor from the response curve object.')
            if (missing(ylab)) ylab <- 'Response'
            if (missing(lty)) lty <- 1
            if (missing(cex.axis)) cex.axis <- 1
            if (missing(cex.lab)) cex.lab <- 1
            if (missing(main)) main <- NULL
            gg <- gg && .sdmOptional('ggplot2')
            if (missing(lwd)) lwd <- if (gg) 1 else 2
            average <- mean || !x@multi
            interval <- average && x@multi && confidence
            nModels <- ncol(x@response[[n[1]]])-1L
            if (missing(col)) {
              col <- c('#116F76','#C3592E','#586CB6','#B34272','#8E7D21','#467C44')
              if (!average && nModels>length(col)) col <- colorRampPalette(col)(nModels)
            }
            if (!average) col <- rep_len(col,nModels)
            if (!gg && length(n)>16L) {
              warning('Only the first 16 predictors are shown. Select others by name.')
              n <- n[1:16]
            }
            data <- lapply(n,function(nn) {
              z <- .curveData(x@response[[nn]],average,interval)
              z$variable <- nn
              z
            })
            names(data) <- n
            categorical <- n %in% x@categorical
            if (missing(ylim) || is.null(ylim)) {
              vals <- unlist(lapply(data,function(z) c(z$Response,z$lower,z$upper)),use.names=FALSE)
              ylim <- if (any(is.finite(vals))) range(vals,finite=TRUE) else c(0,1)
            }
            caption <- if (interval) '2.5% and 97.5% quantiles across models'
            if (gg) {
              if (missing(xlab)) xlab <- NULL
              groups <- split(data,categorical)
              plots <- lapply(seq_along(groups),function(i) {
                .curveGG(groups[[i]],names(groups)[i]=='TRUE',average,interval,col,lwd,lty,
                         ylab,xlab,if (i==1L) main,ylim,cex.axis,cex.lab,if (i==length(groups)) caption)
              })
              if (length(plots)==1L) return(plots[[1]])
              if (.sdmOptional('gridExtra'))
                return(.eval("gridExtra::grid.arrange(grobs=plots,ncol=1)",environment()))
              return(plots)
            }

            # Keep the caller's graphics settings, including an existing
            # multi-panel layout when only one variable was selected.
            np <- length(n)
            old <- par(c(if (np>1L) 'mfrow','mar','oma','cex','mex','mgp','las'))
            on.exit(par(old))
            if (np>1L) {
              nc <- ceiling(sqrt(np))
              par(mfrow=c(ceiling(np/nc),nc))
            }
            key <- !average && nModels<=6L
            par(mar=c(3.3,4.2,1.3,1),oma=c(if (interval || key) 1.65 else 0,0,
              if (length(main)) 2.2 else 0,0),mgp=c(2.35,.65,0),las=1)
            for (j in seq_along(n)) {
              z <- data[[j]]
              xv <- z$Value
              if (categorical[j]) {
                lev <- unique(as.character(xv))
                xv <- match(xv,lev)
              }
              xl <- if (missing(xlab)) n[j] else rep_len(xlab,np)[j]
              xlim <- if (categorical[j]) c(.5,length(lev)+.5) else range(xv)
              args <- list(...)
              defaults <- list(xlim=xlim,bty='n',col.axis='#354E60',col.lab='#172F42')
              for (k in setdiff(names(defaults),names(args))) args[[k]] <- defaults[[k]]
              labels <- !identical(args$xaxt,'n') && !identical(args$axes,FALSE)
              if (categorical[j]) args$xaxt <- 'n'
              args$type <- 'n'
              do.call(graphics::plot.default,c(list(x=xv,y=z$Response,ylim=ylim,
                xlab=xl,ylab=ylab,cex.axis=cex.axis,cex.lab=cex.lab),args))
              abline(h=graphics::axTicks(2),col='#E2EAEE',lwd=.8)
              if (categorical[j]) {
                if (labels) axis(1,at=seq_along(lev),labels=lev,tick=FALSE,col.axis=args$col.axis,cex.axis=cex.axis)
                if (interval) segments(xv,z$lower,xv,z$upper,col=col[1],lwd=lwd)
                if (!average) xv <- xv+seq(-.25,.25,length.out=nModels)[as.integer(z$model)]
                points(xv,z$Response,pch=19,cex=1.25,col=if (average) col[1] else col[as.integer(z$model)])
              } else if (average) {
                if (interval) .curveRibbon(z,col[1])
                lines(xv,z$Response,col=col[1],lwd=lwd,lty=lty)
              } else {
                for (i in seq_len(nModels)) {
                  k <- as.integer(z$model)==i
                  lines(xv[k],z$Response[k],col=col[i],lwd=lwd,lty=lty)
                }
              }
              if (!any(is.finite(z$Response))) graphics::mtext('No finite predictions',side=3,cex=.8)
            }
            if (length(main)) graphics::mtext(main,side=3,outer=TRUE,font=2,line=.3,col='#172F42')
            if (interval) graphics::mtext(caption,side=1,outer=TRUE,cex=.78,col='#456170')
            if (key) {
              labs <- levels(data[[1]]$model)
              if (max(graphics::strwidth(labs,units='inches',cex=.86))*nModels>par('din')[1])
                labs <- sub('^.*_ID-','ID ',labs)
              graphics::mtext(labs,side=1,outer=TRUE,cex=.78,font=2,
                              at=(seq_len(nModels)-.5)/nModels,col=col,adj=.5)
            }
            invisible(NULL)
          }
)

#--------
setMethod("plot", signature(x='.nicheRaster'),
          function(x,y=NULL,gg=TRUE,rnd=1,xlab,ylab,col,cex.axis,cex.lab,main,...) {
            if (missing(gg)) gg <- .sdmOptional('ggplot2')
            else if (gg && !.sdmOptional('ggplot2')) gg <- FALSE
            
            if (missing(xlab)) xlab <- x@names[1]
            if (missing(ylab)) ylab <- x@names[2]
            
            if (missing(col)) col <- c('darkred','red','yellow','green','darkgreen','darkblue')
            
            if (missing(cex.axis)) cex.axis <- 0.8
            if (missing(cex.lab)) cex.lab <- 1
            
            if (missing(rnd)) rnd <- 1
            
            if (missing(main)) main <- paste0('Ecological Niche described by: ',x@names[1],' - ',x@names[2])
            
            .lab1 <- round(as.vector(seq(x@scaleParams[1,1], x@scaleParams[2,1], length.out = 6)),rnd)
            .lab2 <- round(as.vector(seq(x@scaleParams[1,2], x@scaleParams[2,2], length.out = 6)),rnd)
            #--------
            if (gg) {
              drc <- as.data.frame(x@nicheRaster,xy=TRUE)
              p1 <- "ggplot(drc,aes(x=x,y=y,fill=niche)) +geom_raster() + coord_quickmap() + 
                    scale_y_continuous(breaks=seq(0, 1, length.out = 6),name = ylab,labels=.lab2) + scale_x_continuous(breaks=seq(0, 1, length.out = 6),name = xlab,labels=.lab1) + ggtitle(main) +
                    scale_fill_gradientn(colours=col,na.value='white') + theme_bw() +
                    theme(axis.text=element_text(size=rel(cex.axis)),axis.title=element_text(size=rel(cex.lab)),plot.title = element_text(hjust = 0.5))"
              p1 <- .evalPlot(p1,env=environment())
              return(p1)
            } else {
              if (length(col) < 10) col <- colorRampPalette(col)(100)
              
              plot(x@nicheRaster,col=col,xaxt='n',yaxt='n',xlab=xlab,ylab=ylab,main=main,cex.axis=cex.axis,cex.lab=cex.lab,...)
              
              axis(1, at=seq(0, 1, length.out = 6), labels = FALSE)
              text(seq(0, 1, length.out = 6),par("usr")[3] - 0.05, labels = .lab1, srt = 0, pos = 1, xpd = TRUE,cex=cex.axis)
              
              axis(2, at=seq(0, 1, length.out = 6), labels = FALSE)
              text(par("usr")[1]-0.1,seq(0, 1, length.out = 6)+0.05, labels = .lab2, srt = 0, pos = 1, xpd = TRUE,cex=cex.axis)
            }
          }
)
#----
setMethod("plot", signature(x='.nicheSpatRaster'),
          function(x,y=NULL,gg=TRUE,rnd=1,xlab,ylab,col,cex.axis,cex.lab,main,...) {
            if (missing(gg)) gg <- .sdmOptional('ggplot2')
            else if (gg && !.sdmOptional('ggplot2')) gg <- FALSE
            
            if (missing(xlab)) xlab <- x@names[1]
            if (missing(ylab)) ylab <- x@names[2]
            
            if (missing(col)) col <- c('darkred','red','yellow','green','darkgreen','darkblue')
            
            if (missing(cex.axis)) cex.axis <- 0.8
            if (missing(cex.lab)) cex.lab <- 1
            
            if (missing(rnd)) rnd <- 1
            
            if (missing(main)) main <- paste0('Ecological Niche described by: ',x@names[1],' - ',x@names[2])
            
            .lab1 <- round(as.vector(seq(x@scaleParams[1,1], x@scaleParams[2,1], length.out = 6)),rnd)
            .lab2 <- round(as.vector(seq(x@scaleParams[1,2], x@scaleParams[2,2], length.out = 6)),rnd)
            #--------
            if (gg) {
              drc <- as.data.frame(x@nicheRaster,xy=TRUE,na.rm=FALSE)
              p1 <- "ggplot(drc,aes(x=x,y=y,fill=niche)) +geom_raster() + coord_quickmap() + 
                    scale_y_continuous(breaks=seq(0, 1, length.out = 6),name = ylab,labels=.lab2) + scale_x_continuous(breaks=seq(0, 1, length.out = 6),name = xlab,labels=.lab1) + ggtitle(main) +
                    scale_fill_gradientn(colours=col,na.value='white') + theme_bw() +
                    theme(axis.text=element_text(size=rel(cex.axis)),axis.title=element_text(size=rel(cex.lab)),plot.title = element_text(hjust = 0.5))"
              p1 <- .evalPlot(p1,env=environment())
              return(p1)
            } else {
              if (length(col) < 10) col <- colorRampPalette(col)(100)
              
              plot(x@nicheRaster,col=col,xaxt='n',yaxt='n',xlab=xlab,ylab=ylab,main=main,cex.axis=cex.axis,cex.lab=cex.lab,...)
              
              axis(1, at=seq(0, 1, length.out = 6), labels = FALSE)
              text(seq(0, 1, length.out = 6),par("usr")[3] - 0.05, labels = .lab1, srt = 0, pos = 1, xpd = TRUE,cex=cex.axis)
              
              axis(2, at=seq(0, 1, length.out = 6), labels = FALSE)
              text(par("usr")[1]-0.1,seq(0, 1, length.out = 6)+0.05, labels = .lab2, srt = 0, pos = 1, xpd = TRUE,cex=cex.axis)
            }
          }
)

#--------
if (!isGeneric("boxplot")) {
  setGeneric("boxplot", function(x, ...)
    standardGeneric("boxplot"))
}	


setMethod('boxplot', signature(x='sdmEvaluate'), 
          function(x,notch = FALSE,col='#DDE9EB',names,...) {
            
            p <- x@predicted
            x <- x@observed
            
            w <- which(!is.na(p))
            p <- p[w]; x <- x[w]
            w <- which(!is.na(x))
            p <- p[w]; x <- x[w]
            
            w1 <- which(x == 1)
            w2 <- which(x == 0)
            
            if (length(w1) > 0) {
              if (length(w2) > 0) {
                if (missing(names)) names <- c('Absence','Presence')
                boxplot(p[w2],p[w1],notch=notch,names=names,col=col,...)
              } else {
                if (missing(names)) names <-'Absence'
                boxplot(p[w2],notch=notch,col=col,...)
              }
            } else {
              if (length(w2) > 0) {
                if (missing(names)) names <- 'Presence'
                boxplot(p[w1],notch=notch,names=names,col=col,...)
              }
            }
          }
)
