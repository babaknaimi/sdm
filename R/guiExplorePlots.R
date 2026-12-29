# Data explorer matrices, paired plots and linked views
# Date (last update): Dec. 2026
# Version 1.2
# Licence GPL v3
#--------

.guiExploreCols <- c('#00766F','#C04D24','#637BB0','#965A97','#A47819',
                     '#4A6A45','#456879','#AD4568','#71533A','#715DC2')

.guiExploreKey <- function(z) {
  g <- z$group
  if (is.null(g)) {
    g <- z$y
    if (is.numeric(g) && length(unique(g))>5L) g <- cut(g,4,include.lowest=TRUE,dig.lab=4)
  }
  g <- droplevels(factor(g))
  n <- levels(g)
  if (length(n)>10L) stop('Select up to ten group levels for the colour key.')
  i <- seq_along(n)
  if (isTRUE(z$occurrence) && is.factor(z$y) && is.null(z$group)) i <- match(n,levels(z$y))
  col <- .guiExploreCols[i]
  pch <- c(16,17,15,18,3,8,1,2,0,5)[i]
  list(group=as.character(g),labels=n,col=col,pch=pch,
       colors=col[as.integer(g)],marks=pch[as.integer(g)])
}

# Deterministic display samples only. All calculations, brushes and exports
# use the underlying rows, even when only some points can be drawn.
.guiShow <- function(i,n) {
  if (length(i)<=n) i else i[round(seq(1,length(i),length.out=n))]
}

.guiUnit <- function(v) {
  if (!is.numeric(v)) {
    f <- droplevels(factor(v))
    return((as.integer(f)-.5)/max(1,nlevels(f)))
  }
  v[!is.finite(v)] <- NA_real_
  if (all(is.na(v))) return(v)
  lim <- range(v,na.rm=TRUE)
  if (!diff(lim)) return(ifelse(is.na(v),NA_real_,.5))
  (v-lim[1])/diff(lim)
}

.guiShort <- function(x,n=16L) {
  ifelse(nchar(x)>n,paste0(substr(x,1,n-2L),'..'),x)
}

# One plotting region makes every cell addressable with a single Shiny
# click, including when a device is resized. Do not reset the device margins
# before renderPlot has recorded the coordinate system.
.guiMatrixBase <- function(d,key,method='pearson',responses=NULL,selected=NULL) {
  nr <- if (is.null(responses)) ncol(d) else length(responses)
  nc <- ncol(d)
  if (!nr || !nc || nr>8 || nc>8) stop('Display one to eight rows and columns.')
  w <- if (is.null(responses)) d else responses
  vx <- lapply(d,.guiUnit)
  vy <- if (is.null(responses)) vx else lapply(w,.guiUnit)
  palette <- colorRampPalette(c('#BD4F26','#F9E4D6','#F2F6F5','#CDEDE6','#067267'))(101)
  par(mar=c(.3,.3,.3,.3),xaxs='i',yaxs='i',family='sans')
  graphics::plot.new()
  left <- min(1.05,.26*nc)
  graphics::plot.window(xlim=c(-left,nc+.22),ylim=c(-.2,nr+.27))
  size <- min(.92,max(.55,par('pin')[1]*.6/nc))
  cap <- max(5L,min(24L,floor(par('pin')[1]*10/(nc*size))))
  text(seq_len(nc)-.5,nr+.13,.guiShort(names(d),cap),font=2,cex=size,col='#274B50')
  labels <- .guiShort(names(w),min(cap,14))
  labsize <- min(size,.84/max(.01,graphics::strwidth(labels,units='inches',font=2))*par('pin')[2]/(nr+.47))
  for (i in seq_len(nr)) text(nc+.1,nr-i+.5,labels[i],srt=-90,font=2,cex=labsize,col='#274B50')
  null <- is.null(responses)
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    a <- j-1
    b <- nr-i
    x <- d[[j]]
    y <- w[[i]]
    u <- vx[[j]]
    v <- vy[[i]]
    ok <- is.finite(u) & is.finite(v)
    n <- sum(ok)
    num <- is.numeric(x) && is.numeric(y)
    upper <- null && i<j && num
    r <- if (upper && n) .guiCor(x,y,method) else NA_real_
    fill <- if (is.finite(r)) palette[round(50*r)+51L] else if (null && i==j) '#EDF4F2' else '#FBFCFC'
    graphics::rect(a+.018,b+.018,a+.982,b+.982,col=fill,border='#D7E3E1')
    if (!n) {
      text(a+.5,b+.5,'No data',cex=size*.8,col='#617778')
    } else if (null && i==j) {
      h <- if (is.numeric(x)) tabulate(pmin(16L,1L+floor(16*u[ok])),nbins=16L) else table(u[ok])
      k <- seq_along(h)
      if (length(k)>40L) text(a+.5,b+.5,paste(length(k),'levels'),cex=size*.8)
      else graphics::rect(a+.07+.86*(k-1)/length(k),b+.09,a+.07+.86*(k-.08)/length(k),
                          b+.09+.8*h/max(h),border=NA,col='#398F86')
    } else if (upper) {
      clr <- if (is.finite(r) && abs(r)>.75) 'white' else '#163F46'
      text(a+.5,b+.6,if (is.finite(r)) sprintf('%+.2f',r) else 'NA',font=2,cex=size*1.27,col=clr)
      text(a+.5,b+.33,paste0('n = ',n),cex=size*.8,col=clr)
    } else if (!is.numeric(x) && !is.numeric(y)) {
      if (length(unique(u[ok]))>24L || length(unique(v[ok]))>24L) {
        text(a+.5,b+.5,'Many levels',cex=size*.7)
        next
      }
      h <- table(u[ok],v[ok])
      # Keep category positions even when a complete-case subset misses a level.
      ix <- which(h>0,arr.ind=TRUE)
      xx <- as.numeric(rownames(h))[ix[,1]]
      yy <- as.numeric(colnames(h))[ix[,2]]
      clr <- '#35778F'
      if (!null) {
        codes <- as.integer(y[match(sort(unique(v[ok])),v)])
        clr <- .guiExploreCols[1+(codes[ix[,2]]-1)%%10]
      }
      points(a+.08+.84*xx,b+.08+.84*yy,cex=pmin(3,10/max(dim(h)))*size*sqrt(h[ix]/max(h)),
             pch=16,col=clr)
    } else {
      take <- .guiShow(which(ok),1250L)
      col <- if (null) key$colors[take] else rep('#087A73',length(take))
      if (!null && !is.numeric(y)) col <- .guiExploreCols[1+(as.integer(y[take])-1)%%10]
      if (!is.null(selected)) col[!selected[take]] <- '#C7D3D0'
      center <- if (!is.numeric(x)) u else v
      if (!num) {
        # Offsets are for display only. Category means are never calculated from codes.
        jitter <- ((seq_along(take)*.618034)%%1-.5)*.54
        if (!is.numeric(x)) u[take] <- u[take]+jitter/length(unique(u[is.finite(u)]))
        if (!is.numeric(y)) v[take] <- v[take]+jitter/length(unique(v[is.finite(v)]))
      }
      points(a+.08+.84*u[take],b+.08+.84*v[take],pch=16,cex=.55*size,
             col=grDevices::adjustcolor(col,alpha.f=.55))
      if (num && sum(ok)>5L && length(unique(u[take]))>2L) {
        z <- stats::lowess(u[take],v[take],iter=0)
        lines(a+.08+.84*z$x,b+.08+.84*pmin(1,pmax(0,z$y)),col='#173B43',lwd=1.5)
      } else if (!num) {
        cat <- center
        val <- if (is.numeric(x)) u else v
        lev <- unique(cat[ok])
        if (length(lev)<=24L) for (k in lev) {
          q <- .08+.84*quantile(val[ok & cat==k],c(.25,.5,.75),names=FALSE)
          pos <- .08+.84*k
          if (is.numeric(x)) {
            segments(a+q[1],b+pos,a+q[3],b+pos,col='#173B43',lwd=2)
            points(a+q[2],b+pos,pch=21,bg='white',cex=.63*size)
          } else {
            segments(a+pos,b+q[1],a+pos,b+q[3],col='#173B43',lwd=2)
            points(a+pos,b+q[2],pch=21,bg='white',cex=.63*size)
          }
        }
      }
    }
  }
  # Label the original scales outside the cells. In particular, a row
  # must distinguish recorded zeros from background without relying on colour.
  ticks <- function(v) {
    if (is.numeric(v)) {
      v <- v[is.finite(v)]
      if (!length(v)) return(NULL)
      limits <- unique(range(v))
      return(list(at=if (length(limits)==1L) .5 else c(.08,.92),
                  lab=format(signif(limits,4),trim=TRUE)))
    }
    lab <- levels(droplevels(factor(v)))
    k <- length(lab)
    if (!k || k>24L) return(NULL)
    list(at=.08+.84*(seq_len(k)-.5)/k,lab=lab)
  }
  for (i in seq_len(nr)) {
    if (null && i==1L) next  # The top left panel is a histogram.
    t <- ticks(w[[i]])
    if (is.null(t)) next
    labels <- .guiShort(t$lab,16L)
    k <- min(.8*size,(left-.06)/max(.01,graphics::strwidth(labels)),
             .72/length(labels)/graphics::strheight('M'))
    if (k>.32) text(-.04,nr-i+t$at,labels,adj=1,cex=k,col='#365659')
  }
  for (j in seq_len(nc)) {
    t <- ticks(d[[j]])
    if (is.null(t)) next
    labels <- .guiShort(t$lab,12L)
    k <- min(.8*size,.8/length(labels)/max(.01,graphics::strwidth(labels)))
    adj <- if (is.numeric(d[[j]]) && length(labels)==2L) c(0,1) else rep(.5,length(labels))
    if (k>.32) for (a in seq_along(labels))
      text(j-1+t$at[a],-.08,labels[a],adj=adj[a],cex=k,col='#365659')
  }
  invisible(NULL)
}

.guiMatrixCell <- function(click,columns,rows=columns) {
  j <- floor(click$x)+1L
  i <- length(rows)-floor(click$y)
  if (!length(i) || !length(j) || !i %in% seq_along(rows) || !j %in% seq_along(columns)) return(NULL)
  c(columns[j],rows[i])
}

# A single point per record would hide all but the last group in a cell.
# Bars are centred on the original integer category coordinates for brushing.
.guiCategoryPlot <- function(p,key,selected) {
  nx <- length(p$xlevels)
  ny <- length(p$ylevels)
  bin <- p$x+(p$y-1L)*nx
  total <- tabulate(bin,nbins=nx*ny)
  if (is.null(selected)) selected <- rep(TRUE,length(bin))
  n <- vapply(key$labels,function(g) tabulate(bin[selected & key$group==g],nbins=nx*ny),
              integer(nx*ny))
  n <- matrix(n,nrow=nx*ny)
  scale <- .76/max(1,total)
  for (i in which(total>0)) {
    x <- 1+(i-1)%%nx
    y <- 1+(i-1)%/%nx
    left <- x-.5*scale*total[i]
    graphics::rect(left,y-.14,2*x-left,y+.14,col='#CFDBDB',border=NA)
    for (j in which(n[i,]>0)) {
      right <- left+scale*n[i,j]
      graphics::rect(left,y-.14,right,y+.14,col=key$col[j],border=NA)
      left <- right
    }
    if (nx<=10L && ny<=9L) text(x,y+.27,sum(n[i,]),cex=.65,col='#23434B')
  }
}

.guiScatterPlot <- function(p,key,selected=NULL,trend='none',map=FALSE) {
  axisRange <- function(v,lab) {
    if (length(lab)) return(c(.5,length(lab)+.5))
    if (!any(is.finite(v))) stop('No finite coordinates.')
    .mapLimits(v[is.finite(v)])
  }
  xlim <- axisRange(p$x,p$xlevels)
  ylim <- axisRange(p$y,p$ylevels)
  par(mar=c(if (length(p$xlevels)>4L) 6 else 4.3,if (map || length(p$ylevels)) 5.8 else 4.7,.8,.9),
      mgp=c(2.8,.65,0),bty='l',las=1,
      xaxs='i',yaxs='i',col.axis='#42626B',col.lab='#183C40',cex.axis=.78)
  graphics::plot.new()
  graphics::plot.window(xlim,ylim,asp=if (map) 1 else NA_real_)
  at <- function(side,labels) {
    if (length(labels)) axis(side,seq_along(labels),.guiShort(labels,9),las=if (side==1 && length(labels)>4) 2 else 1)
    else axis(side)
  }
  graphics::grid(col='#E4ECEB',lty=1)
  at(1,p$xlevels)
  at(2,p$ylevels)
  graphics::title(xlab=p$xlab,line=if (length(p$xlevels)>4L) 4.6 else 2.6,las=0)
  graphics::title(ylab=p$ylab,line=if (map || length(p$ylevels)) 4.3 else 2.8,las=0)
  if (length(p$xlevels) && length(p$ylevels))
    return(invisible(.guiCategoryPlot(p,key,selected)))
  ok <- is.finite(p$x) & is.finite(p$y)
  k <- .guiShow(which(ok),12000L)
  if (!is.null(selected)) {
    points(p$x[k],p$y[k],pch=16,cex=.57,col='#B1C1BF80')
    k <- .guiShow(which(selected & ok),12000L)
  }
  if (length(k)) points(p$x[k],p$y[k],pch=key$marks[k],cex=.83,
                        col=grDevices::adjustcolor(key$colors[k],alpha.f=.79))
  if (!map && !length(p$xlevels) && !length(p$ylevels) && trend!='none') {
    fit <- function(i,col,lty) {
      a <- p$x[i]
      b <- p$y[i]
      if (length(a)<3L || !diff(range(a))) return(NULL)
      if (trend=='smooth') {
        k <- .guiShow(seq_along(a),5000L)
        lines(stats::lowess(a[k],b[k],iter=0),lwd=2,col=col,lty=lty)
      } else {
        z <- stats::lm.fit(cbind(1,a),b)$coefficients
        lines(range(a),z[1]+z[2]*range(a),lwd=2,col=col,lty=lty)
      }
    }
    fit(which(ok),'#173B43',2)
    if (length(key$labels)>1L) for (i in seq_along(key$labels))
      fit(which(ok & key$group==key$labels[i]),key$col[i],1)
  }
  invisible(NULL)
}
# The base matrix supports clicks, long tables and sparse category levels.
# Statistics always use the available pairs, regardless of display limits.
.guiMatrixEngine <- function(d,responses=NULL,engine='auto') {
  engine <- match.arg(tolower(engine),c('auto','base','ggally'))
  if (engine=='base' || nrow(d)<2L || nrow(d)>8000L ||
      (is.null(responses) && ncol(d)<2L) ||
      !.sdmOptional('GGally') || !.sdmOptional('ggplot2')) return('base')
  full <- c(as.list(d),as.list(responses))
  for (v in full) {
    valid <- v[.guiValid(v)]
    if (length(valid)<2L || (!is.numeric(v) && length(unique(valid))>12L)) return('base')
  }
  'GGally'
}

.guiMatrixPlot <- function(d,key=NULL,method='pearson',responses=NULL,selected=NULL,engine='auto') {
  if (!is.data.frame(d) || !nrow(d) || !ncol(d) || ncol(d)>8L ||
      (!is.null(responses) && (!length(responses) || length(responses)>8L ||
         any(lengths(responses)!=nrow(d)))))
    stop('Select one to eight predictors and matching records for each response.')
  method <- match.arg(method,c('pearson','spearman'))
  if (!is.null(responses)) responses <- lapply(responses,function(y)
    if (is.numeric(y) || is.factor(y)) y else factor(y))
  if (is.null(key)) key <- list(colors=rep(.guiExploreCols[1],nrow(d)))
  if (length(key$colors)!=nrow(d) || (!is.null(selected) && length(selected)!=nrow(d)))
    stop('The group key and selection must match the plotted records.')
  use <- .guiMatrixEngine(d,responses,engine)
  if (use=='GGally') {
    ok <- tryCatch({
      .guiGGMatrix(d,key,method,responses,selected)
      TRUE
    },error=function(e) FALSE)
    if (ok) return(invisible(use))
  }
  .guiMatrixBase(d,key,method,responses,selected)
  invisible('base')
}

# Keep the optional code in a fixed expression. Labels, data and settings
# enter as values, never as fragments of R code.
.guiGGMatrix <- function(d,key,method,responses,selected) {
  draw <- .eval("function(d,key,method,responses,selected) {
    prepare <- function(x) {
      # Keep the original presence / recorded zero / background color codes.
      if (is.factor(x) && identical(levels(x),c('Presence','Recorded zero','Background'))) return(x)
      if (!is.numeric(x)) return(droplevels(factor(x)))
      x[!is.finite(x)] <- NA_real_
      x
    }
    xy <- function(data,mapping) {
      x <- GGally::eval_data_col(data,mapping$x)
      y <- GGally::eval_data_col(data,mapping$y)
      ok <- !is.na(x) & !is.na(y)
      data.frame(x=x[ok],y=y[ok],col=ink[ok])
    }
    ink <- key$colors
    if (!is.null(selected)) ink[!selected] <- '#C7D3D0'
    duo <- !is.null(responses)
    count <- max(ncol(d),length(responses))
    size <- if (count<=4L) 10 else 8
    empty <- function(...) GGally::ggally_text('No data',mapping=NULL,colour='#617778')
    scatter <- function(data,mapping,...) {
      z <- xy(data,mapping)
      if (!nrow(z)) return(empty())
      k <- .guiShow(seq_len(nrow(z)),1250L)
      z <- z[k,,drop=FALSE]
      g <- ggplot2::ggplot(z,ggplot2::aes(x=x,y=y))+
        ggplot2::geom_point(colour=z$col,alpha=.5,size=.8)
      if (nrow(z)>5L && length(unique(z$x))>2L) {
        fit <- as.data.frame(stats::lowess(z$x,z$y,iter=0))
        g <- g+ggplot2::geom_line(data=fit,colour='#163F46')
      }
      g
    }
    upper <- function(data,mapping,...) {
      z <- xy(data,mapping)
      r <- .guiCor(z$x,z$y,method)
      label <- if (is.finite(r)) sprintf('%+.2f',r) else 'NA'
      GGally::ggally_text(paste(label,paste('n =',nrow(z)),sep='\\n'),
        mapping=NULL,colour=if (is.finite(r) && r<0) '#AF461D' else '#00675D',
        size=size*.38,lineheight=1.2,fontface='bold')
    }
    mixed <- function(data,mapping,...) {
      z <- xy(data,mapping)
      if (!nrow(z)) return(empty())
      k <- .guiShow(seq_len(nrow(z)),1250L)
      if (duo && is.factor(z$y)) z$col <- .guiExploreCols[1L+(as.integer(z$y)-1L)%%10L]
      ggplot2::ggplot(z,ggplot2::aes(x=x,y=y))+
        ggplot2::geom_boxplot(outlier.shape=NA,fill='#D6E8E6',colour='#345D60',width=.6)+
        ggplot2::geom_point(data=z[k,,drop=FALSE],colour=z$col[k],alpha=.45,size=.75,
          position=ggplot2::position_jitter(width=if (is.factor(z$x)) .13 else 0,
            height=if (is.factor(z$y)) .13 else 0,seed=1L))
    }
    bubbles <- function(data,mapping,...) {
      z <- xy(data,mapping)
      if (!nrow(z)) return(empty())
      g <- ggplot2::ggplot(z,ggplot2::aes(x=x,y=y))
      if (duo) g <- g+ggplot2::geom_count(ggplot2::aes(colour=y))+
        ggplot2::scale_colour_manual(values=stats::setNames(rep_len(.guiExploreCols,nlevels(z$y)),levels(z$y)))
      else g <- g+ggplot2::geom_count(colour='#35778F')
      g+ggplot2::scale_size_area(max_size=if (count<=4L) 6 else 3.5)
    }
    if (!duo) {
      d[] <- lapply(d,prepare)
      g <- GGally::ggpairs(d,progress=FALSE,showStrips=FALSE,
        upper=list(continuous=upper,combo=mixed,discrete=bubbles,na=empty),
        lower=list(continuous=scatter,combo=mixed,discrete=bubbles,na=empty),
        diag=list(continuous=GGally::wrap('barDiag',bins=16,fill='#21877E',colour='white',na.rm=TRUE),
                  discrete=GGally::wrap('barDiag',fill='#21877E',na.rm=TRUE)))
    } else {
      v <- as.data.frame(lapply(c(as.list(d),as.list(responses)),prepare),optional=TRUE)
      g <- GGally::ggduo(v,columnsX=seq_along(d),columnsY=ncol(d)+seq_along(responses),
        types=list(continuous=scatter,comboVertical=mixed,comboHorizontal=mixed,discrete=bubbles,na=empty),
        progress=FALSE,showStrips=FALSE)
    }
    g <- g+ggplot2::theme_minimal(base_size=size)+
      ggplot2::theme(legend.position='none',panel.grid.minor=ggplot2::element_blank(),
        panel.grid.major=ggplot2::element_line(colour='#E2ECEB'),
        axis.text=ggplot2::element_text(colour='#365659'),
        strip.text=ggplot2::element_text(face='bold',colour='#173B43',size=size),
        strip.background=ggplot2::element_rect(fill='#E4F1EE',colour=NA))
    print(g)
  }",environment())
  draw(d,key,method,responses,selected)
}

.guiCorEngine <- function(z,engine='auto') {
  engine <- match.arg(tolower(engine),c('auto','base','corrplot'))
  if (engine!='base' && nrow(z)>1L && any(is.finite(z)) && .sdmOptional('corrplot')) 'corrplot' else 'base'
}

.guiCorPlot <- function(z,style='circle',engine='auto',numbers=TRUE) {
  style <- match.arg(style,c('circle','square','color'))
  if (!is.matrix(z) || !is.numeric(z) || !nrow(z) || nrow(z)!=ncol(z))
    stop('Expected a square correlation matrix.')
  n <- nrow(z)
  at <- seq_len(n)
  if (is.null(colnames(z))) colnames(z) <- if (is.null(rownames(z))) as.character(at) else rownames(z)
  if (is.null(rownames(z))) rownames(z) <- colnames(z)
  z[!is.finite(z)] <- NA_real_
  use <- .guiCorEngine(z,engine)
  width <- min(par('din'))
  size <- min(.96,max(.35,2.8*width/(n+2)))
  digits <- min(.95,1.05*width/(n+2))
  show <- isTRUE(numbers) && digits>=.42
  pal <- if (show) c('#EC976F','#F9D8C6','#F4F7F6','#B1E4D9','#50B4A7') else
    c('#AB4523','#F4BF9F','#F4F7F6','#83CFBE','#006860')
  colors <- colorRampPalette(pal)(201)
  ink <- '#162F36'
  border <- '#DAE4E4'
  if (use=='corrplot') {
    ok <- tryCatch({
      draw <- .eval("function(z,style,colors,border,ink,size,show,digits) {
        corrplot::corrplot(z,method=style,col=colors,addgrid.col=border,tl.col=ink,
          tl.cex=size,tl.srt=45,cl.cex=.8,cl.length=5,na.label='-',na.label.col='#536B73',
          addCoef.col=if (show) ink else NULL,number.cex=digits,number.digits=2)
      }",environment())
      draw(z,style,colors,border,ink,size,show,digits)
      TRUE
    },error=function(e) FALSE)
    if (ok) return(invisible(use))
  }
  old <- par(mar=c(.4,.4,.4,.4),xaxs='i',yaxs='i',family='sans')
  on.exit(par(old))
  graphics::plot.new()
  labels <- .guiShort(colnames(z),16L)
  rows <- .guiShort(rownames(z),16L)
  unit <- min(par('pin'))/(n+1)
  gap <- min(.63*n,max(graphics::strwidth(c(labels,rows),units='inches',cex=size,font=2))/unit*1.5)
  bar <- max(.24,.044*n)
  graphics::plot.window(c(.36-gap,n+.7+bar+max(.65,.16*n)),c(.4,n+.8+gap*.75),asp=1)
  text(at,n+.61,labels,adj=c(0,.5),cex=size,font=2,col=ink,srt=45)
  text(.4,rev(at),rows,adj=1,cex=size,font=2,col=ink)
  x <- rep(at,each=n)
  y <- rep(rev(at),n)
  v <- as.vector(z)
  good <- is.finite(v)
  fill <- colors[101L+round(100*v)]
  graphics::rect(x-.5,y-.5,x+.5,y+.5,col=if (style=='color') fill else 'white',border=border)
  k <- good & v!=0
  r <- .44*sqrt(abs(v))
  if (style=='circle' && any(k))
    graphics::symbols(x[k],y[k],circles=r[k],inches=FALSE,add=TRUE,bg=fill[k],fg=NA)
  if (style=='square' && any(k))
    graphics::rect(x[k]-r[k],y[k]-r[k],x[k]+r[k],y[k]+r[k],col=fill[k],border=NA)
  if (show && any(good))
    text(x[good],y[good],sprintf('%.2f',round(v[good],2)+0),font=2,cex=digits,col=ink)
  if (any(!good)) text(x[!good],y[!good],'-',cex=size,col='#536B73')
  tick <- seq(.5,n+.5,length.out=length(colors)+1L)
  graphics::rect(n+.7,tick[-length(tick)],n+.7+bar,tick[-1],col=colors,border=NA)
  text(n+.75+bar,seq(.5,n+.5,length.out=5L),seq(-1,1,.5),adj=0,cex=.78,col=ink)
  invisible('base')
}
