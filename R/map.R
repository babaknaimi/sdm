# Spatial displays for sdmdata
# Date (last update): Dec. 2026
# Version 1.1
# Licence GPL v3
#---------

# Use record IDs rather than assuming that selected rows share coordinate order.
.mapRecords <- function(x,sp,test=FALSE) {
  if (is.null(x@info) || is.null(x@info@coords)) stop('Mapping requires coordinates in sdmData().')
  if (is.null(sp)) sp <- x@species.names
  if (is.numeric(sp)) {
    if (!all(sp %in% seq_along(x@species.names))) stop('Unknown species index.')
    sp <- x@species.names[sp]
  }
  if (!is.character(sp) || !length(sp) || !all(sp %in% x@species.names))
    stop('Select species by name or index.')
  if (!is.logical(test) || length(test)!=1L || is.na(test)) stop('test should be TRUE or FALSE.')
  if (test && !length(x@groups$training@indices$test)) stop('No independent test records.')
  xy <- x@info@coords
  sp <- unique(sp)
  out <- lapply(sp,function(s) {
    r <- .getSpeciesRecords(x,sp=s,grp=if (test) 'training:test')
    i <- match(r$rID,xy[,1])
    ok <- !is.na(r[[s]]) & is.finite(xy[i,2]) & is.finite(xy[i,3])
    if (!any(ok)) stop('No complete spatial records for ',s,'.')
    r <- r[ok,,drop=FALSE]
    i <- i[ok]
    a <- x@species[[s]]
    z <- r[[s]]
    kind <- if (!is.null(a@abundance)) 'Abundance' else if (!is.null(.getNumericalRecords(a)))
      'Numeric' else if (!is.null(a@Multinomial)) 'Category' else 'Occurrence'
    if (kind=='Occurrence') {
      bg <- attr(a,'backgroundIDs',exact=TRUE)
      if (is.null(bg)) bg <- a@background
      z <- ifelse(r$rID %in% bg,'Background',ifelse(z==1,'Presence','Absence'))
    }
    data.frame(rID=r$rID,x=xy[i,2],y=xy[i,3],value=z,kind=kind,stringsAsFactors=FALSE)
  })
  names(out) <- sp
  out
}

.mapKey <- function(d,col=NULL,pch=NULL) {
  kind <- d$kind[1]
  z <- d$value
  if (kind=='Occurrence') {
    keys <- c('Presence','Absence','Background')
    palette <- c('#00766F','#C04D24','#8799B2')
    marks <- c(21,24,21)
    if (!is.null(col) && !length(col)) stop('Supply at least one colour.')
    if (!is.null(pch) && !length(pch)) stop('Supply at least one plotting symbol.')
    # In a two-class map the second style always belongs to the contrast.
    keep <- keys %in% z
    pick <- if (!keep[1] && sum(keep)==2L) c(1L,1L,2L) else if (all(keep)) 1:3 else c(1L,2L,2L)
    idx <- match(z,keys[keep])
    colors <- if (is.null(col)) palette[keep] else if (length(col)>=3L) col[1:3][keep] else
      rep(col,length.out=3)[pick[keep]]
    symbols <- if (is.null(pch)) marks[keep] else if (length(pch)>=3L) pch[1:3][keep] else
      rep(pch,length.out=3)[pick[keep]]
    labels <- keys[keep]
  } else if (kind=='Category') {
    labels <- sort(unique(as.character(z)))
    idx <- match(z,labels)
    if (is.null(col)) col <- c('#00766F','#C04D24','#637BB0','#965A97','#C78F20','#4A6A45')
    colors <- rep(col,length.out=length(labels))
    symbols <- rep(if (is.null(pch)) 21 else pch,length.out=length(labels))
  } else {
    # Use the same break points in the static and interactive legends.
    if (!all(is.finite(z))) stop('The response contains non-finite values.')
    if (length(unique(z))<=5L) {
      at <- sort(unique(z))
      idx <- match(z,at)
      labels <- format(at,trim=TRUE)
    } else {
      breaks <- seq(min(z),max(z),length.out=5L)
      bins <- cut(z,breaks,include.lowest=TRUE,dig.lab=4)
      labels <- levels(bins)
      idx <- as.integer(bins)
    }
    if (is.null(col)) col <- c('#D5E8B5','#59B795','#127D86','#233B69')
    colors <- if (length(labels)==1L) col[length(col)] else colorRampPalette(col)(length(labels))
    symbols <- rep(if (is.null(pch)) 21 else pch,length.out=length(labels))
  }
  if (!length(colors) || anyNA(colors) || anyNA(symbols)) stop('Supply valid point colours and symbols.')
  order <- if (kind=='Occurrence') order(-idx) else order(idx)
  list(labels=labels,colors=colors,pch=symbols,index=idx,order=order,
       size=if (kind=='Occurrence') ifelse(z=='Background',.74,1) else rep(1,length(z)))
}

# Coordinate handling is shared by base maps and the optional Leaflet backend.
.mapLayers <- function(x,sp=NULL,test=FALSE,col=NULL,pch=NULL,crs=NULL,target=NULL) {
  records <- .mapRecords(x,sp,test)
  source <- x@info@crs
  if (.knownCRS(source) && !is.null(crs) && !terra::same.crs(source,crs))
    stop('crs conflicts with the stored point CRS. Use target to transform the map.')
  source <- .pointCRS(source,crs,'map')
  if (!is.null(target)) {
    if (!.knownCRS(source)) stop('Supply the source crs for unlabelled coordinates before transforming the map.')
    target <- .pointCRS('',target,'target')
    if (!.knownCRS(target)) stop('Specify a valid target CRS.')
  } else target <- source
  layers <- lapply(records,function(d) {
    xy <- .alignXY(as.matrix(d[,c('x','y')]),source,target)
    d$x <- xy[,1]
    d$y <- xy[,2]
    list(data=d,key=.mapKey(d,col,pch))
  })
  list(layers=layers,crs=target)
}

.mapLimits <- function(v) {
  r <- range(v)
  margin <- if (diff(r)>0) diff(r)*.045 else max(1,abs(r[1]))*.0001
  r+c(-margin,margin)
}

.mapLabel <- function(crs) {
  if (!.knownCRS(crs)) return('')
  z <- terra::crs(crs,describe=TRUE)
  if (length(z$code) && !is.na(z$code[1]) && nzchar(z$code[1]))
    return(paste(z$authority[1],z$code[1],sep=':'))
  if (length(z$name) && !is.na(z$name[1])) return(z$name[1])
  ''
}

.staticMap <- function(spec,backdrop=NULL,xlab=NULL,ylab=NULL,main=NULL,xlim=NULL,ylim=NULL,
                       legend=TRUE,cex=1,...) {
  layers <- spec$layers
  np <- length(layers)
  ll <- .knownCRS(spec$crs) && isTRUE(terra::is.lonlat(spec$crs))
  label <- .mapLabel(spec$crs)
  if (is.null(xlab)) xlab <- if (ll) 'Longitude' else if (nzchar(label)) 'Easting' else 'X'
  if (is.null(ylab)) ylab <- if (ll) 'Latitude' else if (nzchar(label)) 'Northing' else 'Y'
  if (is.null(xlim)) xlim <- .mapLimits(unlist(lapply(layers,function(z) z$data$x)))
  if (is.null(ylim)) ylim <- .mapLimits(unlist(lapply(layers,function(z) z$data$y)))
  aspect <- if (ll) 1/max(.01,cos(mean(ylim)*pi/180)) else 1
  old <- par(no.readonly=TRUE)
  on.exit(par(old),add=TRUE)
  if (np>1) {
    layout <- grDevices::n2mfrow(min(9L,np))
    if (par('din')[1] > par('din')[2] && layout[1]>layout[2]) layout <- rev(layout)
    par(mfrow=layout)
  }
  args <- list(...)
  if (is.null(args$asp)) args$asp <- aspect
  if (is.null(args$las)) args$las <- 1
  axes <- if (is.null(args$axes)) TRUE else args$axes
  args$axes <- FALSE
  nkeys <- max(vapply(layers,function(z) length(z$key$labels),integer(1)))
  lines <- if (legend) ceiling(nkeys/if (np>1) 2 else 3) else 0
  for (i in seq_along(layers)) {
    z <- layers[[i]]
    key <- z$key
    d <- z$data
    n <- length(key$labels)
    wide <- max(nchar(format(ylim,scientific=FALSE,digits=6)))>5
    par(mar=c(3.9+1.35*lines,if (wide) 5.85 else 4.65,2.9,1.3),mgp=c(2.4,.65,0),tcl=-.25,
        col.axis='#475A66',col.lab='#364C55',fg='#526874',cex.axis=.82)
    title <- if (is.null(main)) names(layers)[i] else if (np==1 || length(main)==np)
      rep(main,length.out=np)[i] else paste(main,names(layers)[i])
    do.call(graphics::plot.default,c(list(x=xlim,y=ylim,xlim=xlim,ylim=ylim,
      type='n',xlab='',ylab=''),args))
    if (is.null(backdrop)) graphics::grid(col='#E6ECEE',lty=1)
    else terra::plot(backdrop,add=TRUE,legend=FALSE,axes=FALSE,
                     col=colorRampPalette(c('#F5F4ED','#D9E5D9','#96B2AD'))(64))
    if (axes) {
      for (side in 1:2) {
        ticks <- graphics::axTicks(side)
        axis(side,at=ticks,labels=format(ticks,scientific=FALSE,trim=TRUE),las=args$las,
             col='#627E85',col.ticks='#627E85')
      }
      graphics::box(col='#97AEB4')
    }
    graphics::mtext(xlab,side=1,line=2.15,col='#364C55',cex=.91)
    graphics::mtext(ylab,side=2,line=if (wide) 4.4 else 3.2,col='#364C55',cex=.91)
    graphics::title(main=title,adj=0,col.main='#1B3C45',cex.main=1.1)
    if (nzchar(label)) graphics::mtext(label,side=3,line=.22,adj=1,cex=.69,col='#536D77')
    j <- key$order
    k <- key$index[j]
    fill <- key$colors[k]
    marks <- key$pch[k]
    points(d$x[j],d$y[j],pch=marks,cex=cex*key$size[j],bg=fill,
           col=ifelse(marks %in% 21:25,'white',fill),lwd=.75)
    if (legend) {
      u <- par('usr')
      graphics::legend(mean(u[1:2]),u[3]-3.4*graphics::par('csi')*par('mex')*diff(u[3:4])/par('pin')[2],
          xjust=.5,yjust=1,xpd=NA,bty='n',ncol=min(n,if (np>1) 2L else 3L),legend=key$labels,
          col=key$colors,pt.bg=key$colors,pch=key$pch,pt.cex=1.08,cex=.84,
          text.col='#294451',x.intersp=.6,y.intersp=1)
    }
  }
  invisible(NULL)
}

# Keep all Leaflet expressions fixed. Species names and labels are data only.
.mapEscape <- function(x) {
  x <- gsub('&','&amp;',x,fixed=TRUE)
  x <- gsub('<','&lt;',x,fixed=TRUE)
  x <- gsub('>','&gt;',x,fixed=TRUE)
  x <- gsub('"','&quot;',x,fixed=TRUE)
  gsub("'",'&#39;',x,fixed=TRUE)
}

.leafletMap <- function(tiles=TRUE) {
  m <- .eval('leaflet::leaflet(options=leaflet::leafletOptions(preferCanvas=TRUE))',environment())
  if (tiles) m <- .eval('leaflet::addTiles(m)',environment())
  m
}

.leafletPoints <- function(m,z,group,legend=TRUE,cex=1) {
  d <- z$data[z$key$order,,drop=FALSE]
  idx <- z$key$index[z$key$order]
  rgb <- grDevices::col2rgb(z$key$colors)
  colors <- grDevices::rgb(rgb[1,],rgb[2,],rgb[3,],maxColorValue=255)
  fill <- colors[idx]
  radius <- 5*cex*z$key$size[z$key$order]
  label <- paste0(group,' | ',d$value,' | ID ',d$rID)
  m <- .eval("leaflet::addCircleMarkers(m,lng=d$x,lat=d$y,group=group,label=label,
    radius=radius,color='white',weight=1,fillColor=fill,fillOpacity=.87)",environment())
  if (legend) m <- .eval("leaflet::addLegend(m,position='bottomright',colors=colors,
    labels=.mapEscape(z$key$labels),title=group,group=group,opacity=1)",environment())
  m
}

.interactiveMap <- function(spec,tiles=TRUE,legend=TRUE,cex=1,map=NULL) {
  layers <- spec$layers
  lng <- unlist(lapply(layers,function(z) z$data$x),use.names=FALSE)
  lat <- unlist(lapply(layers,function(z) z$data$y),use.names=FALSE)
  if (any(abs(lng)>180) || any(abs(lat)>85.05113))
    stop('Coordinates fall outside the Leaflet Web Mercator map. Check the source CRS or use a static map.')
  m <- if (is.null(map)) .leafletMap(tiles) else map
  groups <- .mapEscape(names(layers))
  for (i in seq_along(layers)) m <- .leafletPoints(m,layers[[i]],groups[i],legend,cex)
  if (length(groups)>1L) {
    m <- .eval('leaflet::addLayersControl(m,baseGroups=groups)',environment())
    m <- .eval('leaflet::hideGroup(m,groups[-1])',environment())
  }
  if (diff(range(lng))==0 && diff(range(lat))==0)
    return(.eval('leaflet::setView(m,lng[1],lat[1],zoom=12)',environment()))
  .eval('leaflet::fitBounds(m,min(lng),min(lat),max(lng),max(lat))',environment())
}
