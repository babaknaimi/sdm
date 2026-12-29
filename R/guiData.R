# Data exploration and shared spatial view
# Date (last update): Dec. 2026
# Version 1.1
# Licence GPL v3
#--------

.guiSpatial <- function(x) {
  !is.null(x@info) && !is.null(x@info@coords) && nrow(x@info@coords)>0 && .knownCRS(x@info@crs)
}

.guiMapPanel <- function(x) {
  if (!.guiSpatial(x)) return(NULL)
  ns <- shiny::NS('map')
  interactive <- .require('leaflet')
  choices <- c('All records'='all',if (length(x@groups$training@indices$test))
    c('Training'='train','Independent test'='test'))
  shiny::tabPanel('Map',shiny::div(class='sdm-panel',
    shiny::div(class='sdm-card sdm-controls',
      shiny::selectInput(ns('species'),'Species',x@species.names),
      shiny::selectInput(ns('dataset'),'Records',choices),
      if (interactive) shiny::tagList(
        shiny::radioButtons(ns('source'),'Background',c('Points only'='none',
          'Esri World Imagery'='imagery','OpenStreetMap'='street')),
        shiny::p('Online backgrounds request tiles for the area in view. For sensitive locations, keep Points only.'))
      else shiny::p('Install leaflet with installAll("leaflet") for zoom, labels and imagery.')),
    shiny::div(class='sdm-card sdm-results',
      shiny::h3('Species records'),
      shiny::div(class='sdm-caption',shiny::textOutput(ns('caption'),inline=TRUE)),
      if (interactive) .eval("leaflet::leafletOutput(ns('widget'),height='530px')",environment())
      else shiny::plotOutput(ns('static'),height='530px'))))
}

.guiMapLayers <- function(x,species,dataset,interactive) {
  if (!dataset %in% c('all','train','test')) stop('Choose a dataset.')
  spec <- .mapLayers(x,species,test=dataset=='test',target=if (interactive) 'EPSG:4326')
  if (dataset=='train') {
    d <- spec$layers[[1]]$data
    d <- d[d$rID %in% x@groups$training@indices$train,,drop=FALSE]
    if (!nrow(d)) stop('No training records with coordinates for this species.')
    spec$layers[[1]] <- list(data=d,key=.mapKey(d))
  }
  spec
}

.guiBackground <- function(m,source) {
  if (source=='imagery') {
    m <- .eval("leaflet::addProviderTiles(m,'Esri.WorldImagery',
               options=leaflet::providerTileOptions(
                 attribution='Powered by Esri | Esri, Vantor, Earthstar Geographics, and the GIS User Community'))",environment())
  } else if (source=='street') m <- .eval('leaflet::addTiles(m)',environment())
  m
}

.guiMapServer <- function(x) {
  if (!.guiSpatial(x)) return(NULL)
  shiny::moduleServer('map',function(input,output,session) {
    interactive <- .require('leaflet')
    spec <- shiny::reactive({
      species <- shiny::req(input$species)
      dataset <- shiny::req(input$dataset)
      tryCatch(.guiMapLayers(x,species,dataset,interactive),
               error=function(e) .guiNeed(FALSE,conditionMessage(e)))
    })
    output$caption <- shiny::renderText({
      d <- spec()$layers[[1]]$data
      paste(input$species,paste(nrow(d),'records'),paste('Source CRS',.mapLabel(x@info@crs)),sep='  /  ')
    })
    if (interactive) {
      # Keep the canvas alive between changes. Tile requests should neither
      # rebuild the record layer nor reset the user's current zoom.
      output$widget <- .eval('leaflet::renderLeaflet(leaflet::setView(.leafletMap(FALSE),0,0,2))',environment())
      ready <- shiny::reactiveVal(FALSE)
      shiny::observeEvent(input$widget_bounds,ready(TRUE),once=TRUE)
      shiny::observe({
        shiny::req(ready())
        m <- .eval("leaflet::clearControls(leaflet::clearMarkers(
          leaflet::leafletProxy('widget',session=session)))",environment())
        layers <- spec()
        tryCatch(.interactiveMap(layers,tiles=FALSE,map=m),
          error=function(e) shiny::showNotification(conditionMessage(e),type='error'))
      })
      shiny::observe({
        shiny::req(ready())
        m <- .eval("leaflet::clearTiles(leaflet::leafletProxy('widget',session=session))",environment())
        source <- shiny::req(input$source)
        tryCatch(.guiBackground(m,source),
          error=function(e) shiny::showNotification(conditionMessage(e),type='error'))
      })
    } else output$static <- shiny::renderPlot(.staticMap(spec()))
  })
}

# The training partition includes sampled backgrounds and excludes the independent test.
.guiTrain <- function(x,vars) {
  data <- x@features[,vars,drop=FALSE]
  if (!length(x@groups$training@indices$test)) return(data)
  data[x@features$rID %in% x@groups$training@indices$train,,drop=FALSE]
}

.guiNumeric <- function(x) {
  setdiff(x@sdmFormula@vars@numeric$names,.offsetName(x@sdmFormula@formula))
}

.guiDistribution <- function(x,species,predictor,view) {
  .guiNeed(predictor %in% x@features.name,'Choose a predictor.')
  d <- .getSdmDataFrame(x,sp=species,grp='training:train',preds=predictor)
  v <- d[[predictor]]
  y <- d[[species]]
  ok <- !is.na(v) & !is.na(y)
  .guiNeed(any(ok),'No complete training records for this species.')
  v <- v[ok]
  y <- y[ok]
  if (is.factor(v)) v <- droplevels(v)
  old <- par(mar=c(5,5,2,1),mgp=c(2.8,.7,0),bty='l',las=1,col.axis='#345056')
  on.exit(par(old))
  if (view=='hist') {
    if (is.numeric(v)) graphics::hist(v,main='',xlab=predictor,ylab='Records',col='#26867C',border='white')
    else barplot(table(v),col='#26867C',border=NA,ylab='Records',xlab=predictor)
    return(invisible(NULL))
  }
  palette <- c('#81CDC1','#F1BC91','#AABBD6')
  sp <- x@species[[species]]
  if (is.null(sp@abundance) && is.null(.getNumericalRecords(sp)) && is.null(sp@Multinomial)) {
    response <- .guiResponse(x,species,d$rID[ok])
    y <- droplevels(response)
    palette <- palette[match(levels(y),levels(response))]
  }
  if (!is.numeric(y) && !is.numeric(v)) {
    counts <- table(y,v)
    barplot(counts,col=palette,border='white',ylab='Records',xlab=predictor,
      legend.text=TRUE,args.legend=list(x='topright',bty='n',cex=.85),ylim=c(0,max(colSums(counts))*1.35))
  } else if (!is.numeric(y)) graphics::boxplot(v~y,col=palette,ylab=predictor,xlab=species)
  else if (!is.numeric(v)) graphics::boxplot(y~v,col=palette,xlab=predictor,ylab=species)
  else graphics::plot.default(v,y,col='#006B6670',pch=16,xlab=predictor,ylab=species)
  invisible(NULL)
}

.guiCorrelation <- function(x,vars,method) {
  if (!length(vars)) vars <- .guiNumeric(x)
  .guiNeed(length(vars)>=2L && all(vars %in% .guiNumeric(x)),'Select at least two numeric predictors.')
  .guiNeed(length(vars)<=40L,'Select up to 40 predictors for a readable matrix.')
  .guiNeed(method %in% c('pearson','spearman'),'Choose Pearson or Spearman correlation.')
  z <- .guiTrain(x,vars)
  .guiNeed(nrow(z)>1L,'At least two training records are needed.')
  for (v in vars) z[[v]][!is.finite(z[[v]])] <- NA_real_
  suppressWarnings(cor(z,use='pairwise.complete.obs',method=method))
}

# Keep the formula's data terms, transformations and survey effort intact.
# Named inputs to special terms and factors are never candidates for removal.
.guiTerms <- function(f) {
  terms <- function(z) {
    if (is.call(z) && identical(z[[1]],as.name('+')) && length(z)==3L)
      return(c(terms(z[[2]]),terms(z[[3]])))
    list(z)
  }
  rhs <- terms(f[[length(f)]])
  rhs[!vapply(rhs,function(z) is.call(z) && tolower(as.character(z[[1]])) %in%
    c('se','sel','select'),logical(1))]
}

.guiProtected <- function(x) {
  terms <- .guiTerms(x@sdmFormula@formula)
  named <- unique(unlist(lapply(terms[vapply(terms,is.call,logical(1))],all.vars)))
  intersect(x@features.name,c(x@factors,named))
}

.guiSelect <- function(x,drop) {
  if (!length(drop)) return(x)
  if (!is.character(drop) || !all(drop %in% setdiff(.guiNumeric(x),.guiProtected(x))))
    stop('Remove only plain numeric predictors. Factors, effort and named inputs to other terms are protected.')
  keep <- setdiff(x@features.name,drop)
  if (!length(setdiff(keep,.offsetName(x@sdmFormula@formula))))
    stop('Retain at least one predictor.')
  s <- x@sdmFormula
  s@vars@names <- setdiff(s@vars@names,drop)
  s@vars@numeric <- s@vars@numeric[!s@vars@numeric$names %in% drop,,drop=FALSE]
  s@model.terms <- Filter(function(t) !is(t,'.var') || t@name %in% keep,s@model.terms)
  s@data.terms <- Filter(function(t) !is(t,'.selectFrame'),s@data.terms)
  # A previous select() has already run. Store the retained terms explicitly,
  # including those selected by a dot, without parsing or evaluating user text.
  f <- s@formula
  terms <- .guiTerms(f)
  terms <- Filter(function(t) is.call(t) || as.character(t) %in% keep,terms)
  linear <- unlist(lapply(s@model.terms,function(t) if (is(t,'.var')) t@name))
  missing <- setdiff(c(linear,x@factors),unlist(lapply(terms,all.vars)))
  terms <- c(terms,lapply(missing,as.name))
  if (!length(terms)) stop('This selection would remove all model terms.')
  f[[length(f)]] <- Reduce(function(a,b) call('+',a,b),terms)
  s@formula <- f
  x@sdmFormula <- s
  x@features <- x@features[,c('rID',keep),drop=FALSE]
  x@features.name <- keep
  .addLog(x) <- paste('gui removed predictors',paste(drop,collapse=', '))
  validObject(x)
  x
}

.guiVif <- function(x,method,th,keep=NULL) {
  if (!.require('usdm')) stop('Install usdm with installAll("usdm") or select predictors manually.')
  vars <- .guiNumeric(x)
  if (length(vars)<2L) stop('VIF requires at least two numeric predictors.')
  if (!method %in% c('vifstep','vifcor') || length(th)!=1 || !is.finite(th) ||
      (method=='vifstep' && th<=1) || (method=='vifcor' && (th<=0 || th>=1)))
    stop('Use a VIF threshold above 1 or a correlation threshold between 0 and 1.')
  keep <- union(intersect(vars,.guiProtected(x)),keep)
  if (!all(keep %in% vars) || all(vars %in% keep)) stop('Allow at least one numeric predictor to be removed.')
  if (!length(keep)) keep <- NULL
  z <- .guiTrain(x,vars)
  z <- z[stats::complete.cases(z),,drop=FALSE]
  if (nrow(z)<=ncol(z)) stop('VIF requires more complete training records than predictors.')
  constant <- vapply(z,function(v) !all(is.finite(v)) || min(v)==max(v),logical(1))
  if (any(constant)) stop('Constant or non-finite predictors. Review manually before calculating VIF.')
  v <- tryCatch(if (method=='vifstep')
    .eval('usdm::vifstep(z,th=th,keep=keep,size=nrow(z)+1)',environment())
    else .eval('usdm::vifcor(z,th=th,keep=keep,size=nrow(z)+1)',environment()),
    error=function(e) e)
  if (inherits(v,'error')) {
    # usdm 2.1-7 drops the matrix dimension when the second column is removed.
    # A two-variable tie has a closed form. Preserve the first unless protected.
    if (length(vars)==2L) {
      r <- abs(cor(z)[1,2])
      if (is.finite(r) && (if (method=='vifcor') r>=th else 1/(1-r*r)>=th)) {
        remain <- if (length(keep)) keep else vars[1]
        return(list(drop=setdiff(vars,remain),results=data.frame(Variables=remain,VIF=1),
          note='Both predictors have the same VIF. Kept the protected predictor or the first in data order.'))
      }
    }
    stop('usdm could not finish this selection. Review manually. ',conditionMessage(v))
  }
  if (any(v@excluded %in% keep)) stop('The result would remove a protected variable. Review manually.')
  list(drop=v@excluded,results=v@results,note=NULL)
}

.guiSelectionPanel <- function(x,updateName) {
  ns <- shiny::NS('selection')
  protected <- .guiProtected(x)
  vars <- setdiff(.guiNumeric(x),protected)
  multiple <- function(id,label) shiny::selectizeInput(ns(id),label,vars,multiple=TRUE,
    options=list(plugins=list('remove_button')))
  shiny::tabPanel('Variable selection',shiny::div(class='sdm-panel',
    shiny::div(class='sdm-card sdm-controls',
      shiny::selectInput(ns('method'),'Selection method',
        c('Stepwise VIF'='vifstep','Pairwise correlation'='vifcor')),
      shiny::conditionalPanel("input.method == 'vifstep'",
        shiny::numericInput(ns('vif'),'VIF threshold',10,min=1,step=1),ns=ns),
      shiny::conditionalPanel("input.method == 'vifcor'",
        shiny::numericInput(ns('cor'),'Absolute correlation threshold',.9,min=0,max=1,step=.05),ns=ns),
      multiple('keep','Always keep'),
      shiny::actionButton(ns('run'),'Run selection',class='btn-primary'),
      shiny::hr(),
      shiny::p('Uses numeric predictors from the training records. Review the result before applying it.'),
      if (length(protected)) shiny::p('Protected by the formula or data type',shiny::br(),
        paste(protected,collapse=', '))),
    shiny::div(class='sdm-card sdm-results',
      shiny::h3('Review predictors'),
      shiny::div(class='sdm-caption',if (is.null(updateName))
        'Apply to return a revised copy. The input stays unchanged.'
        else paste('Apply to update',updateName,'in the calling R environment.')),
      multiple('drop','Remove from the data'),
      shiny::p(shiny::textOutput(ns('retained'),inline=TRUE)),
      shiny::actionButton(ns('review'),'Review changes',class='btn-primary'),
      shiny::actionButton(ns('cancel'),'Cancel and close'),
      shiny::hr(),shiny::textOutput(ns('status')),shiny::tableOutput(ns('results')))))
}

.guiSelectionServer <- function(x,updateName,finish) {
  shiny::moduleServer('selection',function(input,output,session) {
    last <- shiny::reactiveVal(NULL)
    pending <- shiny::reactiveVal(NULL)
    options <- shiny::reactive(list(method=input$method,
      th=if (identical(input$method,'vifcor')) input$cor else input$vif,keep=input$keep))
    shiny::observeEvent(input$run,{
      args <- options()
      result <- tryCatch(do.call(.guiVif,c(list(x=x),args)),error=function(e) e)
      last(list(args=args,result=result))
      if (!inherits(result,'error'))
        shiny::updateSelectizeInput(session,'drop',selected=as.character(result$drop))
    })
    output$status <- shiny::renderText({
      v <- last()
      if (is.null(v)) return('Run selection for a suggestion, or choose predictors to remove manually.')
      if (!identical(v$args,options())) return('Settings changed. Run selection again to replace the current draft.')
      if (inherits(v$result,'error')) return(conditionMessage(v$result))
      removed <- if (length(v$result$drop)) paste(v$result$drop,collapse=', ') else 'none'
      paste0('Suggested removals are ',removed,'. The table shows VIF after selection. ',v$result$note)
    })
    output$results <- shiny::renderTable({
      v <- last()
      if (identical(v$args,options()) && !inherits(v$result,'error')) v$result$results
    },digits=3,striped=TRUE)
    output$retained <- shiny::renderText(paste('Retained predictors',
      paste(setdiff(x@features.name,input$drop),collapse=', ')))
    shiny::observeEvent(input$review,{
      pending(NULL)
      if (!length(input$drop))
        return(shiny::showNotification('Choose at least one predictor to remove.',type='message'))
      if (any(input$drop %in% input$keep))
        return(shiny::showNotification('A predictor marked Always keep cannot be removed.',type='error'))
      revised <- tryCatch(.guiSelect(x,input$drop),error=function(e) e)
      if (inherits(revised,'error'))
        return(shiny::showNotification(conditionMessage(revised),type='error'))
      pending(revised)
      shiny::showModal(shiny::modalDialog(
        title=if (is.null(updateName)) 'Return the revised data?' else paste('Update',updateName,'in R?'),
        shiny::p('Remove',paste(input$drop,collapse=', '),'from all records.'),
        shiny::p('Keep',paste(revised@features.name,collapse=', ')),
        shiny::p('The response, record IDs, coordinates and dataset assignments will stay unchanged.'),
        footer=shiny::tagList(shiny::modalButton('Go back'),
          shiny::actionButton(session$ns('apply'),'Apply and close',class='btn-primary'))))
    })
    shiny::observeEvent(input$apply,{
      d <- shiny::req(pending())
      pending(NULL)
      shiny::removeModal()
      finish(d)
    })
    shiny::observeEvent(input$cancel,finish(NULL))
  })
}

.guiDataApp <- function(x,theme,updateName=NULL,launch=TRUE) {
  label <- function(n,title) shiny::div(class='sdm-count',shiny::strong(n),title)
  card <- function(...) shiny::div(class='sdm-card',...)
  panel <- function(controls,title,caption,plot)
    shiny::div(class='sdm-panel',shiny::div(class='sdm-card sdm-controls',controls),
      shiny::div(class='sdm-card sdm-results',shiny::h3(title),
        shiny::div(class='sdm-caption',caption),shiny::plotOutput(plot,height='510px')))
  vars <- .guiNumeric(x)
  train <- length(x@groups$training@indices$train)
  test <- length(x@groups$training@indices$test)
  ui <- shiny::fluidPage(title='sdm | Data explorer',theme=.guiTheme(theme),
    shiny::tags$head(shiny::includeCSS(system.file('shinyApps','explorer.css',package='sdm',mustWork=TRUE))),
    shiny::div(class='sdm-top',
      shiny::div(class='sdm-brand',shiny::span('sdm'),'Data explorer'),
      shiny::div(class='sdm-counts',label(length(x@species.names),'Species'),
        label(length(x@features.name),'Predictors'),label(train,'Training'),label(test,'Test'))),
    shiny::tabsetPanel(id='main_tabs',
      shiny::tabPanel('Summary',card(shiny::h3('Data summary'),shiny::verbatimTextOutput('summary'),
        shiny::h3('Training predictors'),shiny::tableOutput('predictors'))),
      .guiExplorePanel(x),
      shiny::tabPanel('Distributions',panel(shiny::tagList(
        shiny::selectInput('species','Species',x@species.names),
        shiny::selectInput('predictor','Predictor',x@features.name),
        shiny::radioButtons('distribution','View',c('Distribution'='hist','By response'='response'))),
        'Predictor distribution','Training records with a response for the selected species.','distribution_plot')),
      shiny::tabPanel('Correlation',panel(shiny::tagList(
        shiny::selectInput('method','Correlation',c('Pearson'='pearson','Spearman'='spearman')),
        shiny::selectizeInput('vars','Numeric predictors',vars,multiple=TRUE,
          options=list(placeholder='All numeric predictors',plugins=list('remove_button'))),
        shiny::selectInput('style','Display',c('Circles'='circle','Squares'='square','Heatmap'='color')),
        shiny::checkboxInput('numbers','Show values when space allows',TRUE),
        shiny::selectInput('engine','Plot with',c('Automatic'='auto','Base R'='base','corrplot'='corrplot')),
        shiny::p('Orange indicates a negative correlation and teal a positive one. A dash means the correlation is undefined.')),
        'Predictor correlations',shiny::textOutput('cor_note',inline=TRUE),'correlation')),
      .guiSelectionPanel(x,updateName),.guiMapPanel(x)))
  server <- function(input,output,session) {
    done <- FALSE
    finish <- function(value) {
      done <<- TRUE
      session$userData$selection <- value
      if (launch) shiny::stopApp(value)
    }
    if (launch) session$onSessionEnded(function() if (!done) shiny::stopApp(NULL))
    output$summary <- shiny::renderPrint(show(x))
    output$predictors <- shiny::renderTable({
      data <- .guiTrain(x,x@features.name)
      summary <- function(v) {
        v <- v[!is.na(v)]
        if (!length(v)) return('No values')
        if (is.numeric(v)) paste(format(signif(range(v),5),trim=TRUE),collapse=' to ')
        else paste(length(unique(v)),'categories')
      }
      data.frame(Predictor=names(data),Type=ifelse(names(data) %in% x@factors,'Factor','Numeric'),
        Missing=vapply(data,function(v) sum(is.na(v)),integer(1)),
        Values=vapply(data,summary,character(1)),stringsAsFactors=FALSE)
    },striped=TRUE)
    output$distribution_plot <- shiny::renderPlot({
      .guiDistribution(x,shiny::req(input$species),shiny::req(input$predictor),shiny::req(input$distribution))
    },res=108)
    correlations <- shiny::reactive(.guiCorrelation(x,input$vars,shiny::req(input$method)))
    rendered <- shiny::reactiveVal(NULL)
    output$correlation <- shiny::renderPlot({
      engine <- .guiCorPlot(correlations(),if (is.null(input$style)) 'circle' else input$style,
                            if (is.null(input$engine)) 'auto' else input$engine,!identical(input$numbers,FALSE))
      rendered(engine)
      invisible(NULL)
    },res=108)
    output$cor_note <- shiny::renderText({
      engine <- shiny::req(rendered())
      paste(if (engine=='base') 'Base R.' else 'corrplot.',
            'Pairwise complete training records across species.')
    })
    if (length(.guiExploreVars(x))) {
      detail <- function(sp,v) {
        shiny::updateSelectInput(session,'species',selected=sp)
        shiny::updateSelectInput(session,'predictor',selected=v)
        shiny::updateRadioButtons(session,'distribution',selected='response')
        shiny::updateTabsetPanel(session,'main_tabs',selected='Distributions')
      }
      shiny::observeEvent(shiny::req(identical(input$main_tabs,'Explore')),{
        .guiExploreServer(x,detail)
      },once=TRUE)
    }
    .guiSelectionServer(x,updateName,finish)
    .guiMapServer(x)
  }
  shiny::shinyApp(ui=ui,server=server)
}

# Restrict replacement to an unchanged, ordinary binding in the immediate
# calling frame. A selected object, computed expression or inherited name
# cannot be updated in place. Copies retain their previous value.
.guiBinding <- function(name,env,x) {
  if (!is.symbol(name) || !exists(as.character(name),envir=env,inherits=FALSE))
    stop('For update=TRUE, supply a local object name such as gui(d, update=TRUE).')
  key <- as.character(name)
  if (bindingIsLocked(key,env) || bindingIsActive(key,env))
    stop('Cannot replace a locked or active binding.')
  if (!identical(get(key,envir=env,inherits=FALSE),x))
    stop('The object changed while the explorer was open. No changes were applied.')
  key
}

.guiData <- function(x,name,env,launch=TRUE,theme='auto',update=FALSE,...) {
  if (!.require('shiny')) stop('Install Shiny with installAll("shiny") to use gui().')
  if (!is.logical(update) || length(update)!=1L || is.na(update)) stop('update must be TRUE or FALSE.')
  if (!is.logical(launch) || length(launch)!=1L || is.na(launch)) stop('launch must be TRUE or FALSE.')
  key <- NULL
  if (update) {
    if (!launch) stop('update=TRUE requires launch=TRUE.')
    key <- .guiBinding(name,env,x)
    host <- list(...)$host
    if (is.null(host)) host <- getOption('shiny.host','127.0.0.1')
    if (!isTRUE(host %in% c('127.0.0.1','localhost','::1')))
      stop('Use a local Shiny host with update=TRUE.')
  }
  app <- .guiDataApp(x,theme,key,launch)
  if (!launch) return(app)
  result <- shiny::runApp(app,...)
  if (is.null(result)) return(invisible(x))
  if (!is(result,'sdmdata')) stop('Unexpected return from the data explorer.')
  if (update) assign(.guiBinding(name,env,x),result,envir=env,inherits=FALSE)
  invisible(result)
}

setMethod('gui',signature('sdmdata'),function(x,...) {
  name <- substitute(x)
  env <- parent.frame()
  .guiData(x,name,env,...)
})
