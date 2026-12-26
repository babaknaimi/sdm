# Author: Babak Naimi, naimi.b@gmail.com
# Date (last update): Dec. 2026
# Version 3.3
# Licence GPL v3
#--------

.guiStatistics <- function(ev) {
  if (!is(ev,'sdmEvaluate')) return(NULL)
  # COR can also contain a p-value. Keep one estimate per named statistic.
  values <- vapply(ev@statistics,function(x) {
    if (length(x)) as.numeric(x[1]) else NA_real_
  },numeric(1))
  if ('Prevalence' %in% names(values)) {
    cal <- tryCatch(calibration(ev)@statistic,error=function(e) NA_real_)
    values <- c(values,Calibration=if (isTRUE(is.finite(cal))) unname(cal) else NA_real_)
  }
  data.frame(Statistic=names(values),Value=unname(values),stringsAsFactors=FALSE)
}

.guiTheme <- function(theme) {
  theme <- match.arg(theme,c('auto','classic'))
  if (theme=='classic' || !.require('bslib')) return(NULL)
  tryCatch(.eval("bslib::bs_theme(version=5,primary='#006D69',bg='#F4F7F6',fg='#193642')",
                 environment()),error=function(e) NULL)
}

.gui.sdm <- function(x,launch=TRUE,theme='auto',...) {
  if (!.require('shiny')) stop('Install Shiny with installAll("shiny") to use gui().')
  if (!.sdmOptions$getOption('sdmLoaded')) .addMethods()
  if (is.null(.diagnosticStore(x))) x <- .restoreDiagnostics(x)
  runs <- x@run.info
  mi <- runs[which(runs$success),,drop=FALSE]
  species <- unique(as.character(mi$species))
  label <- function(n,title) shiny::div(class='sdm-count',shiny::strong(n),title)
  card <- function(...) shiny::div(class='sdm-card',...)
  ui <- shiny::fluidPage(title='sdm | Model explorer',theme=.guiTheme(theme),
    shiny::tags$head(shiny::includeCSS(system.file('shinyApps','explorer.css',package='sdm',mustWork=TRUE))),
    shiny::div(class='sdm-top',
      shiny::div(class='sdm-brand',shiny::span('sdm'),'Model explorer'),
      shiny::div(class='sdm-counts',label(length(species),'Species'),
        label(length(unique(mi$method)),'Methods'),label(nrow(mi),'Fitted'),label(nrow(runs)-nrow(mi),'Failed'))),
    shiny::tabsetPanel(id='main_tabs',
      shiny::tabPanel('Summary',card(shiny::h3('Model summary'),shiny::verbatimTextOutput('summary'))),
      shiny::tabPanel('Model runs',card(shiny::h3('Model runs'),shiny::tableOutput('run_info'))),
      shiny::tabPanel('Evaluation',.guiPanel('evaluation',species,x)),
      shiny::tabPanel('Variable importance',.guiPanel('importance',species,x)),
      shiny::tabPanel('Response curves',.guiPanel('response',species,x)),
      .guiMapPanel(x@data)))
  server <- function(input,output,session) {
    .guiMapServer(x@data)
    output$summary <- shiny::renderPrint(show(x))
    output$run_info <- shiny::renderTable(runs,striped=TRUE,hover=TRUE,na='')
    for (id in c('evaluation','importance','response')) .guiModule(id,x,mi)
  }
  app <- shiny::shinyApp(ui=ui,server=server)
  if (launch) shiny::runApp(app,...) else app
}

# One set of namespaced filters per tab. Plot choice is a native Shiny input.
.guiPanel <- function(id,species,x) {
  ns <- shiny::NS(id)
  evaluation <- id=='evaluation'
  response <- id=='response'
  choose <- function(key,label,choices=NULL,...) shiny::selectInput(ns(key),label,choices,...)
  when <- function(test,...) shiny::conditionalPanel(test,...,ns=ns)
  multiple <- function(key,label,choices=NULL) shiny::selectizeInput(ns(key),label,choices,
    multiple=TRUE,options=list(placeholder='All matching',plugins=list('remove_button')))
  dataset <- shiny::uiOutput(ns('partition'))
  if (evaluation) {
    type <- NULL
    opts <- shiny::tagList(dataset,
      when("input.kind == 'roc'",
        choose('split','ROC panels',c('By method and replication'='method','Individual model IDs'='id')),
        choose('limit','Panels per page',c(6,1,2,3,4,9,12)),
        shiny::checkboxInput(ns('smooth'),'Smooth curves',FALSE)),
      when("input.kind == 'threshold'",choose('stat','Statistic',
        c('TSS','Kappa','sensitivity','specificity','NMI','phi','ppv','npv','ccr','mcr'))))
  } else {
    type <- shiny::radioButtons(ns('mode'),'Prediction',c('Models'='models','Ensemble'='ensemble'),inline=TRUE)
    vars <- setdiff(x@setting@featureFrame@predictors,.offsetName(x@setting@sdmFormula@formula))
    opts <- shiny::tagList(
      .guiEnsemblePanel(ns),
      if (response) shiny::tagList(multiple('vars','Predictors',vars),
        shiny::numericInput(ns('size'),'Grid points',100,min=2,max=1000,step=1),
        when("input.mode != 'ensemble'",shiny::checkboxInput(ns('average'),'Average models',TRUE)))
      else shiny::uiOutput(ns('metrics')),
      when("input.mode != 'ensemble'",shiny::checkboxInput(ns('spread'),'Show model spread',TRUE)))
  }
  ids <- multiple('ids','Model IDs')
  graph <- shiny::plotOutput(ns('plot'),height=if (evaluation) 'auto' else '500px')
  shiny::tagList(
    if (evaluation) shiny::uiOutput(ns('views'),class='sdm-views'),
    shiny::div(class='sdm-panel',
    shiny::div(class='sdm-card sdm-controls',
      type,choose('species','Species',species),
      multiple('methods','Methods'),multiple('reps','Replication'),
      if (evaluation) when("input.kind == 'roc'",ids) else ids,
      if (evaluation) when("input.kind != 'roc'",choose('focus','Model ID')),
      opts,if (evaluation || response) shiny::uiOutput(ns('pages'))),
    shiny::div(class='sdm-card sdm-results',
      shiny::h3(shiny::textOutput(ns('heading'),inline=TRUE)),
      shiny::div(class='sdm-caption',shiny::textOutput(ns('caption'),inline=TRUE)),
      if (evaluation) shiny::tagList(
        when("input.kind != 'stats' && input.kind != 'thresholds'",graph),
        when("input.kind == 'stats' || input.kind == 'thresholds'",shiny::tableOutput(ns('table'))))
      else shiny::tagList(graph,
        when("input.mode == 'ensemble'",shiny::tags$details(
          shiny::tags$summary('Reproduce in R'),shiny::verbatimTextOutput(ns('command'))))))))

}

.guiPartitions <- function(mi) {
  labels <- c('Training'='training','Dependent test'='test.dep','Independent test'='test.indep')
  labels[vapply(mi[unname(labels)],function(z) all(z %in% TRUE),logical(1))]
}

.guiViews <- function(binary) {
  if (binary) c('ROC curves'='roc','Calibration'='calibration','Threshold optimisation'='threshold',
                'Density'='density','Boxplot'='box','Statistics'='stats','Threshold table'='thresholds')
  else c('Observed and predicted'='observed','Residuals'='residuals','Statistics'='stats')
}

.guiNeed <- function(ok,message) shiny::validate(shiny::need(isTRUE(ok),message))

.guiModule <- function(id,x,mi) {
  force(id)
  evaluation <- id=='evaluation'
  response <- id=='response'
  shiny::moduleServer(id,function(input,output,session) {
    ns <- session$ns
    available <- shiny::reactive({
      .guiNeed(nrow(mi)>0,'No models fitted successfully. Check the Model runs tab.')
      a <- mi[mi$species==shiny::req(input$species),,drop=FALSE]
      a$replication <- as.character(a$replication)
      a$replication[is.na(a$replication)] <- 'None'
      a
    })
    binary <- shiny::reactive(x@setting@distribution[[shiny::req(input$species)]] %in%
                                c('binomial','bernoulli','bernouli'))
    shiny::observeEvent(available(),{
      a <- available()
      for (key in c('methods','reps')) {
        choices <- unique(as.character(if (key=='methods') a$method else a$replication))
        initial <- if (evaluation && key=='methods' && length(choices)>6L) utils::head(choices,6L) else character()
        shiny::updateSelectizeInput(session,key,choices=choices,selected=initial)
      }
    })
    choices <- shiny::reactive({
      a <- available()
      if (length(input$methods)) a <- a[a$method %in% input$methods,,drop=FALSE]
      if (length(input$reps)) a <- a[a$replication %in% input$reps,,drop=FALSE]
      a
    })
    shiny::observeEvent(choices(),{
      a <- choices()
      ids <- as.character(a$modelID)
      names(ids) <- paste(a$modelID,a$method,sep=' / ')
      shiny::updateSelectizeInput(session,'ids',choices=ids,selected=intersect(input$ids,ids))
      if (evaluation) shiny::updateSelectInput(session,'focus',choices=ids,
        selected=if (length(ids)) ids[1] else character())
    })
    selected <- shiny::reactive({
      a <- choices()
      .guiNeed(nrow(a)>0,'No fitted models match these filters. Clear a filter or select another model.')
      if (evaluation && shiny::req(input$kind)!='roc') {
        a <- a[a$modelID %in% shiny::req(input$focus),,drop=FALSE]
      } else if (length(input$ids)) a <- a[a$modelID %in% input$ids,,drop=FALSE]
      .guiNeed(nrow(a)>0,'No fitted models match these filters. Clear a filter or select another model.')
      a
    })
    ensemble <- shiny::reactive(!evaluation && identical(input$mode,'ensemble'))
    # A browser plot shows one graphics page. Keep every panel reachable
    # even when a small window cannot display all methods or predictors.
    individual <- shiny::reactive(identical(input$split,'id'))
    rocLabels <- function(a) {
      if (individual()) paste(a$method,'ID',a$modelID)
      else paste(a$method,a$replication,sep=' / ')
    }
    plotWidth <- shiny::reactive({
      width <- session$clientData[[paste0('output_',ns('plot'),'_width')]]
      if (length(width) && is.finite(width) && width>0) width else 800
    })
    panels <- shiny::reactive({
      if (evaluation) {
        if (shiny::req(input$kind)!='roc') return(NULL)
        a <- selected()
        all <- rocLabels(a)
      } else {
        vars <- setdiff(x@setting@featureFrame@predictors,.offsetName(x@setting@sdmFormula@formula))
        all <- if (length(input$vars)) intersect(vars,input$vars) else vars
      }
      if (evaluation) limit <- if (length(input$limit) && input$limit %in% c(1:4,6,9,12)) as.integer(input$limit) else 6L
      else limit <- if (plotWidth()<560) 1L else 4L
      groups <- unique(all)
      split(groups,ceiling(seq_along(groups)/limit))
    })
    if (evaluation || response) output$pages <- shiny::renderUI({
      p <- panels()
      if (length(p)>1L) shiny::selectInput(ns('page'),'Plot page',
        choices=stats::setNames(seq_along(p),vapply(p,paste,character(1),collapse=', ')))
    })
    pageNumber <- shiny::reactive({
      if (length(input$page) && input$page %in% names(panels())) input$page else '1'
    })
    page <- shiny::reactive(panels()[[pageNumber()]])
    output$heading <- shiny::renderText({
      if (evaluation) {
        views <- .guiViews(binary())
        names(views)[match(shiny::req(input$kind),views)]
      } else if (response) 'Response curves' else 'Variable importance'
    })
    output$caption <- shiny::renderText({
      a <- selected()
      text <- paste(nrow(a),if (nrow(a)==1) 'model' else 'models')
      if (evaluation && identical(input$kind,'roc') && length(panels())>1L)
        text <- paste(text,'/ page',pageNumber(),'of',length(panels()))
      if (ensemble()) text <- paste('Ensemble of',text)
      if (!evaluation && !response) text <- paste(text,'/ pooled records')
      paste(input$species,text,paste(unique(a$method),collapse=', '),sep='  /  ')
    })
    if (evaluation) output$partition <- shiny::renderUI({
      a <- selected()
      parts <- .guiPartitions(a)
      last <- intersect(shiny::isolate(input$group),unname(parts))
      if (evaluation && identical(input$kind,'roc'))
        return(shiny::checkboxGroupInput(ns('group'),'Datasets (up to two)',parts,
          selected=if (length(last)) utils::tail(last,2L) else utils::tail(parts,2L)))
      shiny::selectInput(ns('group'),'Dataset',parts,selected=if (length(last)) last[1])
    })
    if (evaluation) {
      output$views <- shiny::renderUI({
        views <- .guiViews(binary())
        tabs <- lapply(seq_along(views),function(i) shiny::tabPanel(names(views)[i],value=unname(views[i])))
        do.call(shiny::tabsetPanel,c(list(id=ns('kind'),type='pills'),tabs))
      })
      layout <- shiny::reactive({
        if (!identical(input$kind,'roc')) return(c(1L,1L))
        n <- length(page())
        columns <- min(n,max(1L,min(3L,floor(plotWidth()/260))))
        c(ceiling(n/columns),columns)
      })
      group <- shiny::reactive({
        valid <- .guiPartitions(selected())
        .guiNeed(length(valid)>0,'No common evaluation dataset. Select a different model or fewer IDs.')
        g <- intersect(input$group,unname(valid))
        .guiNeed(length(g)>0 && length(g)<=2L,'Select one or two available datasets.')
        g
      })
      ev <- shiny::reactive({
        a <- selected()
        z <- x@models[[as.character(a$species[1])]][[as.character(a$method[1])]][[as.character(a$modelID[1])]]
        v <- z@evaluation[[group()[1]]]
        .guiNeed(is(v,'sdmEvaluate'),'No evaluation for this model and dataset.')
        v
      })
      output$table <- shiny::renderTable({
        kind <- shiny::req(input$kind)
        if (kind=='stats') .guiStatistics(ev())
        else if (kind=='thresholds') {
          ids <- selected()$modelID
          g <- group()
          getEvaluation(x,id=ids[1],stat=2,wtest=g[1])
        }
      },digits=4,na='-',striped=TRUE)
      output$plot <- shiny::renderPlot({
        kind <- shiny::req(input$kind)
        .guiNeed(kind %in% .guiViews(binary()),'Select a view for this response.')
        if (kind=='roc') {
          a <- selected()
          g <- group()
          keep <- rocLabels(a) %in% page()
          title <- if (length(page())==1L) page() else 'ROC'
          .rocModels(x,p=a$modelID[keep],wtest=g,smooth=isTRUE(input$smooth),
                     byID=individual(),grid=layout(),main=title)
        } else if (!kind %in% c('stats','thresholds')) {
          .guiEvalPlot(ev(),kind,input$stat)
        }
      },res=108,height=function() {
        shape <- layout()
        if (prod(shape)==1L) 490 else max(360,shape[1]*310)
      })
    } else {
      output$weightBy <- shiny::renderUI({
        stats <- .guiScores(binary())
        shiny::selectInput(ns('score'),'Weight statistic',
          c(stats::setNames('auto',paste('Default',stats[1])),stats,'Custom weights'='manual'))
      })
      output$weightData <- shiny::renderUI({
        parts <- c('Automatic'='auto',.guiPartitions(selected()))
        last <- intersect(shiny::isolate(input$weightGroup),unname(parts))
        shiny::selectInput(ns('weightGroup'),'Evaluation for weights',parts,
          selected=if (length(last)) last[1] else 'auto')
      })
      settings <- shiny::reactive({
        if (ensemble()) .guiEnsemble(selected(),binary(),input)
      })
      output$command <- shiny::renderText({
        shiny::req(ensemble())
        call <- if (response) 'getResponseCurve' else 'getVarImp'
        size <- if (response) paste0(', size=',shiny::req(input$size)) else ''
        paste0(call,'(m, id="ensemble"',size,', setting=',paste(deparse(settings()),collapse='\n'),')')
      })
      if (!response) output$metrics <- shiny::renderUI(shiny::selectInput(ns('metric'),'Metric',
        c('Correlation'='corTest',if (binary()) c('AUC'='AUCtest'))))
      # Keep the numerical work independent of colours, metrics, predictor
      # selection, window size and other purely graphical changes.
      result <- shiny::reactive({
        a <- selected()
        ids <- a$modelID
        setting <- settings()
        if (ensemble()) ids <- 'ensemble'
        if (response) {
          size <- shiny::req(input$size)
          .guiNeed(is.finite(size) && size>=2 && size<=1000 && size==floor(size),
                   'Use a whole number between 2 and 1000 for the response grid.')
          getResponseCurve(x,id=ids,size=size,setting=setting)
        } else {
          g <- if (!ensemble()) 'pooled'
          if (!ensemble()) {
            stored <- vapply(seq_len(nrow(a)),function(i)
              length(x@models[[as.character(a$species[i])]][[as.character(a$method[i])]][[as.character(a$modelID[i])]]@varImportance)>0L,
              logical(1))
            .guiNeed(all(stored),'Some fits have no saved importance. Select other IDs, choose Ensemble or fit with var.importance=TRUE.')
          }
          getVarImp(x,id=ids,wtest=g,setting=setting)
        }
      })
      output$plot <- shiny::renderPlot({
        z <- result()
        .guiNeed(!is.null(z),'No diagnostic result for these models and records.')
        if (response) {
          plot(z,y=page(),gg=FALSE,mean=ensemble() || isTRUE(input$average),
               confidence=isTRUE(input$spread))
        } else {
          metric <- shiny::req(input$metric)
          .guiNeed(metric=='corTest' || binary(),'Choose correlation for a non-binary response.')
          plot(z,y=metric,gg=FALSE,confidence=isTRUE(input$spread))
        }
      },res=108)
    }
  })
}

.guiEvalPlot <- function(ev,kind,stat) {
  y <- ev@observed
  p <- ev@predicted
  ok <- is.finite(p) & is.finite(y)
  .guiNeed(any(ok),'No finite predictions in this evaluation.')
  if (kind %in% c('observed','residuals')) {
    residual <- kind=='residuals'
    graphics::plot.default(p[ok],if (residual) y[ok]-p[ok] else y[ok],
      pch=16,col='#0B746DA0',xlab='Predicted',ylab=if (residual) 'Residual' else 'Observed',
      las=1,bty='l')
    if (residual) abline(h=0,lty=2) else abline(0,1,lty=2)
  } else if (kind=='calibration') {
    plot(calibration(ev))
  } else if (kind=='threshold') {
    plot(ev,shiny::req(stat),smooth=FALSE,col='#00746D',lwd=2)
  } else {
    n <- min(sum(y[ok]==0),sum(y[ok]==1))
    .guiNeed(n>=if (kind=='density') 2 else 1,'Too few observations in one class for this plot.')
    if (kind=='density') density(ev,col=c('#00746D','#BF501E'),xlab='Prediction')
    else if (kind=='box') boxplot(ev,col=c('#E7AD91','#78BFB6'),ylab='Prediction')
  }
}

if (!isGeneric("gui")) {
  setGeneric("gui", function(x,...) standardGeneric("gui"))
}

setMethod('gui',signature('sdmModels'),
          function(x,...) .gui.sdm(x,...)
)
