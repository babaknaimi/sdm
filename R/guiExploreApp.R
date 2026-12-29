# Interactive training-data diagnostics for gui(sdmdata)
# Date (last update): Dec. 2026
# Version 1.1
# Licence GPL v3
#--------

.guiExplorePanel <- function(x) {
  vars <- .guiExploreVars(x)
  if (!length(vars)) return(NULL)
  ns <- shiny::NS('explore')
  groups <- .guiExploreGroups(x)
  spatial <- !is.null(x@info) && !is.null(x@info@coords)
  show <- function(condition,...) shiny::conditionalPanel(condition,...,ns=ns)
  multi <- function(id,label,choices,n=4L) {
    shiny::selectizeInput(ns(id),label,choices,selected=choices[seq_len(min(length(choices),n))],
      multiple=TRUE,options=list(maxItems=8,plugins=list('remove_button')))
  }
  brush <- function(id) shiny::plotOutput(ns(id),height='350px',
    dblclick=ns('clear_brush'),brush=shiny::brushOpts(ns(paste0(id,'_brush')),delay=180,fill='#00766F',stroke='#00766F'))
  caption <- function(...) shiny::div(class='sdm-caption',...)
  controls <- shiny::div(class='sdm-card sdm-controls',
    show("input.view != 'species'",
      shiny::selectInput(ns('species'),'Species',x@species.names),
      shiny::selectInput(ns('role'),'Training records',c('All with a response'='all')),
      if (length(groups)>1L) shiny::tagList(
        shiny::selectInput(ns('group'),'Group by',groups),
        show("input.group != 'response'",
          shiny::selectizeInput(ns('levels'),'Group levels',NULL,multiple=TRUE,
            options=list(placeholder='All levels',plugins=list('remove_button')))))),
    show("input.view == 'species'",multi('spp','Responses (up to 8)',x@species.names)),
    show("input.view != 'linked'",
      multi('vars','Predictors (up to 8)',vars),
      shiny::selectInput(ns('engine'),'Plot with',c('Automatic'='auto','Base R'='base','GGally'='GGally'))),
    show("input.view == 'linked'",
      shiny::selectInput(ns('xvar'),'Horizontal axis',vars),
      shiny::selectInput(ns('yvar'),'Vertical axis',vars,selected=vars[min(2L,length(vars))]),
      shiny::selectInput(ns('trend'),'Trend for numeric axes',c('None'='none','Linear'='linear','LOWESS'='smooth'))),
    show("input.view != 'species'",
      shiny::selectInput(ns('method'),'Correlation',c('Pearson'='pearson','Spearman'='spearman')),
      shiny::div(class='sdm-actions',shiny::actionButton(ns('clear'),'Clear selection'),
        shiny::downloadButton(ns('ids'),'Save IDs'))))
  views <- shiny::tabsetPanel(id=ns('view'),type='pills',
    shiny::tabPanel('Predictor pairs',value='pairs',
      caption(shiny::textOutput(ns('matrix_note'))),
      shiny::plotOutput(ns('matrix'),click=ns('cell'),height='570px')),
    shiny::tabPanel('Species vs predictors',value='species',
      caption(shiny::textOutput(ns('duo_note'))),
      shiny::plotOutput(ns('duo'),click=ns('duo_cell'),height='480px')),
    if (length(vars)>1L) shiny::tabPanel('Linked views',value='linked',
      caption(if (spatial) 'Drag a rectangle in either plot to select the same records in both. '
        else 'Drag a rectangle to select records. ',
        'Double-click to clear. The selection follows record IDs across changes of axes. Dashed lines show the overall trend.'),
      shiny::div(class='sdm-linked',
        shiny::div(shiny::strong('Environmental space'),brush('env')),
        if (spatial) shiny::div(shiny::strong('Sampling coordinates'),brush('map'))),
      shiny::tableOutput(ns('stats'))))
  shiny::tabPanel('Explore',shiny::div(class='sdm-panel',controls,
    shiny::div(class='sdm-card sdm-results sdm-views',
      show("input.view != 'species'",
        shiny::div(class='sdm-records','aria-live'='polite',shiny::textOutput(ns('status'))),
        shiny::uiOutput(ns('key'))),
      views)))
}

.guiExploreServer <- function(x,detail) {
  shiny::moduleServer('explore',function(input,output,session) {
    check <- function(expr) tryCatch(expr,error=function(e) {
      if (inherits(e,'shiny.silent.error')) stop(e)
      .guiNeed(FALSE,conditionMessage(e))
    })
    vars <- shiny::reactive({
      v <- input$vars
      .guiNeed(length(v)>0L && length(v)<=8L && all(v %in% .guiExploreVars(x)),
               'Choose one to eight predictors.')
      v
    })
    records <- shiny::reactive({
      g <- if (is.null(input$group)) 'response' else input$group
      check(.guiExploreData(x,shiny::req(input$species),g))
    })
    shiny::observeEvent(records(),{
      a <- records()
      roles <- c('All with a response'='all')
      if (a$occurrence) {
        y <- levels(droplevels(a$y))
        if ('Background' %in% y && length(y)>1L) roles <- c(roles,'Exclude background'='observed')
        if (length(y)>1L) roles <- c(roles,stats::setNames(y,y))
      }
      shiny::updateSelectInput(session,'role',choices=roles,selected='all')
      if (length(.guiExploreGroups(x))>1L)
        shiny::updateSelectizeInput(session,'levels',choices=sort(unique(a$group)),selected=character())
    })
    data <- shiny::reactive({
      a <- records()
      use <- .guiExploreKeep(a,shiny::req(input$role),input$levels)
      .guiNeed(any(use),'No training records match. Clear a filter or choose another species.')
      .guiExploreSubset(a,use)
    })
    key <- shiny::reactive(check(.guiExploreKey(data())))
    chosen <- shiny::reactiveVal(NULL)
    reset <- function(id) session$resetBrush(session$ns(paste0(id,'_brush')))
    clear <- function() {
      chosen(NULL)
      reset('env')
      reset('map')
    }
    shiny::observeEvent(input$clear,clear())
    shiny::observeEvent(input$clear_brush,clear())
    shiny::observeEvent(list(input$species,input$group,input$levels,input$role),
      clear(),ignoreInit=TRUE,priority=10)
    shiny::observeEvent(list(input$xvar,input$yvar),
      reset('env'),ignoreInit=TRUE)
    selected <- shiny::reactive({
      if (!is.null(chosen())) data()$id %in% chosen()$id
    })
    output$status <- shiny::renderText({
      a <- data()
      s <- chosen()
      label <- paste(length(a$id),'training records')
      if (!is.null(s)) label <- paste0(label,'  |  ',sum(selected()),' selected  |  ',s$label)
      label
    })
    output$ids <- shiny::downloadHandler(filename='sdm-records.csv',content=function(file) {
      id <- data()$id
      if (!is.null(selected())) id <- id[selected()]
      write.csv(data.frame(rID=id),file,row.names=FALSE)
    })
    output$key <- shiny::renderUI({
      k <- key()
      marks <- c('16'='\u25CF','17'='\u25B2','15'='\u25A0','18'='\u25C6','3'='+',
                 '8'='*','1'='\u25CB','2'='\u25B3','0'='\u25A1','5'='\u25C7')
      item <- function(label,col,mark) shiny::span(shiny::strong(style=paste0('color:',col),mark),label)
      linked <- identical(input$view,'linked')
      items <- lapply(seq_along(k$labels),function(i)
        item(k$labels[i],k$col[i],if (linked) marks[as.character(k$pch[i])] else '\u25CF'))
      shiny::div(class='sdm-key',items)
    })

    # The renderer may fall back on complex data. Enable cell clicks only
    # when the actual plot uses one addressable base graphics region.
    matrixEngine <- shiny::reactiveVal(NULL)
    duoEngine <- shiny::reactiveVal(NULL)
    note <- function(engine) {
      if (engine=='GGally') 'GGally. '
      else if (identical(input$engine,'base')) 'Base R. '
      else 'Base R (GGally unavailable or unsuitable for these data). '
    }
    output$matrix_note <- shiny::renderText({
      engine <- shiny::req(matrixEngine())
      paste0(note(engine),if (length(vars())>1L) 'Numeric pairs show correlation and the number of complete records. ',
        if (length(vars())==1L) 'Click the cell to inspect this predictor in Distributions.'
        else if (engine=='base') 'Click a diagonal cell for a distribution or another cell for linked views.'
        else 'Choose Base R to open a pair by clicking its cell.')
    })
    output$duo_note <- shiny::renderText({
      engine <- shiny::req(duoEngine())
      paste0(note(engine),'Each row uses the available training records for that species. ',
        if (engine=='base') 'Click a cell to inspect the distribution by response.'
        else 'Choose Base R to open a cell in Distributions.')
    })
    output$matrix <- shiny::renderPlot({
      engine <- check(.guiMatrixPlot(data()$d[,vars(),drop=FALSE],key(),shiny::req(input$method),
                                     selected=selected(),engine=shiny::req(input$engine)))
      matrixEngine(engine)
      invisible(NULL)
    },res=108)
    shiny::observeEvent(input$cell,{
      if (!identical(matrixEngine(),'base')) return()
      v <- .guiMatrixCell(input$cell,vars())
      if (is.null(v)) return()
      if (v[1]==v[2]) detail(input$species,v[1])
      else {
        shiny::updateSelectInput(session,'xvar',selected=v[1])
        shiny::updateSelectInput(session,'yvar',selected=v[2])
        shiny::updateTabsetPanel(session,'view',selected='linked')
      }
    })
    output$duo <- shiny::renderPlot({
      spp <- input$spp
      .guiNeed(length(spp)>0L && length(spp)<=8L && all(spp %in% x@species.names),
               'Choose one to eight responses.')
      d <- .guiTrain(x,c('rID',vars()))
      y <- lapply(spp,function(sp) .guiResponse(x,sp,d$rID))
      names(y) <- spp
      engine <- check(.guiMatrixPlot(d[,vars(),drop=FALSE],responses=y,engine=shiny::req(input$engine)))
      duoEngine(engine)
      invisible(NULL)
    },res=108)
    shiny::observeEvent(input$duo_cell,{
      if (!identical(duoEngine(),'base')) return()
      v <- .guiMatrixCell(input$duo_cell,vars(),input$spp)
      if (!is.null(v)) detail(v[2],v[1])
    })

    pair <- shiny::reactive({
      v <- c(shiny::req(input$xvar),shiny::req(input$yvar))
      check(.guiPair(data(),v))
    })
    shiny::observeEvent(input$env_brush,{
      chosen(.guiBrush(data(),pair(),input$env_brush,'env'))
      reset('map')
    })
    shiny::observeEvent(input$map_brush,{
      if (is.null(data()$xy)) return()
      chosen(.guiBrush(data(),NULL,input$map_brush,'map'))
      reset('env')
    })
    output$env <- shiny::renderPlot({
      check(.guiScatterPlot(pair(),key(),selected(),trend=shiny::req(input$trend)))
    },res=108)
    output$map <- shiny::renderPlot({
      a <- shiny::req(data()$xy)
      p <- list(x=a[,1],y=a[,2],xlab='X',ylab='Y')
      check(.guiScatterPlot(p,key(),selected(),map=TRUE))
    },res=108)
    output$stats <- shiny::renderTable({
      .guiPairStats(pair(),key()$group,selected(),shiny::req(input$method))
    },digits=3,striped=TRUE,na='NA')
  })
}
