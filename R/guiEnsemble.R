# Ensemble controls for the two model diagnostics
# Date (last update): Dec. 2026
# Version 1.0
# Licence GPL v3
#--------

.guiWeighted <- c('weighted','mean-weighted','median-weighted')
.guiThresholdStats <- c('TSS','Kappa','sensitivity','specificity','NMI','phi','ppv','npv','ccr')

.guiEnsemblePanel <- function(ns) {
  shiny::conditionalPanel("input.mode == 'ensemble'",ns=ns,
    shiny::div(class='sdm-ensemble',
      shiny::selectInput(ns('method'),'Combine predictions',
        c('Weighted mean'='weighted','Mean'='unweighted','Median'='median',
          'Method means, weighted'='mean-weighted','Method means, equal'='mean-unweighted',
          'Method medians, weighted'='median-weighted','Method medians, equal'='median-unweighted')),
      shiny::conditionalPanel("['weighted','mean-weighted','median-weighted'].includes(input.method)",ns=ns,
        shiny::uiOutput(ns('weightBy')),
        shiny::conditionalPanel("input.score == 'manual'",ns=ns,
          shiny::textInput(ns('weights'),'Weights by ID',placeholder='1=0.5, 2=0.3, 3=0.2')),
        shiny::conditionalPanel("input.score != 'manual'",ns=ns,
          shiny::uiOutput(ns('weightData')),
          shiny::conditionalPanel("['TSS','Kappa','sensitivity','specificity','NMI','phi','ppv','npv','ccr'].includes(input.score)",ns=ns,
            shiny::selectInput(ns('opt'),'Threshold rule',selected='2',
              stats::setNames(1:15,c('Specificity = sensitivity','Maximise sensitivity + specificity',
                'Minimise cost','Minimum ROC distance','Maximum Kappa','Maximum PPV + NPV',
                'PPV = NPV','Maximum NMI','Maximum CCR','Prevalence','Maximum MCC','P10','P5','P1','P0'))))),
        shiny::numericInput(ns('power'),'Weight exponent',value=1,step=.25))))
}

.guiManualWeights <- function(text,ids) {
  # Require explicit IDs so filtering cannot silently transfer a weight.
  msg <- 'Supply one finite weight for each selected ID, for example 1=0.6, 2=0.4.'
  .guiNeed(length(text)==1L && nzchar(trimws(text)),msg)
  fields <- strsplit(strsplit(text,',',fixed=TRUE)[[1]],'=',fixed=TRUE)
  .guiNeed(length(fields)==length(ids) && all(lengths(fields)==2L),msg)
  key <- trimws(vapply(fields,'[',character(1),1L))
  value <- suppressWarnings(as.numeric(vapply(fields,'[',character(1),2L)))
  .guiNeed(setequal(key,as.character(ids)) && all(is.finite(value)),msg)
  stats::setNames(value[match(as.character(ids),key)],as.character(ids))
}

.guiEnsemble <- function(a,binary,input) {
  ids <- a$modelID
  .guiNeed(length(ids)>=2L,'An ensemble needs at least two fitted models for the same species.')
  method <- shiny::req(input$method)
  .guiNeed(method %in% c(.guiWeighted,'unweighted','median','mean-unweighted','median-unweighted'),
           'Select an ensemble method.')
  s <- list(id=ids,method=method)
  if (!method %in% .guiWeighted) return(s)
  stat <- input$score
  if (identical(stat,'manual')) s$weight <- .guiManualWeights(input$weights,ids)
  else {
    if (length(stat) && stat!='auto') {
      .guiNeed(stat %in% .guiScores(binary),'Select a weight statistic for this response.')
      s$stat <- stat
      if (stat %in% .guiThresholdStats && length(input$opt)) {
        .guiNeed(input$opt %in% 1:15,'Select a threshold rule.')
        s$opt <- as.numeric(input$opt)
      }
    }
    group <- input$weightGroup
    if (length(group) && group!='auto') {
      .guiNeed(group %in% .guiPartitions(a),'Select a common evaluation dataset for the weights.')
      s$wtest <- group
    }
  }
  power <- input$power
  if (!is.null(power)) {
    .guiNeed(is.numeric(power) && length(power)==1L && is.finite(power),'Enter a finite weight exponent.')
    if (power!=1) s$power <- power
  }
  s
}

.guiScores <- function(binary) {
  if (binary) c('AUC','COR','Deviance',.guiThresholdStats)
  else c('RMSE','MAE','COR','Deviance')
}
