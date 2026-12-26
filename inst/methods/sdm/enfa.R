# Ecological niche factor analysis
# Date (last update): Dec. 2026
# Version 1.0
# Licence GPL v3
#-------------
methodInfo <- list(name=c('enfa','ENFA'),
                   packages=NULL,
                   modelTypes=c('pa','pb'),
                   fitParams=list(data='sdmDataFrame',v='sdmVariables'),
                   fitSettings=list(availability='auto',nf=1),
                   fitFunction='.fitENFA',
                   settingRules=NULL,
                   tuneParams=NULL,
                   predictParams=list(object='model',newdata='sdmDataFrame'),
                   predictSettings=NULL,
                   predictFunction='.predictENFA',
                   title='Ecological niche factor analysis',
                   authors=c('A. H. Hirzel','J. Hausser','D. Chessel','N. Perrin'),
                   description='Exploratory relative habitat suitability from marginality and specialization axes. Select a representative availability sample. Scores are not occurrence probabilities.')
