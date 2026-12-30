\name{sdmData}

\alias{sdmData}
\alias{sdmData,ANY,data.frame,missing-method}
\alias{sdmData,data.frame,formula,missing-method}
\alias{sdmData,data.frame,missing,missing-method}

\alias{sdmData,ANY,data.frame,missing,missing-method}

\alias{sdmData,ANY,SpatialPoints,missing-method}
\alias{sdmData,ANY,SpatialPoints,Raster-method}
\alias{sdmData,ANY,SpatVector,SpatRaster-method}
\alias{sdmData,ANY,data.frame,SpatRaster-method}
\alias{sf-class}
\alias{sdmData,ANY,sf,missing-method}
\alias{sdmData,ANY,sf,SpatRaster-method}

\title{Creating sdmdata object}

\description{
Creates an \code{sdmdata} object that holds (single or multiple) species records  and explanatory variables. In addition, more information such as spatial coordinates, time, grouping variables, and metadata (e.g., author, date, reference, etc.) can be included.
}

\usage{
sdmData(formula, train, predictors, test, bg, filename, crs, impute, metadata,
        responseType = NULL, ...)
}

\arguments{
  \item{formula}{specifies which species and explanatory variables should be taken from the input data.  Other information (e.g., spatial coordinates, grouping variables, time, etc.) can be determined as well}
  \item{train}{training data containing species observations as a \code{data.frame}, an \code{sf} point object, or \code{SpatVector}, or \code{SpatialPoints}, or \code{SpatialPointsDataFrames}. It may contain predictor variables as well}
  \item{test}{independent test data with the same structure as the train data}
  \item{predictors}{ explanatory variables (predictors), defined as a raster object (\code{RasterStack} or \code{RasterBrick} or \code{SpatRaster}). Required if train data only contain species records, or background or pseudo-absence records should be generated}
  
  
  \item{bg}{background data (pseudo-absence), as a data.frame. It can also be a list containing the settings to generate background data (a Raster object is required in the predictors argument) or output of background function}
  \item{filename}{Optional path for saving the returned object with \code{\link{write.sdm}}. The extension \code{.sdd} is appended if absent.}
  \item{crs}{Optional source coordinate reference system (CRS) for unlabelled points or coordinate tables, for example \code{crs="EPSG:4326"} for WGS 84 longitude and latitude in degrees.}
  \item{impute}{logical or character (default: "neighbor"), specifies whether missing values for predictor variables should be imputed. It can be a character specifying the imputation method.}
  \item{metadata}{Additional arguments (optional) that are used to create a metadata object. See details }
  \item{responseType}{Optional character string specifying \code{"occurrence"}, \code{"count"} or \code{"continuous"}. A single unnamed type applies to every response. A named character vector sets the type separately for the specified responses. When omitted, or for any unspecified species, the type is inferred.}
  \item{...}{Pass \code{overwrite=TRUE} to replace an existing file. By default an existing file is protected.}
  }
\details{
Missing values are checked in the selected responses, predictors and retained fields, including coordinates and time. A missing entry in an unused column does not remove a record. With an explicit set of raster predictors, a missing cell in an unused layer does not trigger neighbour imputation. A dot in the formula can select additional predictors. Duplicate detection still compares the original rows.

With neighbour imputation, a missing raster record uses one randomly selected
adjacent cell with complete values for the requested predictors. Repeated
locations have separate draws in input order. The function reads distinct
neighbouring cells in batches and leaves the original raster unchanged.
Records with no complete neighbour remain missing and are excluded.


With raster predictors, \code{bg = list(method = "gRandom", n = 100, remove = TRUE)} excludes cells with at least one training presence across the selected species. The default \code{remove = FALSE} allows these cells. Independent test points do not determine the exclusions. For environmental sampling, \code{bg = list(method = "eRandom", n = 100)} selects distinct cells by default. Use \code{replace = TRUE} in that list to permit repeated draws in undersized classes. These draws are retained as separate records. See \code{\link{background}}.

The S3 class \code{sf} is registered for method dispatch so that simple feature point data can be used as \code{train}. Use one point geometry per record. The attributes supply the response and any tabular predictors.

For raster predictors, a labelled point dataset retains its own source CRS even when \code{crs} is supplied. When both CRSs are known, points are transformed into the raster CRS before extraction if the two CRSs differ, even if the original coordinates overlap the raster.

When either CRS is missing, \code{sdmData} uses the original coordinates if at least one point falls inside the raster. It records that assumption in \code{object@errorLog}. Overlap alone cannot confirm a common CRS. The function warns when fewer than half of the finite locations overlap, or when the units look inconsistent. Examples include an unlabelled grid extending well beyond geographic limits for labelled longitude and latitude points, and unlabelled locations outside the valid angular range of a geographic grid.

An additional check catches a small cluster of possible longitude and latitude coordinates on a much larger grid. A warning is issued when those points span less than one percent of each axis and the grid spans more than 3600 units horizontally or 1800 vertically. These checks are heuristics. They do not assign a CRS or change which points are extracted.

Stored coordinates use the raster CRS when known. If it is missing, a common declared point CRS is retained when all point groups are labelled and there is no separate background. Otherwise the stored CRS is blank. The input raster is unchanged. If training and independent test points carry different known CRSs, define the raster CRS so they can be aligned.

Training and independent test points are checked separately. Points outside the raster are removed. A dataset with no overlapping points stops the call.

For measured responses, give the variable names on the left of the formula. Use \code{responseType} to resolve ambiguous values before storage. For example, \code{responseType="count"} preserves non-negative whole counts even when the training sample contains only zero and one and the test sample contains larger values. \code{responseType="continuous"} preserves finite numeric measurements, including integers and signed values. The same type is checked across training and independent test records. Background points cannot supply measured counts or continuous responses.

With \code{responseType="occurrence"}, one indicates presence and zero or minus one indicates absence. The default inference interprets numeric \code{0/1} and \code{-1/1} pairs as occurrence data. Other non-negative whole numbers are generally interpreted as counts. The response type determines the default modelling family. The \code{distribution} argument to \code{\link{sdm}} or \code{\link{sdmSetting}} selects a compatible family at fitting time.

sdmData creates a data object, for single or multiple species. It can automatically detect the variables containing species data (if a data.frame is provided in \code{train}), but it is recommended to use formula through which all species (in the left hand side, e.g., sp1+sp2+sp3 ~ .), and the explanatory variables (in the right hand side) can be determined. If there are additional information such as spatial coordinates, time, or some variables based on which the observations can be grouped, they can be determined in the right hand side of the formula in a flexible way (e.g., \code{~ . + coords(x+y) + g(var)}; This right hand side formula, simply determines all variables (\code{.}) + \code{x} and \code{y} as spatial coordinates + grouping observations based on the variable \code{var}; for grouping, the variable (\code{var} in this example) should be categorical, i.e., \code{factor} ).

Additional items can be provided as a list in the \code{metadata} argument including:
\code{author}, \code{website}, \code{citation}, \code{help}, \code{description}, \code{date}, and \code{license}

}

\value{
 an object of class \code{sdmdata}
}

\references{
Naimi, B., Araujo, M.B. (2016) sdm: a reproducible and extensible R platform for species distribution modelling, Ecography, 39:368-375, DOI: 10.1111/ecog.01881
}

\author{Babak Naimi \email{naimi.b@gmail.com}

\url{https://www.r-gis.net/}

\url{https://www.biogeoinformatics.org/}
}

\examples{
train <- data.frame(n=c(0,1,1,0), temp=c(-1,1,-1,1), bio=1:4)
test <- data.frame(n=c(0,2), temp=c(-0.2,0.5), bio=5:6)
d <- sdmData(n + temp ~ bio, train=train, test=test,
             responseType=c(n="count", temp="continuous"))
as.data.frame(d)

\dontrun{
# Example 1: a data.frame containing records for a species (sp) and two predictors (b15 & NDVI):

file <- system.file("external/pa_df.csv", package = "sdm")

df <- read.csv(file = file)

head(x = df) 

d <- sdmData(formula = sp ~ b15 + NDVI, train = df)

d

# or simply:
d <- sdmData(formula = sp ~., train = df)

d

#--------
# if formula is not specified, function tries to detect species and covariates, it works well only
# if dataset contains no additional columns but species and covariates!

d <- sdmData(train = df)

d

# # only right hand side of the formula is specified (one covariate), so the function detects species:
d <- sdmData(~ NDVI, train = df) 

d 

#----------
###########
# Example 2: a data.frame containing presence-absence records for 1 species, 4 covariates, and 
# x, y coordinates:

file <- system.file("external/pa_df_with_xy.csv", package="sdm")

df <- read.csv(file)

head(df) 

d <- sdmData(sp~b15+NDVI+categoric1+categoric2+coords(x+y),train=df) 

d
#----
# categoric1 and categoric2 are categorical variables (factors), if not sure the data.frame has 
# them as factor, it can be specified in the formula:
d <- sdmData(formula = sp ~ b15 + NDVI + f(categoric1) + f(categoric2) + coords(x + y), train = df) 

d
# more simple forms of the formula:
d <- sdmData(formula = sp ~. + coords(x + y), train = df) 

d

d <- sdmData(~. + coords(x + y), train = df)  # function detects the species

d
##############
# Example 3: a data.frame containing presence-absence records for 10 species:

file <- system.file("external/multi_pa_df.csv", package = "sdm")

df <- read.csv(file = file)

head(x = df) 

# in the following formula, spatial coordinates columns are specified, and the rest is asked to
# be detected by the function:
d <- sdmData(~. + coords(x + y), train = df)  

d

#--- or it can be customized which species and which covariates are needed:
d <- sdmData(formula = sp1 + sp2 + sp3 ~ b15 + NDVI + f(categoric1) + coords(x + y), train = df) 

d # 3 species, 3 covariates, and coordinates
# just be careful that if you put "." in the right hand side, while not all species columns or 
# additional columns (e.g., coordinates, time) are specified in the formula, then it takes those
# columns as covariates which is NOT right!

#########
# Example 4: Spatial data:

file <- system.file("external/pa_spatial_points.shp", package = "sdm") # path to a shapefile

# use the vect function in terra to read the shapefile:

p <- vect(x = file)

class(x = p) # a "SpatVector"

plot(x = p)

head(x = p) # it contains data for 3 species

# presence-absence plot for the first species (i.e., sp1)

plot(x = p[p$sp1 == 1,], col = 'blue', pch = 16, main = 'Presence-Absence for sp1')

points(x = p[p$sp1 == 0,], col = 'red', pch = 16)


# Let's read raster dataset containing predictor variables for this study area:

file <- system.file("external/predictors.tif", package = "sdm") # path to a raster object

r <- rast(x = file)

r # a SpatRaster object including 2 rasters (covariates)

plot(x = r)

# now, we can use the species points and predictor rasters in sdmData function:

d <- sdmData(formula = sp1 + sp2 + sp3 ~ b15 + NDVI, train = p, predictors = r)

d

##################
# Example 5: presence-only records:


file <- system.file("external/po_spatial_points.shp", package = "sdm") # path to a shapefile

po <- vect(x = file)


head(x = po) # it contains data for one species (sp4) and the dataset has only presence records!


d <- sdmData(formula = sp4 ~ b15 + NDVI, train = po, predictors = r)

d # as you see in the type, the data is Presence-Only

### we can add another argument (i.e., bg) to generate background (pseudo-absence) records:

#------ in bg, we are going to provide a list containing the setting to generate background
#------ the setting includes n (number of background records), method (the method used for 
#------ background generation; gRandom refers to random in geographic space), and remove (whether 
#------ points located in presence sites should be removed).

d <- sdmData(formula = sp4 ~ b15 + NDVI, train = po, predictors = r, bg = list(n = 1000, method = 'gRandom'))

d       # as you see in the type, the data is Presence-Background

# you can alternatively, put a data.frame including background records in bg!
}
}

\keyword{spatial}
\keyword{data}
\keyword{species}
