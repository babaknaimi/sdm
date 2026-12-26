\name{plot.sdmdata}
\alias{plot,sdmdata-method}
\alias{plot.sdmdata}
\title{Map species records}
\description{Show spatial records from \code{\link{sdmData}} in base
graphics or on an interactive Leaflet map.}
\usage{
\S4method{plot}{sdmdata}(x, y, sp=NULL, test=FALSE, col=NULL, xlab=NULL,
     ylab=NULL, main=NULL, xlim=NULL, ylim=NULL, pch=NULL, ...,
     interactive=FALSE, crs=NULL, target=NULL, legend=TRUE, tiles=TRUE, cex=1)
}
\arguments{
\item{x}{An \code{sdmdata} object with coordinates.}
\item{y}{Optional. A single-layer \code{SpatRaster} as a static backdrop,
\code{"map"} (default), or \code{"leaflet"} to request an interactive map.}
\item{sp}{Species names or indices. By default all species are shown.}
\item{test}{If true show only independent test records. Otherwise show all records.}
\item{col, pch}{Point colours and static symbols. For occurrence data the
order is presence, absence, background. In a presence-background pair two
styles refer to presence and background. For quantitative data, colours define a ramp.}
\item{xlab, ylab, main}{Axis labels and title for static maps.}
\item{xlim, ylim}{Static limits in map coordinates.}
\item{...}{Other graphical arguments to \code{plot.default}, such as \code{axes} or \code{asp}.}
\item{interactive}{Request an optional Leaflet widget. Without Leaflet,
a message is printed and a static map is drawn.}
\item{crs}{Source CRS for unlabelled coordinates, for example \code{"EPSG:4326"}
for known WGS84 longitude and latitude. Does not override stored metadata.}
\item{target}{Destination CRS for a static map. A labelled backdrop sets
this automatically. Source coordinates must have a known CRS for projection.}
\item{legend}{Show a key for each species.}
\item{tiles}{Use online OpenStreetMap tiles on the Leaflet map. Set to
\code{FALSE} to avoid tile requests or to add your own layers.}
\item{cex}{Positive multiplier for marker sizes.}
}
\details{
Locations are associated by record ID. A sampled background is drawn behind
the presences. A zero in a binary survey is treated as an absence unless the
record was identified as background by \code{sdmData}. Quantitative responses
with more than five unique values use four equal-width intervals.

A static plot uses native coordinates by default with equal units on projected
axes and an aspect correction at the centre latitude for geographic grids.
Unlabelled backdrops must already align with the data. A map without a known
CRS can be drawn in local coordinates. Leaflet requires a known source CRS
and locations within Web Mercator bounds. It transforms to WGS84 longitude
and latitude and provides a layer selector for multiple species.
Use \code{installAll("leaflet")} to enable this option.
}
\value{Invisibly \code{NULL} for a static plot or a Leaflet widget that can be extended with additional layers.}
\examples{
d <- data.frame(x=c(3,4,5,6), y=c(50,52,51,53), bird=c(1,1,0,0), z=1:4)
s <- sdmData(bird~z+coords(x+y), train=d, crs="EPSG:4326")
plot(s)
\dontrun{
plot(s, target="EPSG:3857")
plot(s, interactive=TRUE, tiles=FALSE)
}
}
\keyword{hplot}
