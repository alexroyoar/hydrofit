#' Daily Precipitation Series
#'
#' A dataset containing daily precipitation series (in mm) for 10 meteorological 
#' stations in Spain, retrieved from the European Climate Assessment & Dataset (ECA&D) 
#' project. The data cover the period from March 1, 1924, to March 31, 2026.
#'
#' @format A data frame (time series matrix) where:
#' \describe{
#'   \item{rownames}{Dates in ISO format (YYYY-MM-DD).}
#'   \item{colnames}{Station identifiers (SOUID - Source ID).}
#' }
#' 
#' @details 
#' The data have been pre-processed to convert the original ECA&D units 
#' (0.1 mm) into millimeters (mm). Missing values, originally coded as -9999, 
#' have been converted to `NA`.
#'
#' @section Data Policy and Usage:
#' These data are strictly for non-commercial research and educational projects. 
#' Scientific results based on these data must be submitted for publication 
#' in the open literature without delay.
#'
#' @source \url{https://www.ecad.eu}
#'
#' @references 
#' Klein Tank, A.M.G. and Coauthors, 2002. Daily dataset of 20th-century surface 
#' air temperature and precipitation series for the European Climate Assessment. 
#' Int. J. of Climatol., 22, 1441-1453.
#'
"pluvio"


#' Metadata for ECA&D Stations
#'
#' Technical information regarding the meteorological stations included in the 
#' `pluvio` dataset, including geographical location and altitude.
#'
#' @format A data frame with 10 rows and the following columns:
#' \describe{
#'   \item{ID}{Unique Source Identifier (SOUID).}
#'   \item{Name}{Official station name (e.g., VALENCIA).}
#'   \item{Country}{Country code (ES for Spain).}
#'   \item{Lat}{Latitude in decimal degrees (WGS84 standard).}
#'   \item{Lon}{Longitude in decimal degrees (WGS84 standard).}
#'   \item{Alt}{Station altitude in meters above sea level.}
#' }
#'
#' @note 
#' Original coordinates in sexagesimal format (+DD:MM:SS) have been 
#' converted to decimal format to facilitate use with GIS tools and 
#' R mapping packages.
#'
#' @source \url{https://www.ecad.eu}
#' 
#' @references 
#' Klein Tank, A.M.G. and Coauthors, 2002. Daily dataset of 20th-century surface 
#' air temperature and precipitation series for the European Climate Assessment. 
#' Int. J. of Climatol., 22, 1441-1453.
#'
"metadata"