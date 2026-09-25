#' @title calcSchulteUebbing
#' @description Critical nitrogen surplus of Schulte-Uebbing et al. 2022 on the MAgPIE 0.5 degree land grid,
#' in the cells where they computed it and NA everywhere else.
#'
#' Schulte-Uebbing et al. derive critical N surpluses only for arable land and intensively managed grassland;
#' extensively managed grassland is held constant in their method, and some cells could not be solved. Their
#' grid is therefore NA on about 57% of MAgPIE land cells (30% of MAgPIE agricultural area in 2010), mostly
#' extensive rangeland. Earlier versions of this function filled those cells by inverse distance weighting over
#' the whole globe, which assigned a boundary the source never defines (most of the fill came from cells more
#' than 5 degrees away). Downstream code has to treat NA as "no boundary", not as zero.
#'
#' @author Michael Crawford
#'
#' @return a magpie object containing critical nitrogen surplus (NA where Schulte-Uebbing et al. give none)
#'
#' @examples
#'
#' \dontrun{
#'   calcOutput("SchulteUebbing", warnNA = FALSE)
#' }

calcSchulteUebbing <- function() {

  # Their values, on the cells where they exist
  suData <- readSource("SchulteUebbing")
  stopifnot(magclass::nyears(suData) == 1, magclass::ndata(suData) == 1)   # as.vector below is then cell order
  sourceCoords <- magclass::getCoords(suData)
  sourceValues <- as.vector(suData)
  has <- !is.na(sourceValues)

  # MAgPIE land cells, built exactly as the earlier interpolating version did (fresh raster on the template
  # geometry, land cells set, ocean NA) so that the object keeps the same cells, order and names. as.magpie
  # drops all-NA raster cells, so land cells carry a placeholder and the NAs are written afterwards.
  template <- madrat::calcOutput("LandArea", aggregate = FALSE)
  template[, , ] <- 0
  template <- magclass::as.SpatRaster(template)

  landRaster <- terra::rast(nrows = nrow(template), ncols = ncol(template),
                            xmin = terra::xmin(template), xmax = terra::xmax(template),
                            ymin = terra::ymin(template), ymax = terra::ymax(template))
  terra::crs(landRaster) <- terra::crs(template)
  terra::values(landRaster) <- NA
  mask <- !is.na(terra::values(template))
  terra::values(landRaster)[mask] <- 0

  out <- as.magpie(landRaster) |>
    magclass::setYears(nm = "y2010") |>
    magclass::collapseDim("data1")
  out[, , ] <- NA

  key <- function(x, y) paste(round(x, 2), round(y, 2))
  outCoords <- magclass::getCoords(out)
  idx <- match(key(sourceCoords$x[has], sourceCoords$y[has]), key(outCoords$x, outCoords$y))
  if (anyNA(idx)) {
    stop(sum(is.na(idx)), " Schulte-Uebbing cells are not MAgPIE land cells")
  }
  out[idx, , ] <- sourceValues[has]

  getNames(out) <- "Critical nitrogen surplus"

  list(x            = out,
       weight       = NULL,
       unit         = "kg N ha-1 yr-1",
       min          = -395.96,
       description  = "Critical nitrogen surplus from Schulte-Uebbing et al. 2022 (NA where they give none)",
       isocountries = FALSE)
}
