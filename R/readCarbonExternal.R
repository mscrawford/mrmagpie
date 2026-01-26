#' @title readCarbonExternal
#' @description Read carbon density data from external DGVM sources (JSBACH3, JULES)
#'              stored in LPJmL CLM binary format
#' @author Michael Crawford
#'
#' @param subtype A colon-separated string specifying:
#'        dgvm:gcm:scenario:pool
#'        - dgvm: "JSBACH3" or "JULES"
#'        - gcm: "IPSL-CM6A-LR", "MPI-ESM1-2-HR", or "UKESM1-0-LL"
#'        - scenario: "historical", "ssp126", "ssp370", or "ssp585"
#'        - pool: "vegc", "soilc", or "litc"
#'        Example: "JSBACH3:MPI-ESM1-2-HR:historical:vegc"
#'
#' @return magpie object with carbon density data
#'
#' @examples
#' \dontrun{
#' readSource("CarbonExternal", subtype = "JSBACH3:MPI-ESM1-2-HR:historical:vegc")
#' }
#'
#' @importFrom madrat toolSplitSubtype
#' @importFrom magpiesets addLocation
#' @importFrom magclass collapseNames as.magpie clean_magpie collapseDim
#' @export

readCarbonExternal <- function(subtype = "JSBACH3:MPI-ESM1-2-HR:historical:vegc") {

  subtype <- toolSplitSubtype(subtype,
                              list(dgvm     = NULL,
                                   gcm      = NULL,
                                   scenario = NULL,
                                   pool     = NULL))

  # Construct the full path within the CarbonExternal source folder
  filename <- file.path(subtype$dgvm, subtype$gcm, subtype$scenario,
                        paste0(subtype$pool, "_natveg.clm"))

  if (!file.exists(filename)) {
    stop("File not found: ", filename,
         "\nExpected in: ", getwd())
  }

  # Custom CLM reader for the format used by Jens' conversion script
  # Header structure (all 4-byte integers except the name):
  # - name: 7 bytes "LPJ_OUT"
  # - version: 4 bytes (value: 3)
  # - order: 4 bytes (value: 4)
  # - firstyear: 4 bytes
  # - nyear: 4 bytes
  # - firstcell: 4 bytes (value: 0)
  # - ncell: 4 bytes (value: 67420)
  # - nbands: 4 bytes (value: 1)
  # - cellsize_lon: 4 bytes float
  # - scalar: 4 bytes float
  # - cellsize_lat: 4 bytes float
  # - datatype: 4 bytes (value: 3 = float)

  f <- file(filename, "rb")
  on.exit(close(f))

  # Read header
  name <- rawToChar(readBin(f, "raw", 7))
  if (name != "LPJ_OUT") {
    stop("Invalid CLM file: expected LPJ_OUT header, got ", name)
  }

  version   <- readBin(f, integer(), 1, size = 4)
  order     <- readBin(f, integer(), 1, size = 4)
  firstyear <- readBin(f, integer(), 1, size = 4)
  nyear     <- readBin(f, integer(), 1, size = 4)
  firstcell <- readBin(f, integer(), 1, size = 4)
  ncell     <- readBin(f, integer(), 1, size = 4)
  nbands    <- readBin(f, integer(), 1, size = 4)

  # Skip cellsize_lon, scalar, cellsize_lat (3 floats = 12 bytes)
  readBin(f, numeric(), 3, size = 4)

  datatype <- readBin(f, integer(), 1, size = 4)

  # Read data (float array: ncell * nyear * nbands)
  ndata <- ncell * nyear * nbands
  data <- readBin(f, numeric(), ndata, size = 4)

  # Reshape to array: cells x years x bands
  data <- array(data, dim = c(ncell, nyear, nbands))

  # Convert to magpie object
  years <- paste0("y", seq(firstyear, firstyear + nyear - 1))
  dimnames(data) <- list(cell = 1:ncell, year = years, band = 1:nbands)

  x <- as.magpie(data, spatial = 1)
  x <- collapseNames(x)

  # Add location information based on LPJmL cell ordering
  x <- collapseDim(addLocation(x), dim = c("N", "region"))
  x <- clean_magpie(x)

  # Set dimension names
  getNames(x) <- subtype$pool
  getSets(x)[["d3.1"]] <- "data"

  return(x)
}
