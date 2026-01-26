#' @title calcTopsoilCarbonExternal
#' @description Calculate topsoil carbon from external DGVM data (JSBACH3, JULES).
#'              Uses a simplified 30% assumption since external DGVMs don't provide
#'              layer-specific soil carbon data like LPJmL does.
#'
#' @param dgvm         External DGVM model: "JSBACH3" or "JULES"
#' @param gcm          GCM forcing: "IPSL-CM6A-LR", "MPI-ESM1-2-HR", or "UKESM1-0-LL"
#' @param scenario     Climate scenario: "historical", "ssp126", "ssp370", or "ssp585"
#' @param lpjml        Defines LPJmL version (used only for auxiliary data)
#' @param climatetype  Switch between different GCM climate scenarios
#' @param cells        "magpiecell" for 59199 cells or "lpjcell" for 67420 cells
#' @param spliceScenarios If TRUE, combines historical (1951-2014) with future (2015-2100)
#'
#' @return magpie object in cellular resolution with topsoil carbon density (tC/ha)
#' @author Michael Crawford
#'
#' @details This function calculates topsoil carbon as 30% of total soil carbon from
#'          external DGVM data. This is a simplification compared to the LPJmL-based
#'          calcTopsoilCarbon which uses actual layer data. The 30% fraction is an
#'          approximation - actual values vary spatially (tropics ~40%, boreal ~25%).
#'
#'          IMPORTANT: This function ensures consistency between the carbon stocks
#'          (from external DGVMs) and topsoil carbon (used for SOM constraints in MAgPIE).
#'          Using LPJmL topsoil with external DGVM total soilc causes constraint violations.
#'
#' @examples
#' \dontrun{
#' calcOutput("TopsoilCarbonExternal", dgvm = "JULES", gcm = "IPSL-CM6A-LR",
#'            scenario = "ssp126", aggregate = FALSE)
#' }
#'
#' @importFrom magclass getNames getCells getYears new.magpie
#' @importFrom madrat calcOutput
#' @importFrom mstools toolCoord2Isocell

calcTopsoilCarbonExternal <- function(dgvm,
                                      gcm,
                                      scenario,
                                      lpjml = c(natveg = "LPJmL4_for_MAgPIE_44ac93de",
                                                crop = "ggcmi_phase3_nchecks_9ca735cb"),
                                      climatetype = "MRI-ESM2-0:ssp370",
                                      cells = "lpjcell",
                                      spliceScenarios = TRUE) {

  # Get external carbon stocks (this includes soilc by land type)
  carbonStocks <- calcOutput("CarbonExternal",
                             dgvm = dgvm,
                             gcm = gcm,
                             scenario = scenario,
                             lpjml = lpjml,
                             climatetype = climatetype,
                             cells = cells,
                             spliceScenarios = spliceScenarios,
                             aggregate = FALSE)

  # Extract natural vegetation soil carbon (used as reference for topsoil)
  # Use "other" land type as representative of natural vegetation
  natvegSoilc <- carbonStocks[, , "other.soilc"]

  # Calculate topsoil as 30% of total soil carbon

  # This matches the assumption used internally in calcCarbonExternal
  topsoilFraction <- 0.3
  topsoilc <- natvegSoilc * topsoilFraction
  getNames(topsoilc) <- "topsoilc"

  # Convert cell format if needed
  if (cells == "magpiecell") {
    topsoilc <- toolCoord2Isocell(topsoilc)
  }

  # Weight by land area for proper aggregation (same as calcTopsoilCarbon)
  # This ensures area-weighted averaging when aggregating to clusters
  weight <- calcOutput("LandArea", cells = cells, aggregate = FALSE)

  return(list(x = topsoilc,
              weight = weight,
              unit = "tC/ha",
              description = paste0("Topsoil carbon density from ", dgvm, " (30% of total soilc)"),
              isocountries = FALSE))
}
