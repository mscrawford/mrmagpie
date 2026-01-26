#' @title calcCarbonExternal
#' @description This function extracts carbon densities from external DGVM sources
#'              (JSBACH3, JULES) to MAgPIE, replacing the standard LPJmL carbon inputs.
#'
#' @param dgvm        DGVM model to use: "JSBACH3" or "JULES"
#' @param gcm         GCM forcing: "IPSL-CM6A-LR", "MPI-ESM1-2-HR", or "UKESM1-0-LL"
#' @param scenario    Climate scenario: "historical", "ssp126", "ssp370", "ssp585"
#' @param lpjml       Defines LPJmL version for auxiliary inputs (grass carbon, topsoil layers)
#' @param climatetype Switch between different GCM climate scenarios (used for auxiliary data).
#'                    If "auto", will attempt to match the GCM forcing.
#' @param cells       "magpiecell" for 59199 cells or "lpjcell" for 67420 cells
#' @param spliceScenarios If TRUE and scenario != "historical", splice historical (1951-2014)
#'                        with future scenario (2015-2100) for continuous time series
#'
#' @return magpie object in cellular resolution with carbon stocks by land type
#' @author Michael Crawford
#'
#' @examples
#' \dontrun{
#' calcOutput("CarbonExternal", dgvm = "JSBACH3", gcm = "MPI-ESM1-2-HR",
#'            scenario = "historical", aggregate = FALSE)
#' }
#'
#' @importFrom magpiesets findset
#' @importFrom magclass add_dimension mbind setNames getYears getCells getNames new.magpie dimSums
#' @importFrom mstools toolCoord2Isocell toolConditionalReplace
#' @export

calcCarbonExternal <- function(dgvm = "JSBACH3",
                               gcm = "MPI-ESM1-2-HR",
                               scenario = "historical",
                               lpjml = c(natveg = "LPJmL4_for_MAgPIE_44ac93de",
                                         crop = "ggcmi_phase3_nchecks_9ca735cb"),
                               climatetype = "GSWP3-W5E5:historical",
                               cells = "lpjcell",
                               spliceScenarios = FALSE) {
 
  # Validate inputs
  validDGVMs <- c("JSBACH3", "JULES")
  validGCMs <- c("IPSL-CM6A-LR", "MPI-ESM1-2-HR", "UKESM1-0-LL")
  validScenarios <- c("historical", "ssp126", "ssp370", "ssp585")
  

  if (!dgvm %in% validDGVMs) stop("Invalid dgvm. Must be one of: ", paste(validDGVMs, collapse = ", "))
  if (!gcm %in% validGCMs) stop("Invalid gcm. Must be one of: ", paste(validGCMs, collapse = ", "))
  if (!scenario %in% validScenarios) stop("Invalid scenario. Must be one of: ", paste(validScenarios, collapse = ", "))

  # Helper function to read external carbon pools
  .getExternalCPools <- function(pool, dgvm, gcm, scenario) {
    subtype <- paste(dgvm, gcm, scenario, pool, sep = ":")
    out <- readSource("CarbonExternal", subtype = subtype, convert = FALSE)
    out <- setNames(out, pool)
    return(out)
  }

  # Helper function to get LPJmL grass carbon pools (keep grass from LPJmL)
  .getLPJmLCPools <- function(pool, cfg) {
    out <- calcOutput("LPJmL_new",
                      version = cfg$lpjml,
                      climatetype = cfg$climatetype,
                      subtype = pool, stage = "smoothed",
                      aggregate = FALSE)
    out <- setNames(out, pool)
    return(out)
  }

  # Read external natveg carbon pools
  natveg <- mbind(
    .getExternalCPools("vegc", dgvm, gcm, scenario),
    .getExternalCPools("soilc", dgvm, gcm, scenario),
    .getExternalCPools("litc", dgvm, gcm, scenario)
  )

  # If splicing scenarios, combine historical + future
  if (spliceScenarios && scenario != "historical") {
    natveg_hist <- mbind(
      .getExternalCPools("vegc", dgvm, gcm, "historical"),
      .getExternalCPools("soilc", dgvm, gcm, "historical"),
      .getExternalCPools("litc", dgvm, gcm, "historical")
    )
    natveg <- mbind(natveg_hist, natveg)
  }

  # Convert from gC/m2 to tC/ha (1 gC/m2 = 0.01 tC/ha)
  natveg <- natveg * 0.01

  # Get grass carbon from LPJmL (keep this unchanged)
  cfg <- list(lpjml = lpjml["crop"], climatetype = climatetype)
  grass <- mbind(
    .getLPJmLCPools("vegc_grass", cfg),
    .getLPJmLCPools("soilc_grass", cfg),
    .getLPJmLCPools("litc_grass", cfg)
  )
  getNames(grass) <- getNames(natveg)

  # Match years between external and grass data
  commonYears <- intersect(getYears(natveg), getYears(grass))
  if (length(commonYears) == 0) {
    stop("No common years between external DGVM data and LPJmL grass data")
  }
  natveg <- natveg[, commonYears, ]
  grass <- grass[, commonYears, ]

  # Calculate topsoil carbon from external soilc
  # NOTE: This uses a simplified approach assuming 30% of soil carbon is in topsoil.

  # The original calcTopsoilCarbon uses LPJmL layer-specific data which we don't have
  # for external DGVMs. The 30% fraction is an approximation - actual values vary
  # spatially (tropics ~40%, boreal ~25%). Consider this a source of uncertainty.
  # TODO: If layer data becomes available from JSBACH3/JULES, use proper calculation.
  topsoilFraction <- 0.3
  topsoilc <- natveg[, , "soilc"] * topsoilFraction
  getNames(topsoilc) <- "topsoilc"

  # Get SOC loss share from LPJmL (unchanged) - this has no year dimension
  cshare <- calcOutput("SOCLossShare", aggregate = FALSE, cells = "lpjcell")

  ####################################################
  # Create the output object
  ####################################################

  carbonStocks <- new.magpie(
    cells_and_regions = getCells(natveg),
    years = getYears(natveg),
    names = getNames(natveg),
    sets = c("x.y.iso", "year", "data")
  )

  carbonStocks <- add_dimension(carbonStocks,
                                dim = 3.1, add = "landtype",
                                nm = c("crop", "past", "forestry", "primforest",
                                       "secdforest", "urban", "other"))

  landIni <- calcOutput("LanduseInitialisation",
                        aggregate = FALSE, cellular = TRUE, nclasses = "seven",
                        input_magpie = TRUE, cells = "lpjcell", years = "y1995", round = 6)

  ####################################################
  # Calculate the appropriate values for all land types and carbon types.
  ####################################################

  # Factor 0.012 is based on the script subversion/svn/tools/carbon_cropland, executed at 30.07.2013
  carbonStocks[, , "crop.vegc"] <- 0.012 * natveg[, , "vegc"]
  carbonStocks[, , "crop.litc"] <- 0 # does not make sense
  carbonStocks[, , "crop.soilc"] <- cshare * topsoilc + (natveg[, , "soilc"] - topsoilc)

  carbonStocks[, , "past"] <- grass
  grasssoil <- TRUE

  if (dimSums(grass[, , "soilc"] * landIni[, , "past"], dim = c(1, 2)) >
        dimSums(natveg[, , "soilc"] * landIni[, , "past"], dim = c(1, 2))) {
    # use natveg stock for soilc grassland, for too big soilc stocks in ALLCROP grass runs
    carbonStocks[, , "past.soilc"] <- natveg[, , "soilc"]
    grasssoil <- FALSE
  }

  carbonStocks[, , "forestry"] <- natveg
  carbonStocks[, , "primforest"] <- natveg
  carbonStocks[, , "secdforest"] <- natveg
  carbonStocks[, , "urban"] <- 0
  carbonStocks[, , "urban.soilc"] <- natveg[, , "soilc"]
  carbonStocks[, , "other"] <- natveg # or grass?

  # Check for NAs
  if (any(is.na(carbonStocks))) {
    stop("produced NA Carbon")
  }

  ####################################################################
  # Apply minimum carbon floor to avoid numerical precision issues
  ####################################################################
  # External DGVMs may have zero carbon in cells where LPJmL has data (e.g., small

  # coastal/island cells). When these near-zero carbon values are multiplied by
  # near-zero land areas, MAgPIE's CONOPT solver hits numerical instability.
  # Setting a minimum floor of 0.01 tC/ha for soilc ensures the solver can find

  # feasible solutions while having negligible impact on actual carbon accounting
  # (0.01 tC/ha is below measurement precision for soil carbon).
  minCarbonFloor <- 0.01  # tC/ha
  
  # Apply floor to soil carbon (the problematic pool)
  soilcTypes <- grep("soilc", getNames(carbonStocks), value = TRUE)
  for (st in soilcTypes) {
    carbonStocks[, , st] <- pmax(carbonStocks[, , st], minCarbonFloor)
  }
  
  # Also apply floor to litc to be safe (litter carbon)
  litcTypes <- grep("litc", getNames(carbonStocks), value = TRUE)
  for (lt in litcTypes) {
    carbonStocks[, , lt] <- pmax(carbonStocks[, , lt], minCarbonFloor)
  }

  landArea <- dimSums(landIni, dim = 3)

  if (cells == "magpiecell") {
    carbonStocks <- toolCoord2Isocell(carbonStocks)
    landArea <- toolCoord2Isocell(landArea)
  }

  ####################################################################
  # Calculate aggregation weight based on the potential forest area
  # (matching the approach in calcCarbon.R)
  ####################################################################
  
  # Calculate potential forest area from external DGVM vegc
  # Forest is defined as vegc >= 20 tC/ha (same threshold as calcPotentialForestArea)
  potForest <- toolConditionalReplace(natveg[, , "vegc"], c("<20", ">=20"), c(0, 1))
  potForestArea <- potForest * landArea
  
  weight <- new.magpie(
    cells_and_regions = getCells(carbonStocks),
    years = getYears(carbonStocks),
    names = getNames(carbonStocks),
    sets = c("x.y.iso", "year", "data")
  )

  weight[, , getNames(carbonStocks)] <- landArea
  
  # Use potential forest area for forest land types (same as calcCarbon.R)
  forestLand <- c("primforest", "secdforest", "forestry")
  weight[, getYears(carbonStocks), forestLand] <- potForestArea[, getYears(carbonStocks), ]

  return(list(
    x = carbonStocks,
    weight = weight + 10^-10,
    unit = "t per ha",
    description = paste0("Carbon in tons per hectar for different land use types. ",
                         "Natural vegetation carbon from external DGVM: ", dgvm, " / ", gcm, " / ", scenario),
    note = ifelse(grasssoil, "Pasture soil carbon stocks are based on allcrop run.",
                  "Pasture soil carbon stocks are based on natveg run."),
    isocountries = FALSE
  ))
}
