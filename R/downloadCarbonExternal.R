#' @title downloadCarbonExternal
#' @description Sets up file structure for external DGVM carbon data (JSBACH3, JULES).
#'              This function creates symlinks to the original data location.
#' @author Michael Crawford
#'
#' @return A list with metadata for the external carbon data source
#'
#' @examples
#' \dontrun{
#' downloadSource("CarbonExternal")
#' }
#' @export

downloadCarbonExternal <- function() {


  # The external DGVM data is stored at a fixed location
  # Create symlinks to make it available in the madrat source structure
  basePath <- "/p/projects/magpie/users/crawford/dev_ESM2025_FrankenTRENDY/JENS"

  dgvms <- c("JSBACH3", "JULES")

  for (dgvm in dgvms) {
    srcPath <- file.path(basePath, dgvm)
    if (dir.exists(srcPath) && !file.exists(dgvm)) {
      file.symlink(srcPath, dgvm)
    }
  }

  return(list(url          = basePath,
              doi          = NULL,
              title        = "External DGVM Carbon Densities (JSBACH3, JULES)",
              description  = "Carbon density data from JSBACH3 and JULES DGVMs in LPJmL CLM format",
              unit         = "gC/m2",
              author       = person("Jens", "Heinke"),
              license      = "internal",
              reference    = NULL,
              release_date = "2026-01-19"))
}
