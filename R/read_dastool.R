#' Read the DAS Tool summaries
#'
#' Reads `04_binning/dastool/<assembly>_DASTool_summary.tsv` (`--refine`), with
#' one row per refined bin, the binner it comes from and its score.
#'
#' @param paths Paths to one or more summaries, one per assembly. Empty files
#'   (assemblies without refined bins) are skipped.
#'
#' @return A data frame with one row per refined bin: `assembly` (from the file
#'   name), `bin`, `bin_set` (the binner) and the other columns of DAS Tool,
#'   such as `bin_score`, `SCG_completeness` and `SCG_redundancy`; `NULL` when
#'   every file is empty.
#' @export
#'
#' @examples
#' path <- file.path(tempdir(), "T0_DASTool_summary.tsv")
#' writeLines(c("bin\tbin_set\tbin_score", "T0.metabat2.1\tmetabat2\t0.9"), path)
#' read_dastool_summary(path)
read_dastool_summary <- function(paths) {
  tables <- lapply(paths, function(path) {
    if (!file.exists(path)) {
      stop("File not found: ", path, call. = FALSE)
    }
    if (length(readLines(path, n = 1, warn = FALSE)) == 0) {
      return(NULL)
    }
    x <- read_pipeline_table(path, required = c("bin", "bin_set"))
    assembly <- sub("_DASTool_summary\\.tsv(\\.gz)?$", "", basename(path))
    cbind(data.frame(assembly = rep(assembly, nrow(x)), stringsAsFactors = FALSE), x)
  })
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0) {
    return(NULL)
  }
  out <- do.call(rbind, tables)
  rownames(out) <- NULL
  out
}
