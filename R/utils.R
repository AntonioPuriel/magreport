#' @keywords internal
read_pipeline_table <- function(path, required = character(), ...) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }

  x <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    # GTDB-Tk writes N/A, CheckM2 and the pipeline write NA
    na.strings = c("NA", "N/A", "na", ""),
    ...
  )

  missing <- setdiff(required, names(x))
  if (length(missing) > 0) {
    stop(
      "Unexpected format in ", basename(path), ": missing column(s) ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  x
}

# The bins of the binners themselves. The bin summary also lists the bins kept
# by DAS Tool (binner "dastool"), which are a selection of those, so counting
# every row counts them twice.
binner_bins <- function(bins) {
  if (is.null(bins) || !"binner" %in% names(bins)) {
    return(bins)
  }
  refined <- tolower(bins$binner) %in% c("dastool", "das_tool")
  if (all(refined)) bins else bins[!refined, , drop = FALSE]
}

# The number of distinct samples, within their study when there are several
n_samples <- function(x) {
  if (is.null(x) || nrow(x) == 0) {
    return(0L)
  }
  nrow(unique(x[intersect(c("study", "sample"), names(x))]))
}

# The studies a table has, when it lacks some of `studies`, as " (a, b only)"
only_studies <- function(x, studies) {
  if (length(studies) < 2 || is.null(x) || !"study" %in% names(x)) {
    return("")
  }
  have <- intersect(studies, unique(x$study))
  if (length(have) == length(studies)) "" else sprintf(" (%s only)", paste(have, collapse = ", "))
}

#' Quality categories used by magreport
#'
#' The levels follow the MIMAG standard, from the best to the worst category.
#'
#' @return A character vector with the quality levels.
#' @export
#' @examples
#' quality_levels()
quality_levels <- function() {
  c("high", "medium", "low")
}

#' Colours used for the quality categories
#'
#' Olive for high, ochre for medium and terracotta for low quality, taken from
#' [magreport_colours()].
#'
#' @return A named character vector of colours, one per level of
#'   [quality_levels()].
#' @export
#' @examples
#' quality_colours()
quality_colours <- function() {
  col <- magreport_colours()
  c(high = col[["olive"]], medium = col[["ochre"]], low = col[["terracotta"]])
}

#' @keywords internal
check_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is needed for the plotting functions. ",
      "Install it with install.packages(\'ggplot2\').",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
