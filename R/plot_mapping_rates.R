#' Plot the alignment rate of each sample
#'
#' A low alignment rate means that a large part of a sample is not represented
#' in the assembly, which is worth checking before interpreting coverage. When
#' samples were mapped against several assemblies (mag-pipeline with
#' `--assembly_mode group` or `per_sample`), each assembly gets its own panel,
#' with only the samples mapped to it. With several studies
#' ([read_pipeline()] with several directories) the panels are per study and
#' assembly, since assembly names may repeat between studies.
#'
#' @param mapping A data frame returned by [read_mapping_summary()].
#' @param warn_below Alignment rate under which bars are highlighted, in
#'   percent. Use `NULL` to disable the highlight.
#' @param labels If `TRUE`, write the rate next to each bar. By default only
#'   when there are 40 bars or fewer.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' path <- system.file("extdata", "example_run", "mapping_summary.tsv",
#'                     package = "magreport")
#' mapping <- read_mapping_summary(path)
#' plot_mapping_rates(mapping)
plot_mapping_rates <- function(mapping, warn_below = 70, labels = nrow(mapping) <= 40) {
  check_ggplot2()
  stopifnot(is.data.frame(mapping))

  if (!"overall_alignment_rate_pct" %in% names(mapping)) {
    stop("Column not found in mapping: overall_alignment_rate_pct", call. = FALSE)
  }

  several_studies <- "study" %in% names(mapping) && length(unique(mapping$study)) > 1
  several_assemblies <- "assembly" %in% names(mapping) && length(unique(mapping$assembly)) > 1
  mapping$panel <- if (several_studies && "assembly" %in% names(mapping)) {
    paste(mapping$study, mapping$assembly, sep = ": ")
  } else if (several_studies) {
    mapping$study
  } else if (several_assemblies) {
    mapping$assembly
  } else {
    NA_character_
  }

  # Order samples by their mean alignment rate; a sample can appear once per
  # assembly. Within their study, since sample names may repeat between studies
  id <- if (several_studies) paste(mapping$study, mapping$sample, sep = "\r") else mapping$sample
  mean_rate <- tapply(mapping$overall_alignment_rate_pct, id, mean, na.rm = TRUE)
  mapping$id <- factor(id, levels = names(sort(mean_rate)))
  sample_of <- stats::setNames(as.character(mapping$sample), id)
  mapping$flag <- if (is.null(warn_below)) {
    "ok"
  } else {
    ifelse(mapping$overall_alignment_rate_pct < warn_below, "low", "ok")
  }

  # Horizontal bars (samples on the y axis), so that free scales give each
  # panel only its own samples
  p <- ggplot2::ggplot(
    mapping,
    ggplot2::aes(x = .data$overall_alignment_rate_pct, y = .data$id, fill = .data$flag)
  ) +
    ggplot2::geom_col(width = 0.7, show.legend = FALSE, orientation = "y")
  if (isTRUE(labels)) {
    p <- p + ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.1f%%", .data$overall_alignment_rate_pct)),
      hjust = -0.15, size = 3, colour = magreport_colours()[["olive_dark"]]
    )
  }
  p <- p +
    ggplot2::scale_y_discrete(labels = function(x) unname(sample_of[x])) +
    ggplot2::scale_fill_manual(
      values = c(ok = magreport_colours()[["olive"]], low = magreport_colours()[["terracotta"]])
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 105), expand = c(0, 0)) +
    ggplot2::labs(
      x = "Reads aligned to the assembly (%)",
      y = NULL,
      title = "Read mapping per sample"
    ) +
    theme_magreport()

  if (!all(is.na(mapping$panel))) {
    p <- p + ggplot2::facet_wrap(~panel, scales = "free_y")
  }
  if (!isTRUE(labels) && nrow(mapping) > 40) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6))
  }

  p
}
