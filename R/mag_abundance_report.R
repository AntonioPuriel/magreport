#' Read the reads of each sample outside the MAGs
#'
#' Reads `unmapped_reads.tsv`, written next to
#' `mag_abundance_all_samples.tsv` when every sample is mapped to the
#' dereplicated MAGs (CoverM) after the run.
#'
#' @param path Path to `unmapped_reads.tsv`, with the columns `sample` and
#'   `unmapped_reads_pct`.
#'
#' @return A data frame with one row per sample and the columns `sample`,
#'   `unmapped_reads_pct` and `reads_in_mags_pct` (the rest, up to 100).
#' @export
#'
#' @examples
#' path <- file.path(tempdir(), "unmapped_reads.tsv")
#' writeLines(c("sample\tunmapped_reads_pct", "S1\t80.5", "S2\t60"), path)
#' read_unmapped_reads(path)
read_unmapped_reads <- function(path) {
  x <- read_pipeline_table(path, required = c("sample", "unmapped_reads_pct"),
                           colClasses = c(sample = "character"))
  x$unmapped_reads_pct <- as.numeric(x$unmapped_reads_pct)
  x$reads_in_mags_pct <- 100 - x$unmapped_reads_pct
  x
}

#' Plot the share of the reads in the MAGs
#'
#' Draws, for every sample, the percentage of its reads that map to the MAGs
#' and, when the mapping summary is given, to its assembly. A large gap between
#' the two is sequence that was assembled but not binned (or binned in genomes
#' below the quality thresholds); a low value of both is sequence that was not
#' assembled. The two come from different mappers and filters (CoverM and
#' Bowtie2), so small differences mean little.
#'
#' @param unmapped A data frame returned by [read_unmapped_reads()].
#' @param mapping Optional data frame returned by [read_mapping_summary()]. It
#'   is left out when a sample was mapped to several assemblies.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @examples
#' unmapped <- data.frame(sample = c("S1", "S2"), reads_in_mags_pct = c(20, 40))
#' mapping <- data.frame(sample = c("S1", "S2"), overall_alignment_rate_pct = c(70, 85))
#' plot_reads_in_mags(unmapped, mapping)
plot_reads_in_mags <- function(unmapped, mapping = NULL) {
  check_ggplot2()
  stopifnot(is.data.frame(unmapped))
  if (!all(c("sample", "reads_in_mags_pct") %in% names(unmapped))) {
    stop("unmapped must come from read_unmapped_reads()", call. = FALSE)
  }
  x <- data.frame(sample = as.character(unmapped$sample), target = "MAGs",
                  pct = unmapped$reads_in_mags_pct, stringsAsFactors = FALSE)
  if (!is.null(mapping) && "overall_alignment_rate_pct" %in% names(mapping) &&
      !anyDuplicated(mapping$sample)) {
    m <- mapping[as.character(mapping$sample) %in% x$sample, , drop = FALSE]
    x <- rbind(x, data.frame(sample = as.character(m$sample),
                             target = rep("Assembly", nrow(m)),
                             pct = m$overall_alignment_rate_pct, stringsAsFactors = FALSE))
  }
  in_mags <- x[x$target == "MAGs", ]
  x$sample <- factor(x$sample, levels = in_mags$sample[order(in_mags$pct)])
  x$target <- factor(x$target, levels = c("Assembly", "MAGs"))
  col <- magreport_colours()

  ggplot2::ggplot(x, ggplot2::aes(x = .data$pct, y = .data$sample, colour = .data$target)) +
    ggplot2::geom_line(ggplot2::aes(group = .data$sample), colour = col[["sand_mid"]]) +
    ggplot2::geom_point(size = 2.4) +
    ggplot2::scale_colour_manual(
      name = "Mapped to", drop = TRUE,
      values = c(Assembly = col[["ochre"]], MAGs = col[["olive"]])
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 100)) +
    ggplot2::labs(x = "Reads of the sample (%)", y = NULL,
                  title = "Reads represented by the MAGs") +
    theme_magreport()
}

#' Taxonomic profile of the MAGs
#'
#' Adds up the abundance of the MAGs of each taxon in every sample, at every
#' rank, in the form [plot_community()] takes. The abundance is the share among
#' the MAGs: it says nothing of the part of the sample that has no MAG
#' ([plot_reads_in_mags()]).
#'
#' @param abundance A data frame returned by [read_mag_abundance()].
#' @param mags A data frame returned by [read_mag_quality()] or
#'   [read_mimag_quality()], with the GTDB-Tk ranks. MAGs without a name at a
#'   rank, or missing from `mags`, are `"Unclassified"` there.
#'
#' @return A data frame with the columns `rank`, `taxon`, `sample` and
#'   `rel_abundance`, and the attribute `"source"` (`"MAGs"`).
#' @export
#'
#' @examples
#' dir <- system.file("extdata", "marine_honour", package = "magreport")
#' mags <- read_mimag_quality(file.path(dir, "mimag_quality.tsv"))
#' abundance <- read_mag_abundance(file.path(dir, "mag_abundance.tsv.gz"), bins = mags$bin)
#' profile <- mag_profile(abundance, mags)
#' plot_community(profile, rank = "phylum")
mag_profile <- function(abundance, mags) {
  stopifnot(is.data.frame(abundance), is.data.frame(mags))
  if (!all(c("bin", "sample", "rel_abundance") %in% names(abundance))) {
    stop("abundance must come from read_mag_abundance()", call. = FALSE)
  }
  ranks <- intersect(taxonomic_ranks(), names(mags))
  if (length(ranks) == 0) {
    stop("mags has no taxonomic rank columns (phylum, class, ...): run GTDB-Tk", call. = FALSE)
  }
  hit <- match(abundance$bin, mags$bin)
  out <- do.call(rbind, lapply(ranks, function(rank) {
    taxon <- as.character(mags[[rank]])[hit]
    taxon[is.na(taxon) | taxon == ""] <- "Unclassified"
    x <- stats::aggregate(
      list(rel_abundance = abundance$rel_abundance),
      by = list(taxon = taxon, sample = as.character(abundance$sample)), FUN = sum
    )
    cbind(data.frame(rank = rep(rank, nrow(x)), stringsAsFactors = FALSE), x)
  }))
  attr(out, "source") <- "MAGs"
  out
}

#' Plot the abundance of the main MAGs in every sample
#'
#' Heatmap of the most abundant MAGs (by their highest value in any sample),
#' with their lowest named rank. When the MAGs were quantified in every sample
#' with CoverM the fill is the percentage of the reads of the sample; otherwise
#' it is the share among the MAGs.
#'
#' @param abundance A data frame returned by [read_mag_abundance()].
#' @param mags Optional data frame with the GTDB-Tk ranks, to name the MAGs.
#' @param top Number of MAGs shown.
#' @param samples,facet_by Optional sample table and column to order and split
#'   the samples, as in [plot_community()].
#'
#' @return A `ggplot` object. Empty cells are MAGs not detected in that sample.
#' @export
#'
#' @examples
#' dir <- system.file("extdata", "marine_honour", package = "magreport")
#' mags <- read_mimag_quality(file.path(dir, "mimag_quality.tsv"))
#' abundance <- read_mag_abundance(file.path(dir, "mag_abundance.tsv.gz"), bins = mags$bin)
#' plot_mag_heatmap(abundance, mags, top = 15)
plot_mag_heatmap <- function(abundance, mags = NULL, top = 30, samples = NULL, facet_by = NULL) {
  check_ggplot2()
  stopifnot(is.data.frame(abundance), is.numeric(top), length(top) == 1, top >= 1)
  if (!all(c("bin", "sample", "rel_abundance") %in% names(abundance))) {
    stop("abundance must come from read_mag_abundance()", call. = FALSE)
  }
  in_reads <- "reads_pct" %in% names(abundance) && !all(is.na(abundance$reads_pct))
  x <- data.frame(
    bin = as.character(abundance$bin), sample = as.character(abundance$sample),
    value = as.numeric(if (in_reads) abundance$reads_pct else abundance$rel_abundance),
    stringsAsFactors = FALSE
  )
  highest <- sort(tapply(x$value, x$bin, max), decreasing = TRUE)
  highest <- highest[!is.na(highest) & highest > 0]
  if (length(highest) == 0) {
    stop("No MAG was detected in any sample", call. = FALSE)
  }
  keep <- names(highest)[seq_len(min(top, length(highest)))]
  x <- x[x$bin %in% keep, , drop = FALSE]
  x$fill <- ifelse(is.na(x$value) | x$value <= 0, NA_real_, x$value)

  label <- keep
  if (!is.null(mags)) {
    name <- lowest_taxon(mags)[match(keep, mags$bin)]
    label <- ifelse(is.na(name), keep, paste0(name, " (", keep, ")"))
  }
  x$bin <- factor(x$bin, levels = rev(keep), labels = rev(label))
  x <- attach_samples(x, samples, facet_by)

  p <- ggplot2::ggplot(x, ggplot2::aes(x = .data$sample, y = .data$bin, fill = .data$fill)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_magreport_c(
      name = if (in_reads) "% of reads" else "% of the MAGs",
      trans = "log10", na.value = "#FBF8F2"
    ) +
    ggplot2::labs(
      x = NULL, y = NULL, title = "Most abundant MAGs",
      caption = paste0(
        if (in_reads) "Share of the reads of the sample (CoverM). " else
          "Share of the summed depth of the MAGs in the sample. ",
        "Log scale; empty cells: not detected"
      )
    ) +
    theme_magreport() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
      axis.text.y = ggplot2::element_text(size = 7),
      panel.grid = ggplot2::element_blank()
    )
  if (!is.null(facet_by)) {
    p <- p + ggplot2::facet_grid(cols = ggplot2::vars(.data[[facet_by]]),
                                 scales = "free_x", space = "free_x")
  }
  p
}

#' Summarise the dereplication clusters
#'
#' One row per cluster of galah (`--dereplicate`): its representative, how many
#' genomes it gathers and in how many assemblies the genome was recovered.
#'
#' @param clusters Data frame with the columns `representative` and `member`,
#'   as in the `clusters` element of [read_pipeline()].
#' @param mags Optional data frame returned by [read_mag_quality()] or
#'   [read_mimag_quality()]: adds the quality and taxonomy of the
#'   representative and the number of assemblies of the members (`NA` when a
#'   member is not in `mags`).
#'
#' @return A data frame with one row per representative, largest cluster first.
#' @export
#'
#' @examples
#' clusters <- data.frame(representative = c("a", "a", "b"), member = c("a", "c", "b"))
#' summarise_clusters(clusters)
summarise_clusters <- function(clusters, mags = NULL) {
  stopifnot(is.data.frame(clusters))
  if (!all(c("representative", "member") %in% names(clusters))) {
    stop("clusters needs the columns representative and member", call. = FALSE)
  }
  x <- unique(clusters[c("representative", "member")])
  representative <- unique(as.character(x$representative))
  group <- factor(x$representative, levels = representative)
  out <- data.frame(representative = representative, n_genomes = as.integer(table(group)),
                    stringsAsFactors = FALSE)
  if (!is.null(mags)) {
    if ("assembly" %in% names(mags)) {
      assembly <- as.character(mags$assembly)[match(x$member, mags$bin)]
      n <- as.integer(tapply(assembly, group, function(a) length(unique(a))))
      n[as.logical(tapply(is.na(assembly), group, any))] <- NA_integer_
      out$n_assemblies <- n
    }
    hit <- match(out$representative, mags$bin)
    for (column in intersect(c("completeness", "contamination", "quality"), names(mags))) {
      out[[column]] <- mags[[column]][hit]
    }
    out$taxon <- lowest_taxon(mags)[hit]
  }
  out <- out[order(-out$n_genomes, out$representative), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# The name of every MAG at the lowest rank it has, NA without taxonomy
lowest_taxon <- function(mags) {
  out <- rep(NA_character_, nrow(mags))
  for (rank in intersect(taxonomic_ranks(), names(mags))) {
    value <- strip_rank_prefix(as.character(mags[[rank]]))
    named <- !is.na(value) & value != ""
    out[named] <- value[named]
  }
  out
}

# The final MAGs of a run: the MIMAG table (dereplicated genomes), else the
# representatives of the clusters, else the bins of medium or high quality
final_mags <- function(run) {
  if (!is.null(run$mimag) && nrow(run$mimag) > 0) {
    return(run$mimag)
  }
  mags <- run$mags
  if (is.null(mags)) {
    return(NULL)
  }
  if (!is.null(run$clusters) && nrow(run$clusters) > 0) {
    clusters <- run$clusters
    clusters$bin <- clusters$representative
    return(mags[bin_key(mags) %in% bin_key(clusters), , drop = FALSE])
  }
  mags[mags$quality %in% c("high", "medium"), , drop = FALSE]
}
