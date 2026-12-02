#' Read SingleM OTU tables
#'
#' Reads the OTU tables of SingleM: the archives written by
#' `singlem pipe --archive-otu-table` (`.otu.json` or `.otu.json.gz`) or the
#' plain tables of `--otu-table`. Each OTU is one distinct window of a
#' single-copy marker gene, so the OTUs measure diversity without depending on
#' how much of the community can be named, which [alpha_diversity()] and
#' [beta_diversity()] use.
#'
#' @param path Path to one or more OTU tables or archives.
#'
#' @return A data frame with one row per marker gene, sample and OTU: `gene`,
#'   `sample`, `sequence`, `reads` (reads of the OTU), `coverage` and
#'   `taxonomy`. The attribute `"source"` is `"SingleM OTUs"`.
#' @export
#' @seealso [alpha_diversity()], [beta_diversity()].
#'
#' @examples
#' otus <- read_singlem_otus(system.file("extdata", "example_contigs",
#'   "singlem_otus.tsv", package = "magreport"))
#' head(otus)
read_singlem_otus <- function(path) {
  if (length(path) == 0) {
    stop("No SingleM OTU table given", call. = FALSE)
  }
  missing <- path[!file.exists(path)]
  if (length(missing) > 0) {
    stop("File not found: ", missing[1], call. = FALSE)
  }
  out <- do.call(rbind, lapply(path, read_one_otu_table))
  out <- out[order(out$sample, out$gene, -out$reads), , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "source") <- "SingleM OTUs"
  out
}

read_one_otu_table <- function(path) {
  if (grepl("\\.json(\\.gz)?$", path)) {
    con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    archive <- jsonlite::fromJSON(paste(readLines(con, warn = FALSE), collapse = "\n"),
                                  simplifyVector = FALSE)
    fields <- unlist(archive$fields)
    column <- function(name) {
      i <- match(name, fields)
      if (is.na(i)) {
        stop("SingleM archive without the field '", name, "': ", path, call. = FALSE)
      }
      vapply(archive$otus, function(o) {
        v <- o[[i]]
        if (is.null(v)) NA_character_ else as.character(v)
      }, "")
    }
    x <- data.frame(gene = column("gene"), sample = column("sample"),
                    sequence = column("sequence"), num_hits = column("num_hits"),
                    coverage = column("coverage"), taxonomy = column("taxonomy"),
                    stringsAsFactors = FALSE)
  } else {
    x <- utils::read.delim(path, colClasses = "character", check.names = FALSE)
    needed <- c("gene", "sample", "sequence", "num_hits")
    absent <- setdiff(needed, names(x))
    if (length(absent) > 0) {
      stop("Not a SingleM OTU table (missing ", paste(absent, collapse = ", "), "): ",
           path, call. = FALSE)
    }
    if (!"coverage" %in% names(x)) x$coverage <- NA_character_
    if (!"taxonomy" %in% names(x)) x$taxonomy <- NA_character_
  }
  data.frame(gene = x$gene, sample = x$sample, sequence = x$sequence,
             reads = as.integer(x$num_hits), coverage = as.numeric(x$coverage),
             taxonomy = x$taxonomy, stringsAsFactors = FALSE)
}

#' Alpha diversity of each sample
#'
#' Computes the number of taxa or OTUs observed in each sample, the Shannon
#' index (H', natural logarithm) and the inverse Simpson index.
#'
#' From a taxonomic profile ([read_singlem()] or [read_taxonomy_profile()]),
#' the indices are computed at one rank on the coverage of the named taxa
#' (`"Unclassified"` is left out), and `classified` gives the share of the
#' sample named at that rank. Samples classified to different depths are not
#' comparable: at species level, a community of well-known organisms can show
#' more species than a richer but novel one. The genus is a safer default.
#'
#' From SingleM OTU tables ([read_singlem_otus()]) every OTU counts, named or
#' not. For each marker gene the reads of every sample are rarefied to the same
#' depth (by default that of the shallowest sample), the indices are averaged
#' over `draws` rarefactions, and the value of the sample is the median over
#' the marker genes. Marker genes with fewer than `min_reads` reads in some
#' sample are left out. This is the less biased choice.
#'
#' @param x A taxonomic profile from [read_singlem()] or
#'   [read_taxonomy_profile()], or an OTU table from [read_singlem_otus()].
#' @param rank For a profile, the rank to use.
#' @param min_reads For OTU tables, the reads a marker gene needs in every
#'   sample to be used.
#' @param draws For OTU tables, number of rarefactions to average.
#' @param seed For OTU tables, the random seed of the rarefactions (the global
#'   random state is restored afterwards). `NULL` to use the current one.
#'
#' @return A data frame with one row per sample: `sample`, `rank` (the rank,
#'   or `"OTU"`), `observed`, `shannon` and `inv_simpson`; for a profile also
#'   `classified` (% of the sample named at that rank), and for OTU tables
#'   `markers` (marker genes used) and `depth` (median reads per marker after
#'   rarefaction).
#' @export
#' @seealso [plot_alpha_diversity()], [beta_diversity()].
#'
#' @examples
#' dir <- system.file("extdata", "example_contigs", "singlem", package = "magreport")
#' singlem <- read_singlem(list.files(dir, full.names = TRUE))
#' alpha_diversity(singlem, rank = "genus")
#'
#' otus <- read_singlem_otus(system.file("extdata", "example_contigs",
#'   "singlem_otus.tsv", package = "magreport"))
#' alpha_diversity(otus, min_reads = 5)
alpha_diversity <- function(x, rank = "genus", min_reads = 100, draws = 10, seed = 42) {
  stopifnot(is.data.frame(x))
  if (is_otu_table(x)) {
    return(alpha_from_otus(x, min_reads = min_reads, draws = draws, seed = seed))
  }
  x <- profile_at_rank(x, rank)
  value <- if ("coverage" %in% names(x) && !anyNA(x$coverage)) x$coverage else x$rel_abundance
  named <- x$taxon != "Unclassified" & value > 0
  out <- do.call(rbind, lapply(split(seq_len(nrow(x)), x$sample), function(i) {
    v <- value[i][named[i]]
    data.frame(sample = x$sample[i[1]], rank = rank, observed = length(v),
               shannon = shannon(v), inv_simpson = inv_simpson(v),
               classified = sum(x$rel_abundance[i][named[i]]),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

alpha_from_otus <- function(x, min_reads, draws, seed) {
  stopifnot(is.numeric(min_reads), is.numeric(draws), draws >= 1)
  if (!is.null(seed)) {
    restore_seed <- local_seed(seed)
    on.exit(restore_seed())
  }
  samples <- sort(unique(x$sample))
  depth <- tapply(x$reads, list(x$gene, x$sample), sum)
  depth[is.na(depth)] <- 0
  depth <- depth[, samples, drop = FALSE]
  keep <- rownames(depth)[apply(depth, 1, min) >= min_reads]
  if (length(keep) == 0) {
    stop("No marker gene has ", min_reads, " reads in every sample: lower min_reads",
         call. = FALSE)
  }

  per_gene <- lapply(keep, function(g) {
    y <- x[x$gene == g, ]
    n <- min(depth[g, ])
    vals <- vapply(samples, function(s) {
      counts <- y$reads[y$sample == s]
      runs <- vapply(seq_len(draws), function(k) {
        r <- rarefy_counts(counts, n)
        r <- r[r > 0]
        c(length(r), shannon(r), inv_simpson(r))
      }, numeric(3))
      rowMeans(runs)
    }, numeric(3))
    rbind(vals, depth = n)
  })
  values <- simplify2array(per_gene)  # index x sample x gene
  med <- function(row) apply(values[row, , , drop = FALSE], 2, stats::median)
  out <- data.frame(sample = samples, rank = "OTU", observed = med(1),
                    shannon = med(2), inv_simpson = med(3), markers = length(keep),
                    depth = med(4), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' Beta diversity: Bray-Curtis distances and their ordination
#'
#' Computes the Bray-Curtis dissimilarity between every pair of samples and
#' places them on the first two axes of a principal coordinates analysis
#' (PCoA, [stats::cmdscale()]).
#'
#' From a taxonomic profile the relative abundance of the named taxa of one
#' rank is used, rescaled to the classified part of each sample. From SingleM
#' OTU tables, each OTU of each marker gene is one feature and its share of the
#' reads of the sample is used.
#'
#' The distances are kept in the attribute `"distance"`, ready for a PERMANOVA,
#' for example `vegan::adonis2(attr(beta, "distance") ~ time * treatment, data =
#' samples)` with `samples` in the order of `beta$sample`.
#'
#' @inheritParams alpha_diversity
#'
#' @return A data frame with one row per sample: `sample`, `PCo1` and `PCo2`.
#'   The attribute `"variance"` holds the % of the variation on each axis and
#'   `"distance"` the Bray-Curtis distances (a `dist` object).
#' @export
#' @seealso [plot_beta_diversity()], [alpha_diversity()].
#'
#' @examples
#' dir <- system.file("extdata", "example_contigs", "singlem", package = "magreport")
#' singlem <- read_singlem(list.files(dir, full.names = TRUE))
#' beta <- beta_diversity(singlem, rank = "genus")
#' head(beta)
#' attr(beta, "variance")
beta_diversity <- function(x, rank = "genus") {
  stopifnot(is.data.frame(x))
  if (is_otu_table(x)) {
    feature <- paste(x$gene, x$sequence, sep = "\r")
    m <- tapply(x$reads, list(x$sample, feature), sum)
  } else {
    x <- profile_at_rank(x, rank)
    x <- x[x$taxon != "Unclassified", ]
    m <- tapply(x$rel_abundance, list(x$sample, x$taxon), sum)
  }
  m[is.na(m)] <- 0
  totals <- rowSums(m)
  if (any(totals == 0)) {
    stop("Sample(s) with nothing to compare: ",
         paste(rownames(m)[totals == 0], collapse = ", "), call. = FALSE)
  }
  if (nrow(m) < 3) {
    stop("Beta diversity needs at least 3 samples", call. = FALSE)
  }
  m <- m / totals
  d <- bray_curtis(m)
  fit <- stats::cmdscale(d, k = 2, eig = TRUE)
  positive <- fit$eig[fit$eig > 0]
  out <- data.frame(sample = rownames(m), PCo1 = fit$points[, 1], PCo2 = fit$points[, 2],
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  attr(out, "variance") <- c(PCo1 = 100 * fit$eig[1] / sum(positive),
                             PCo2 = 100 * fit$eig[2] / sum(positive))
  attr(out, "distance") <- d
  out
}

#' Plot the alpha diversity of the samples
#'
#' Draws the indices of [alpha_diversity()], one row of panels per index.
#' Without `samples`, one point per sample. With `samples` and `time`, the
#' samples are placed over time with a line through the mean of each
#' `condition`, and `panel` splits them into columns, for example by treatment.
#' Samples without a value in `panel` (a baseline taken before the treatments
#' split, say) are drawn in every column.
#'
#' @param alpha A data frame returned by [alpha_diversity()].
#' @param samples Optional data frame with one row per sample: the column
#'   `sample` and the columns named by `time`, `condition` and `panel`.
#' @param time Column of `samples` with the sampling time. Numeric values are
#'   placed to scale.
#' @param condition Optional column of `samples` for the colour and the lines.
#' @param panel Optional column of `samples` for the columns of panels.
#' @param indices The indices to draw, among `"observed"`, `"shannon"` and
#'   `"inv_simpson"`.
#' @param time_label Title of the x axis.
#' @param condition_title Title of the legend.
#'
#' @return A `ggplot` object.
#' @export
#' @seealso [alpha_diversity()].
#'
#' @examples
#' dir <- system.file("extdata", "example_contigs", "singlem", package = "magreport")
#' singlem <- read_singlem(list.files(dir, full.names = TRUE))
#' alpha <- alpha_diversity(singlem, rank = "genus")
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_alpha_diversity(alpha)
#'
#'   samples <- parse_sample_names(alpha$sample,
#'                                 into = c("time", "site", "oil", "replicate"))
#'   samples$day <- c(T0 = 2, T1 = 17, T2 = 33)[samples$time]
#'   plot_alpha_diversity(alpha, samples, time = "day", condition = "oil",
#'                        time_label = "Days after oil arrival")
#' }
plot_alpha_diversity <- function(alpha,
                                 samples = NULL,
                                 time = NULL,
                                 condition = NULL,
                                 panel = NULL,
                                 indices = c("observed", "shannon", "inv_simpson"),
                                 time_label = time,
                                 condition_title = condition) {
  check_ggplot2()
  stopifnot(is.data.frame(alpha))
  indices <- match.arg(indices, c("observed", "shannon", "inv_simpson"), several.ok = TRUE)
  absent <- setdiff(c("sample", indices), names(alpha))
  if (length(absent) > 0) {
    stop("alpha must come from alpha_diversity() (missing ", paste(absent, collapse = ", "),
         ")", call. = FALSE)
  }
  otu <- identical(unique(alpha$rank), "OTU")
  index_names <- c(observed = if (otu) "Observed OTUs" else "Observed taxa",
                   shannon = "Shannon (H')", inv_simpson = "Inverse Simpson")
  long <- do.call(rbind, lapply(indices, function(ix)
    data.frame(sample = alpha$sample, index = ix, value = alpha[[ix]],
               stringsAsFactors = FALSE)))
  long$index <- factor(long$index, indices, index_names[indices])
  what <- if (otu) {
    sprintf("SingleM OTUs of %d marker genes, rarefied (median over genes)",
            alpha$markers[1])
  } else if ("rank" %in% names(alpha)) {
    sprintf("Named taxa at %s rank, unclassified left out", alpha$rank[1])
  } else {
    NULL
  }

  if (is.null(samples) || is.null(time)) {
    long$sample <- factor(long$sample, unique(alpha$sample))
    p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$sample, y = .data$value)) +
      ggplot2::geom_point(size = 2.4, colour = magreport_colours()[["olive"]]) +
      ggplot2::facet_grid(ggplot2::vars(.data$index), scales = "free_y", switch = "y") +
      ggplot2::labs(x = NULL, y = NULL, title = "Alpha diversity", caption = what) +
      theme_magreport() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                     strip.placement = "outside",
                     strip.background.y = ggplot2::element_blank())
    return(p)
  }

  needed <- c("sample", time, condition, panel)
  missing <- setdiff(needed, names(samples))
  if (length(missing) > 0) {
    stop("Column(s) not found in samples: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  lost <- setdiff(alpha$sample, samples$sample)
  if (length(lost) > 0) {
    stop(length(lost), " sample(s) of alpha are missing from samples: ",
         paste(utils::head(lost, 3), collapse = ", "), call. = FALSE)
  }
  long <- merge(long, samples[needed], by = "sample")
  if (!is.null(panel)) {
    levels_panel <- unique(stats::na.omit(as.character(samples[[panel]])))
    shared <- is.na(long[[panel]]) | long[[panel]] == ""
    copies <- lapply(levels_panel, function(l) {
      y <- long[shared, , drop = FALSE]
      y[[panel]] <- rep(l, nrow(y))
      y
    })
    long <- do.call(rbind, c(list(long[!shared, , drop = FALSE]), copies))
    long[[panel]] <- factor(long[[panel]], levels_panel)
  }
  if (!is.numeric(long[[time]])) {
    long[[time]] <- factor(long[[time]], unique(samples[[time]]))
  }
  if (!is.null(condition)) {
    long[[condition]] <- factor(long[[condition]],
                                unique(stats::na.omit(as.character(samples[[condition]]))))
  }
  by <- c("index", time, condition, panel)
  means <- stats::aggregate(long["value"], by = long[by], FUN = mean)

  colour_aes <- if (is.null(condition)) NULL else ggplot2::aes(colour = .data[[condition]])
  group_aes <- if (is.null(condition)) ggplot2::aes(group = 1) else
    ggplot2::aes(group = .data[[condition]])
  jitter <- if (is.numeric(long[[time]])) {
    diff(range(long[[time]])) / 80
  } else {
    0.08
  }

  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data[[time]], y = .data$value)) +
    colour_aes +
    ggplot2::geom_line(data = means, mapping = group_aes, linewidth = 0.8) +
    ggplot2::geom_point(size = 2, alpha = 0.85,
                        position = ggplot2::position_jitter(width = jitter, height = 0,
                                                            seed = 1)) +
    ggplot2::labs(x = time_label, y = NULL, title = "Alpha diversity",
                  caption = paste(c(what, "Lines join the means of each condition."),
                                  collapse = "\n")) +
    theme_magreport() +
    ggplot2::theme(strip.placement = "outside",
                   strip.background.y = ggplot2::element_blank(),
                   legend.position = "top")
  p <- if (is.null(panel)) {
    p + ggplot2::facet_grid(ggplot2::vars(.data$index), scales = "free_y", switch = "y")
  } else {
    p + ggplot2::facet_grid(ggplot2::vars(.data$index), ggplot2::vars(.data[[panel]]),
                            scales = "free_y", switch = "y")
  }
  if (is.null(condition)) {
    p + ggplot2::aes(colour = NULL) +
      ggplot2::scale_colour_manual(values = magreport_colours()[["olive"]], guide = "none")
  } else {
    p + scale_colour_magreport(name = condition_title)
  }
}

#' Plot the beta diversity of the samples
#'
#' Draws the principal coordinates of [beta_diversity()]. Without `samples`
#' the points are labelled with the sample names; with `samples`, `colour` and
#' `shape` show up to two variables. A numeric `colour`, such as the day, is
#' drawn on an ochre-to-dark-olive ramp.
#'
#' @param beta A data frame returned by [beta_diversity()].
#' @param samples Optional data frame with one row per sample: the column
#'   `sample` and the columns named by `colour` and `shape`.
#' @param colour,shape Optional columns of `samples`.
#' @param colour_title,shape_title Titles of the legends.
#' @param shapes Optional point shapes for the groups of `shape`: a vector of
#'   [ggplot2::scale_shape_manual()] values, named by group or in the order of
#'   the groups. By default filled circle, triangle and square, then hollow.
#' @param ellipse Optional column of `samples`: draws a 90 % normal ellipse
#'   around each of its groups with at least 4 samples.
#'
#' @return A `ggplot` object.
#' @export
#' @seealso [beta_diversity()].
#'
#' @examples
#' dir <- system.file("extdata", "example_contigs", "singlem", package = "magreport")
#' singlem <- read_singlem(list.files(dir, full.names = TRUE))
#' beta <- beta_diversity(singlem, rank = "genus")
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot_beta_diversity(beta)
#'
#'   samples <- parse_sample_names(beta$sample,
#'                                 into = c("time", "site", "oil", "replicate"))
#'   samples$day <- c(T0 = 2, T1 = 17, T2 = 33)[samples$time]
#'   plot_beta_diversity(beta, samples, colour = "day", shape = "oil",
#'                       colour_title = "Day", shape_title = "Oil impact")
#' }
plot_beta_diversity <- function(beta,
                                samples = NULL,
                                colour = NULL,
                                shape = NULL,
                                colour_title = colour,
                                shape_title = shape,
                                shapes = NULL,
                                ellipse = NULL) {
  check_ggplot2()
  stopifnot(is.data.frame(beta))
  variance <- attr(beta, "variance")
  if (!all(c("sample", "PCo1", "PCo2") %in% names(beta)) || is.null(variance)) {
    stop("beta must come from beta_diversity()", call. = FALSE)
  }
  col <- magreport_colours()
  axes <- ggplot2::labs(x = sprintf("PCo1 (%.1f %%)", variance[[1]]),
                        y = sprintf("PCo2 (%.1f %%)", variance[[2]]),
                        title = "Beta diversity (Bray-Curtis, PCoA)")

  if (is.null(samples)) {
    p <- ggplot2::ggplot(beta, ggplot2::aes(x = .data$PCo1, y = .data$PCo2)) +
      ggplot2::geom_point(size = 2.6, colour = col[["olive"]]) +
      ggplot2::geom_text(ggplot2::aes(label = .data$sample), size = 2.7, vjust = -0.9,
                         colour = col[["olive_dark"]], check_overlap = TRUE) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) +
      axes + ggplot2::coord_equal() + theme_magreport()
    return(p)
  }

  needed <- c("sample", colour, shape, ellipse)
  missing <- setdiff(needed, names(samples))
  if (length(missing) > 0) {
    stop("Column(s) not found in samples: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  d <- merge(beta, samples[needed], by = "sample")
  if (nrow(d) < nrow(beta)) {
    stop(nrow(beta) - nrow(d), " sample(s) of beta are missing from samples", call. = FALSE)
  }
  for (v in c(shape, ellipse, if (!is.null(colour) && !is.numeric(d[[colour]])) colour)) {
    d[[v]] <- factor(d[[v]], unique(as.character(samples[[v]])))
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$PCo1, y = .data$PCo2))
  if (!is.null(ellipse)) {
    big <- names(which(table(d[[ellipse]]) >= 4))
    p <- p + ggplot2::stat_ellipse(
      data = d[d[[ellipse]] %in% big, ],
      ggplot2::aes(group = .data[[ellipse]]), level = 0.9,
      colour = col[["taupe"]], linetype = "dashed", show.legend = FALSE
    )
  }
  point_aes <- ggplot2::aes(
    colour = if (!is.null(colour)) .data[[colour]],
    shape = if (!is.null(shape)) .data[[shape]]
  )
  points <- if (is.null(colour)) {
    ggplot2::geom_point(point_aes, size = 3, stroke = 0.9, colour = col[["olive"]])
  } else {
    ggplot2::geom_point(point_aes, size = 3, stroke = 0.9)
  }
  p <- p + points + axes + ggplot2::coord_equal() + theme_magreport()
  if (is.null(colour)) {
    # fixed colour, no scale
  } else if (is.numeric(d[[colour]])) {
    p <- p + ggplot2::scale_colour_gradientn(colours = c("#D4A24C", "#5E6B2F", "#2B3119"),
                                             name = colour_title)
  } else {
    p <- p + scale_colour_magreport(name = colour_title)
  }
  if (!is.null(shape)) {
    n <- nlevels(d[[shape]])
    if (is.null(shapes)) {
      if (n > 6) {
        stop("shape has ", n, " groups: give shapes, or 6 groups at most", call. = FALSE)
      }
      shapes <- c(16, 17, 15, 1, 2, 0)[seq_len(n)]
    } else if (length(shapes) < n) {
      stop("shapes has ", length(shapes), " values for ", n, " groups", call. = FALSE)
    }
    p <- p + ggplot2::scale_shape_manual(values = shapes, name = shape_title)
  }
  p
}

# Helpers ---------------------------------------------------------------------

is_otu_table <- function(x) all(c("gene", "sequence", "reads", "sample") %in% names(x))

profile_at_rank <- function(x, rank) {
  needed <- c("rank", "taxon", "sample", "rel_abundance")
  if (!all(needed %in% names(x))) {
    stop("x must come from read_singlem(), read_taxonomy_profile() or read_singlem_otus()",
         call. = FALSE)
  }
  out <- x[x$rank == rank, , drop = FALSE]
  if (nrow(out) == 0) {
    stop("No taxa at rank '", rank, "'. Ranks found: ",
         paste(unique(x$rank), collapse = ", "), call. = FALSE)
  }
  out
}

shannon <- function(v) {
  p <- v[v > 0] / sum(v)
  -sum(p * log(p))
}

inv_simpson <- function(v) {
  p <- v[v > 0] / sum(v)
  1 / sum(p^2)
}

# Draw n reads without replacement from a vector of counts
rarefy_counts <- function(counts, n) {
  if (sum(counts) == n) {
    return(counts)
  }
  picked <- sample.int(sum(counts), n)
  bins <- findInterval(picked, c(0, cumsum(counts)), left.open = TRUE)
  tabulate(bins, nbins = length(counts))
}

bray_curtis <- function(m) {
  n <- nrow(m)
  d <- matrix(0, n, n, dimnames = list(rownames(m), rownames(m)))
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      d[i, j] <- d[j, i] <- sum(abs(m[i, ] - m[j, ])) / sum(m[i, ] + m[j, ])
    }
  }
  stats::as.dist(d)
}

# Set the random seed and return a function that restores the previous state
local_seed <- function(seed) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  set.seed(seed)
  function() {
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }
}
