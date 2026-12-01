marine_dir <- function() system.file("extdata", "marine_honour", package = "magreport")

write_tsv <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

test_that("read_dastool_summary stacks the assemblies and skips empty files", {
  dir <- withr::local_tempdir()
  a <- file.path(dir, "S1_DASTool_summary.tsv")
  b <- file.path(dir, "S_2_DASTool_summary.tsv")
  empty <- file.path(dir, "S3_DASTool_summary.tsv")
  write_tsv(data.frame(bin = c("x", "y"), bin_set = c("concoct", "metabat2"), bin_score = c(1, 0.5)), a)
  write_tsv(data.frame(bin = "z", bin_set = "metabat2", bin_score = 0.7), b)
  file.create(empty)

  x <- read_dastool_summary(c(a, b, empty))
  expect_equal(x$assembly, c("S1", "S1", "S_2"))
  expect_equal(x$bin_score, c(1, 0.5, 0.7))
  expect_null(read_dastool_summary(empty))
  expect_error(read_dastool_summary(file.path(dir, "nope")), "File not found")
})

test_that("read_unmapped_reads adds the reads in the MAGs", {
  path <- withr::local_tempfile(fileext = ".tsv")
  write_tsv(data.frame(sample = c("01", "02"), unmapped_reads_pct = c(99.58, 40)), path)
  x <- read_unmapped_reads(path)
  expect_equal(x$sample, c("01", "02"))
  expect_equal(x$reads_in_mags_pct, c(0.42, 60))
})

test_that("plot_reads_in_mags drops the mapping when a sample has several assemblies", {
  skip_if_not_installed("ggplot2")
  unmapped <- data.frame(sample = c("a", "b"), reads_in_mags_pct = c(10, 5))
  mapping <- data.frame(sample = c("a", "b"), overall_alignment_rate_pct = c(80, 70))
  expect_equal(nrow(plot_reads_in_mags(unmapped, mapping)$data), 4)
  expect_equal(levels(plot_reads_in_mags(unmapped, mapping)$data$sample), c("b", "a"))
  expect_equal(nrow(plot_reads_in_mags(unmapped, rbind(mapping, mapping))$data), 2)
  expect_error(plot_reads_in_mags(mapping), "read_unmapped_reads")
})

test_that("mag_profile adds up the MAGs of each taxon", {
  abundance <- data.frame(
    bin = c("a", "b", "c", "a", "b", "c"),
    sample = rep(c("s1", "s2"), each = 3),
    rel_abundance = c(50, 30, 20, 0, 100, 0)
  )
  mags <- data.frame(bin = c("a", "b"), phylum = c("P1", "P1"), genus = c("G1", NA))
  x <- mag_profile(abundance, mags)
  value <- function(rank, taxon, sample) {
    x$rel_abundance[x$rank == rank & x$taxon == taxon & x$sample == sample]
  }
  expect_equal(value("phylum", "P1", "s1"), 80)
  expect_equal(value("phylum", "Unclassified", "s1"), 20)
  expect_equal(value("genus", "Unclassified", "s2"), 100)
  expect_equal(attr(x, "source"), "MAGs")
  expect_error(mag_profile(abundance, mags["bin"]), "taxonomic rank")
})

test_that("plot_mag_heatmap uses the share of the reads when there is one", {
  skip_if_not_installed("ggplot2")
  x <- data.frame(
    bin = rep(c("a", "b", "c"), 2), sample = rep(c("s1", "s2"), each = 3),
    rel_abundance = c(90, 10, 0, 50, 50, 0)
  )
  mags <- data.frame(bin = c("a", "b"), phylum = c("P1", "P2"), genus = c("G1", NA))
  p <- plot_mag_heatmap(x, mags)
  expect_equal(levels(p$data$bin), c("P2 (b)", "G1 (a)"))
  expect_equal(max(p$data$fill, na.rm = TRUE), 90)

  x$reads_pct <- c(1, 4, 0, 0, 2, 0)
  p <- plot_mag_heatmap(x, top = 1)
  expect_equal(levels(p$data$bin), "b")
  expect_equal(p$data$fill, c(4, 2))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  x$reads_pct <- 0
  expect_error(plot_mag_heatmap(x), "No MAG was detected")
})

test_that("summarise_clusters counts genomes and assemblies", {
  clusters <- data.frame(representative = c("b", "a", "a", "a"), member = c("b", "a", "c", "d"))
  expect_equal(
    summarise_clusters(clusters),
    data.frame(representative = c("a", "b"), n_genomes = c(3L, 1L))
  )
  mags <- data.frame(
    bin = c("a", "b", "c", "d"), assembly = c("S1", "S1", "S2", "S2"),
    quality = c("high", "low", "medium", "medium"), genus = c("G1", NA, "G1", "G1")
  )
  x <- summarise_clusters(clusters, mags)
  expect_equal(x$n_assemblies, c(2L, 1L))
  expect_equal(x$quality, c("high", "low"))
  expect_equal(x$taxon, c("G1", NA))
  # Members missing from the table: the number of assemblies is unknown
  expect_equal(summarise_clusters(clusters, mags[1:2, ])$n_assemblies, c(NA, 1L))
})

test_that("read_pipeline and mag_report use DAS Tool, the clusters and the unmapped reads", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("ggplot2")
  skip_if_not(rmarkdown::pandoc_available(), "pandoc is not available")
  dir <- withr::local_tempdir()
  example <- system.file("extdata", "example_run", package = "magreport")
  file.copy(file.path(example, c("mag_quality.tsv", "mapping_summary.tsv", "bin_summary.tsv")), dir)
  quality <- read_mag_quality(file.path(dir, "mag_quality.tsv"))
  reps <- quality$bin[quality$quality == "medium"]
  others <- setdiff(quality$bin, reps)
  write_tsv(
    data.frame(representative = c(reps, reps[1]), member = c(reps, others[1])),
    file.path(dir, "dereplication_clusters.tsv")
  )
  ab <- expand.grid(bin = reps, sample = c("minigut1", "minigut2"), stringsAsFactors = FALSE)
  ab$mean_depth <- seq_len(nrow(ab))
  ab$covered_fraction <- 0.5
  ab$reads_pct <- seq_len(nrow(ab))
  write_tsv(ab, file.path(dir, "mag_abundance_all_samples.tsv"))
  write_tsv(
    data.frame(sample = c("minigut1", "minigut2"), unmapped_reads_pct = c(94, 85)),
    file.path(dir, "unmapped_reads.tsv")
  )
  write_tsv(
    data.frame(bin = reps, bin_set = "metabat2", bin_score = 0.9),
    file.path(dir, "coassembly_DASTool_summary.tsv")
  )

  run <- read_pipeline(dir)
  expect_equal(run$unmapped$reads_in_mags_pct, c(6, 15))
  expect_equal(nrow(run$dastool), length(reps))
  expect_setequal(magreport:::final_mags(run)$bin, reps)

  out <- file.path(dir, "report.html")
  mag_report(dir, out)
  html <- paste(readLines(out, warn = FALSE), collapse = "\n")
  expect_match(html, "Bins kept by DAS Tool", fixed = TRUE)
  expect_match(html, "Largest clusters", fixed = TRUE)
  expect_match(html, "10.5 %", fixed = TRUE)
  expect_match(html, "Most abundant MAGs (up to 25 shown)", fixed = TRUE)
  expect_match(html, "No tree of the MAGs found", fixed = TRUE)
})

test_that("read_pipeline keeps the path of the MAG tree", {
  files <- attr(read_pipeline(marine_dir()), "files")
  expect_equal(basename(files$mag_tree), "bac120.tree")
})
