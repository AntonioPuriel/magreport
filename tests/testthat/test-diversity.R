toy_singlem <- function() {
  data.frame(
    rank = "genus",
    taxon = c("g__A", "g__B", "Unclassified",  "g__A", "g__B", "g__C", "Unclassified",
              "g__A", "Unclassified"),
    sample = c("s1", "s1", "s1",  "s2", "s2", "s2", "s2",  "s3", "s3"),
    coverage = c(5, 5, 10,  2, 2, 4, 2,  6, 2),
    rel_abundance = c(25, 25, 50,  20, 20, 40, 20,  75, 25),
    stringsAsFactors = FALSE
  )
}

toy_otus <- function() {
  data.frame(
    gene = rep(c("g1", "g2"), each = 6),
    sample = rep(rep(c("s1", "s2", "s3"), each = 2), 2),
    sequence = rep(c("AA", "CC"), 6),
    reads = c(10L, 10L,  20L, 0L,  5L, 15L,   8L, 8L,  30L, 2L,  4L, 4L),
    stringsAsFactors = FALSE
  )
}

test_that("alpha_diversity from a profile leaves the unclassified out", {
  a <- alpha_diversity(toy_singlem(), rank = "genus")
  expect_identical(a$sample, c("s1", "s2", "s3"))
  expect_equal(a$observed, c(2, 3, 1))
  expect_equal(a$shannon[1], log(2))
  expect_equal(a$inv_simpson[1], 2)
  expect_equal(a$shannon[3], 0)
  # Shannon of 2, 2, 4: p = 0.25, 0.25, 0.5
  expect_equal(a$shannon[2], -sum(c(0.25, 0.25, 0.5) * log(c(0.25, 0.25, 0.5))))
  expect_equal(a$classified, c(50, 80, 75))
  expect_identical(unique(a$rank), "genus")
})

test_that("alpha_diversity asks for a rank that exists", {
  expect_error(alpha_diversity(toy_singlem(), rank = "species"), "No taxa at rank")
  expect_error(alpha_diversity(data.frame(x = 1)), "read_singlem")
})

test_that("alpha_diversity from OTUs rarefies each marker gene", {
  a <- alpha_diversity(toy_otus(), min_reads = 8)
  expect_identical(a$sample, c("s1", "s2", "s3"))
  expect_identical(unique(a$rank), "OTU")
  expect_equal(unique(a$markers), 2)
  # s2 has a single OTU in g1 (20 reads) and is dominated in g2
  expect_true(all(a$observed[2] <= a$observed[c(1, 3)]))
  expect_true(all(a$observed >= 1 & a$observed <= 2))
  # Same seed, same result; the global random state is left alone
  set.seed(1)
  before <- stats::runif(1)
  set.seed(1)
  again <- alpha_diversity(toy_otus(), min_reads = 8)
  expect_equal(stats::runif(1), before)
  expect_equal(again, a)
  expect_error(alpha_diversity(toy_otus(), min_reads = 1000), "lower min_reads")
})

test_that("rarefy_counts keeps n reads and never adds an OTU", {
  set.seed(3)
  counts <- c(0L, 50L, 3L, 0L, 47L)
  for (k in 1:20) {
    r <- rarefy_counts(counts, 40)
    expect_equal(sum(r), 40)
    expect_true(all(r <= counts))
    expect_true(all(r[counts == 0] == 0))
  }
  expect_identical(rarefy_counts(counts, 100L), counts)
})

test_that("beta_diversity computes Bray-Curtis on the named taxa", {
  b <- beta_diversity(toy_singlem(), rank = "genus")
  expect_identical(b$sample, c("s1", "s2", "s3"))
  d <- as.matrix(attr(b, "distance"))
  # s1 = A 0.5, B 0.5; s3 = A 1 -> BC = 0.5
  expect_equal(d["s1", "s3"], 0.5)
  # s1 vs s2 (A 0.25, B 0.25, C 0.5): |0.25| + |0.25| + |0.5| over 2 = 0.5
  expect_equal(d["s1", "s2"], 0.5)
  expect_length(attr(b, "variance"), 2)
  expect_true(all(attr(b, "variance") >= 0 & attr(b, "variance") <= 100))

  bo <- beta_diversity(toy_otus())
  expect_identical(bo$sample, c("s1", "s2", "s3"))
  expect_error(beta_diversity(toy_singlem()[toy_singlem()$sample != "s3", ]), "at least 3")
})

test_that("bray_curtis matches vegan", {
  skip_if_not_installed("vegan")
  set.seed(4)
  m <- matrix(stats::rpois(40, 5), 5, dimnames = list(paste0("s", 1:5), NULL))
  m <- m / rowSums(m)
  expect_equal(as.vector(bray_curtis(m)), as.vector(vegan::vegdist(m, "bray")))
})

test_that("read_singlem_otus reads the tables and the archives", {
  path <- system.file("extdata", "example_contigs", "singlem_otus.tsv", package = "magreport")
  otus <- read_singlem_otus(path)
  expect_named(otus, c("gene", "sample", "sequence", "reads", "coverage", "taxonomy"))
  expect_setequal(unique(otus$sample), c("T0-C1", "T0-O1", "T3-C-D-1", "T3-O-D-1"))
  expect_type(otus$reads, "integer")
  expect_identical(attr(otus, "source"), "SingleM OTUs")

  archive <- tempfile(fileext = ".otu.json.gz")
  con <- gzfile(archive, "w")
  writeLines(paste0(
    '{"version": 4, "fields": ["gene", "sample", "sequence", "num_hits", "coverage", ',
    '"taxonomy", "read_names"], "otus": [',
    '["g1", "s1", "ACGT", 3, 4.5, "Root; d__Bacteria", ["r1", "r2", "r3"]], ',
    '["g1", "s1", "TTTT", 1, 1.5, "Root", ["r4"]]]}'), con)
  close(con)
  a <- read_singlem_otus(archive)
  expect_equal(a$reads, c(3L, 1L))
  expect_equal(a$coverage, c(4.5, 1.5))
  expect_error(read_singlem_otus(tempfile()), "File not found")
})

test_that("read_pipeline finds the SingleM OTU table of mag-pipeline 2.3.0", {
  dir <- withr::local_tempdir()
  example <- system.file("extdata", "example_contigs", package = "magreport")
  file.copy(file.path(example, "singlem"), dir, recursive = TRUE)
  otus <- file.path(dir, "singlem_otu_table.tsv.gz")
  con <- gzfile(otus, "w")
  writeLines(readLines(file.path(example, "singlem_otus.tsv")), con)
  close(con)

  run <- read_pipeline(dir)
  expect_s3_class(run$singlem_otus, "data.frame")
  expect_setequal(unique(run$singlem_otus$sample), c("T0-C1", "T0-O1", "T3-C-D-1", "T3-O-D-1"))
  expect_false(is.null(run$singlem))
})

test_that("the diversity plots build", {
  skip_if_not_installed("ggplot2")
  a <- alpha_diversity(toy_singlem(), rank = "genus")
  expect_s3_class(plot_alpha_diversity(a), "ggplot")

  samples <- data.frame(sample = c("s1", "s2", "s3"), day = c(0, 30, 30),
                        oil = c("Clean", "Clean", "Oiled"), moisture = c(NA, "D", "W"))
  p <- plot_alpha_diversity(a, samples, time = "day", condition = "oil", panel = "moisture")
  expect_s3_class(p, "ggplot")
  # s1 has no moisture: drawn in both panels
  expect_equal(sum(p$data$sample == "s1"), 2 * 3)
  expect_error(plot_alpha_diversity(a, samples[1:2, ], time = "day"), "missing from samples")
  invisible(ggplot2::ggplot_build(p))

  b <- beta_diversity(toy_singlem(), rank = "genus")
  expect_s3_class(plot_beta_diversity(b), "ggplot")
  q <- plot_beta_diversity(b, samples, colour = "day", shape = "oil")
  expect_s3_class(q, "ggplot")
  invisible(ggplot2::ggplot_build(q))
  expect_error(plot_beta_diversity(data.frame(sample = "a")), "beta_diversity")
})
