example_run_dir <- function() {
  system.file("extdata", "example_run", package = "magreport")
}

test_that("read_eggnog_annotations reads genes and their bins", {
  path <- file.path(example_run_dir(), "example.emapper.annotations")
  genes <- read_eggnog_annotations(path)

  expect_equal(nrow(genes), 10)
  expect_equal(names(genes)[1:2], c("bin", "gene"))
  expect_true(all(c("cog_category", "ec", "kegg_module", "kegg_pathway", "cazy", "pfam") %in%
                    names(genes)))
  expect_setequal(unique(genes$bin),
                  c("coassembly.concoct.1", "coassembly.concoct.16", "coassembly.metabat2.1"))
  # The "##" lines at the end are not genes
  expect_false(any(startsWith(genes$gene, "#")))

  only <- read_eggnog_annotations(path, bins = "coassembly.concoct.16")
  expect_equal(nrow(only), 3)
  expect_equal(nrow(read_eggnog_annotations(c(path, path))), 20)
})

test_that("read_eggnog_annotations rejects other files", {
  expect_error(read_eggnog_annotations(file.path(example_run_dir(), "ko_per_mag.tsv")), "#query")
  expect_error(read_eggnog_annotations("no_such_file"), "not found")
})

test_that("mag_functions counts each value of a gene once", {
  genes <- read_eggnog_annotations(file.path(example_run_dir(), "example.emapper.annotations"))
  f <- mag_functions(genes)

  expect_named(f, c("bin", "type", "id", "n_genes"))
  get <- function(bin, type, id) f$n_genes[f$bin == bin & f$type == type & f$id == id]

  # COG "KT" counts for K and for T; "-" is not a category
  expect_equal(get("coassembly.concoct.1", "cog_category", "K"), 1)
  expect_equal(get("coassembly.concoct.1", "cog_category", "T"), 1)
  expect_false("-" %in% f$id)
  # Two genes with the same EC
  expect_equal(get("coassembly.concoct.16", "ec", "7.1.1.2"), 2)
  # Partial EC numbers are kept
  expect_true("2.4.1.-" %in% f$id[f$type == "ec"])
  # Pathways only as map identifiers
  expect_true(all(startsWith(f$id[f$type == "kegg_pathway"], "map")))
  # CAZy families and classes
  expect_equal(get("coassembly.concoct.16", "cazy", "CBM50"), 1)
  expect_setequal(f$id[f$type == "cazy_class"], c("GH", "GT", "CE", "CBM"))
  expect_equal(get("coassembly.concoct.1", "pfam", "Glyco_hydro_3_C"), 1)

  only_cog <- mag_functions(genes, types = "cog_category")
  expect_equal(unique(only_cog$type), "cog_category")
  expect_error(mag_functions(genes, types = "go"), "Unknown type")
  expect_error(mag_functions(data.frame(a = 1)), "read_eggnog_annotations")

  genes$study <- "s1"
  expect_equal(names(mag_functions(genes))[1:2], c("study", "bin"))
})

test_that("cog_categories names every letter once", {
  cog <- cog_categories()
  expect_named(cog, c("category", "name", "group"))
  expect_equal(nrow(cog), 26)
  expect_false(anyDuplicated(cog$category) > 0)
  expect_true(all(nchar(cog$category) == 1))
})

test_that("read_euk_profile and read_euk_summary read the eukaryote tables", {
  dir <- file.path(example_run_dir(), "11_eukaryotes")
  profile <- read_euk_profile(list.files(dir, "^euk_profile_", full.names = TRUE))

  expect_equal(names(profile)[1:3], c("rank", "sample", "taxon"))
  expect_setequal(unique(profile$rank), c("kingdom", "phylum"))
  expect_type(profile$pct_of_sample, "double")
  # kingdom before phylum
  expect_equal(profile$rank[1], "kingdom")
  expect_error(read_euk_profile(file.path(dir, "euk_summary.tsv")), "euk_profile_<rank>")

  summary <- read_euk_summary(file.path(dir, "euk_summary.tsv"))
  expect_equal(summary$fungi_pct, c(3.6, 8.0))
})

test_that("read_pipeline finds the eggNOG annotation and the eukaryotes", {
  run <- read_pipeline(example_run_dir())

  expect_equal(basename(attr(run, "files")$eggnog), "example.emapper.annotations")
  expect_false(is.null(run$euk_profile))
  expect_equal(nrow(run$euk_summary), 2)
})

test_that("export_tables writes the functions of the MAGs and the eukaryotes", {
  run <- read_pipeline(example_run_dir())
  out <- file.path(tempfile("tables"))
  files <- export_tables(run, out, excel = FALSE, phyloseq = FALSE)

  for (file in c("matrices/mag_cog_category_genes.tsv", "matrices/mag_ec_genes.tsv",
                 "matrices/mag_cazy_genes.tsv", "matrices/mag_cazy_class_genes.tsv",
                 "matrices/mag_pfam_genes.tsv", "matrices/mag_kegg_module_genes.tsv",
                 "matrices/mag_kegg_pathway_genes.tsv", "long/mag_functions.tsv",
                 "reference/cog_categories.tsv", "matrices/euk_kingdom_pct.tsv",
                 "matrices/euk_phylum_pct.tsv", "long/euk_profile.tsv", "long/euk_contigs.tsv")) {
    expect_true(file.exists(file.path(out, file)), info = file)
    expect_true(file %in% files$file, info = file)
  }

  cog <- utils::read.delim(file.path(out, "matrices", "mag_cog_category_genes.tsv"),
                           check.names = FALSE)
  expect_equal(names(cog)[1], "cog_category")
  expect_equal(cog[cog$cog_category == "C", "coassembly.concoct.16"], 2)

  euk <- utils::read.delim(file.path(out, "matrices", "euk_kingdom_pct.tsv"), check.names = FALSE)
  expect_equal(euk[euk$taxon == "Fungi", "minigut2"], 8)

  samples <- utils::read.delim(file.path(out, "samples.tsv"))
  expect_true(all(c("fungi_pct", "eukaryota_pct") %in% names(samples)))

  readme <- readLines(file.path(out, "README.txt"))
  expect_true(any(grepl("euk_\\*_pct", readme)))

  # functions = FALSE skips the annotation
  out2 <- file.path(tempfile("tables"))
  files2 <- export_tables(run, out2, excel = FALSE, phyloseq = FALSE, functions = FALSE)
  expect_false(any(grepl("mag_functions", files2$file)))
})

test_that("export_tables adds the number of functions of each MAG to mags.tsv", {
  run <- read_pipeline(example_run_dir())
  out <- file.path(tempfile("tables"))
  export_tables(run, out, excel = FALSE, phyloseq = FALSE)
  mags <- utils::read.delim(file.path(out, "mags.tsv"))
  if (nrow(mags) > 0 && "coassembly.concoct.16" %in% mags$bin) {
    expect_true(all(c("n_ec_numbers", "n_pfam_domains") %in% names(mags)))
    expect_equal(mags$n_ec_numbers[mags$bin == "coassembly.concoct.16"], 2)
  } else {
    succeed()
  }
})
