#' Find and read every table of a mag-pipeline run
#'
#' Reads the output tables of mag-pipeline from a directory. When the
#' directory holds `manifest.json` (mag-pipeline 2.1.0 or later), the tables
#' it lists are read ([read_manifest()]). Otherwise the tables are looked for by
#' name, whatever the folder layout is: the `results/` directory of a run, or a
#' folder where the tables were copied together.
#'
#' @param results_dir Directory of the run: with `manifest.json` at its top, or
#'   searched recursively.
#' @param depth If `FALSE`, the contig depth tables are not read. They have one
#'   row per contig and sample, several GB in large runs, and [mag_report()]
#'   does not use them.
#'
#' @return A list with the elements `mags`, `mimag`, `bins`, `mapping`,
#'   `depth`, `assembly`, `kos`, `annotation`, `hydrocarbon` and `abundance`,
#'   each one a data frame or `NULL` when the table is not found. When the MIMAG
#'   table exists, `abundance` is restricted to its genomes (the dereplicated
#'   representatives).
#'
#'   The profiles of the community without MAGs (mag-pipeline 2.0.0 or later)
#'   are in `catalog` ([read_catalog_stats()]), `profile_stats`
#'   ([read_profile_stats()]), `contig_taxonomy` ([read_taxonomy_profile()]),
#'   `contig_kos`, `contig_canthyd`, `contig_hadeg` ([read_feature_profile()])
#'   and `singlem` ([read_singlem()]), and the SingleM OTUs of every sample
#'   (`singlem_otu_table.tsv.gz`, mag-pipeline 2.3.0) in `singlem_otus`
#'   ([read_singlem_otus()]). The GUNC reports of every bin set
#'   (`--gunc_db`) are in `gunc` ([read_gunc()]). For SingleM, the table of all samples is
#'   preferred, then the profile of each sample, then the tables per rank.
#'   The clusters of the dereplication (`--dereplicate`) are in `clusters`,
#'   with the columns `representative` and `member`.
#'
#'   **Abundance of the MAGs.** When the directory holds
#'   `mag_abundance_all_samples.tsv`, the reads of every sample mapped to the
#'   dereplicated MAGs (for example with CoverM, when the pipeline mapped each
#'   sample only to its own assembly), it is read instead of
#'   `mag_abundance.tsv`. Either way `abundance` is restricted to the
#'   dereplicated MAGs: those of the MIMAG table, else the representatives of
#'   `clusters`. The DAS Tool summaries (`--refine`) are in `dastool`, and the
#'   reads of each sample outside the MAGs (`unmapped_reads.tsv`, next to
#'   `mag_abundance_all_samples.tsv`) in `unmapped`. The genes called on
#'   the contigs of each assembly are in `contig_genes`, and the genes of the
#'   catalog detected in each sample in `gene_abundance`. The paths of the
#'   trees of the MAGs (`--mag_tree`) and their alignments are in `mag_tree`
#'   and `mag_tree_msa` of the attribute `"files"`, and those of the eggNOG
#'   annotation of the genes of the MAGs (`*.emapper.annotations`, outside
#'   `08_contigs/`) in `eggnog`: it is large, so it is not read here but by
#'   [export_tables()] ([read_eggnog_annotations()]). The eukaryotes of each
#'   sample (`11_eukaryotes/`, a separate step on the assemblies) are in
#'   `euk_profile` and `euk_summary` ([read_euk_profile()]).
#'
#'   The attribute `"files"` holds the paths that were used, and the attribute
#'   `"manifest"` the manifest of the run (`NULL` without one). The attribute
#'   `"run_info"` describes the run (pipeline version, databases, parameters):
#'   the manifest, or else `run_info.txt` read with [read_run_info()].
#'
#'   **Several runs.** With several directories, or a named one, every table
#'   of every run is stacked with a first column `study` (the names of
#'   `results_dir`; without names, the directory names). Columns that only
#'   some runs have are filled with `NA`. Bin and sample names may repeat
#'   between studies, so join tables by `study` and `bin`, as [plot_gunc()]
#'   and [mag_recovery()] do. The attributes `"files"`, `"manifest"` and
#'   `"run_info"` become lists with one element per study, and the attribute
#'   `"studies"` holds the study names.
#' @export
#'
#' @examples
#' results_dir <- system.file("extdata", "example_run", package = "magreport")
#' run <- read_pipeline(results_dir)
#' names(run)
#' nrow(run$mags)
#'
#' # Several runs, for example the studies of a catalog
#' runs <- read_pipeline(c(
#'   gut = system.file("extdata", "example_run", package = "magreport"),
#'   sediment = system.file("extdata", "marine_honour", package = "magreport")
#' ))
#' table(runs$mags$study)
#' table(runs$mimag$study)
read_pipeline <- function(results_dir, depth = TRUE) {
  if (length(results_dir) == 0) {
    stop("No results directory given", call. = FALSE)
  }
  if (length(results_dir) == 1 && is.null(names(results_dir))) {
    return(read_pipeline_one(results_dir, depth = depth))
  }

  studies <- names(results_dir)
  if (is.null(studies)) {
    studies <- basename(normalizePath(results_dir, mustWork = FALSE))
  }
  if (anyNA(studies) || any(studies == "")) {
    stop("Every results directory needs a study name", call. = FALSE)
  }
  if (anyDuplicated(studies)) {
    stop("Study names must be unique: ", paste(unique(studies[duplicated(studies)]), collapse = ", "),
         "; name them, as in c(study1 = dir1, study2 = dir2)", call. = FALSE)
  }

  runs <- lapply(results_dir, read_pipeline_one, depth = depth)
  names(runs) <- studies

  out <- lapply(stats::setNames(names(runs[[1]]), names(runs[[1]])), function(table) {
    bind_studies(lapply(runs, `[[`, table))
  })
  for (what in c("files", "manifest", "run_info")) {
    attr(out, what) <- lapply(runs, attr, what)
  }
  attr(out, "studies") <- studies
  out
}

# Stack the same table of several studies, with a first column `study`.
# Columns missing in some studies are filled with NA; factors stay factors
# when their levels agree.
bind_studies <- function(tables) {
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0) {
    return(NULL)
  }
  columns <- unique(unlist(lapply(tables, names)))
  filled <- lapply(names(tables), function(study) {
    x <- tables[[study]]
    for (column in setdiff(columns, names(x))) {
      x[[column]] <- rep(NA, nrow(x))
    }
    x <- x[, columns, drop = FALSE]
    cbind(data.frame(study = rep(study, nrow(x)), stringsAsFactors = FALSE), x)
  })
  out <- do.call(rbind, filled)
  rownames(out) <- NULL
  source <- unique(unlist(lapply(tables, attr, "source")))
  if (length(source) > 0) {
    attr(out, "source") <- paste(source, collapse = " + ")
  }
  out
}

# Join key of a table: the bin, within its study when there are several
bin_key <- function(x) {
  if ("study" %in% names(x)) paste(x$study, x$bin, sep = "\r") else x$bin
}

read_pipeline_one <- function(results_dir, depth = TRUE) {
  if (!dir.exists(results_dir)) {
    stop("Directory not found: ", results_dir, call. = FALSE)
  }

  manifest <- NULL
  if (file.exists(file.path(results_dir, "manifest.json"))) {
    manifest <- read_manifest(results_dir)
    files <- manifest_files(manifest)
  } else {
    files <- find_pipeline_files(results_dir)
  }

  # The reads of every sample mapped to the MAGs, when they were mapped apart
  all_samples <- find_all(results_dir, "^mag_abundance_all_samples\\.tsv(\\.gz)?$")
  if (!is.null(all_samples)) {
    files["abundance"] <- list(all_samples[1])
  }
  # list(NULL[1]) keeps the element when there is no file
  files["unmapped"] <- list(find_all(results_dir, "^unmapped_reads\\.tsv(\\.gz)?$")[1])
  # Not in the manifest either: the genes called on each assembly
  files["contig_genes"] <- list(find_all(results_dir, "\\.genes\\.stats\\.tsv(\\.gz)?$"))
  # The eggNOG annotation of the genes of the MAGs (not of the gene catalog):
  # only its path, it is large and read by export_tables()
  eggnog <- find_all(results_dir, "\\.emapper\\.annotations(\\.gz)?$")
  eggnog <- eggnog[!grepl("(^|/)08_contigs/", eggnog)]
  files["eggnog"] <- list(if (length(eggnog) == 0) NULL else eggnog)
  # The eukaryotes of each sample (11_eukaryotes, a separate step)
  files["euk_profile"] <- list(find_all(results_dir, "^euk_profile_[a-z]+\\.tsv(\\.gz)?$"))
  files["euk_summary"] <- list(find_all(results_dir, "^euk_summary\\.tsv(\\.gz)?$")[1])
  files["euk_contigs"] <- list(find_all(results_dir, "^euk_contigs_all_samples\\.tsv(\\.gz)?$")[1])

  if (!isTRUE(depth)) {
    files["depth"] <- list(NULL)
  }
  out <- read_pipeline_tables(files)
  attr(out, "files") <- files
  attr(out, "manifest") <- manifest
  attr(out, "run_info") <- if (!is.null(manifest)) {
    manifest
  } else if (!is.null(files$run_info)) {
    read_run_info(files$run_info)
  }
  out
}

# The tables of a run without manifest.json (mag-pipeline 2.0.0 or earlier, or
# tables copied together), found by name
find_pipeline_files <- function(results_dir) {
  find_one <- function(pattern) {
    hits <- list.files(results_dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
    if (length(hits) == 0) NULL else hits[1]
  }

  list(
    mags     = find_one("^mag_quality\\.tsv$"),
    bins     = find_one("^bin_summary\\.tsv$"),
    mapping  = find_one("^mapping_summary\\.tsv$"),
    depth    = find_all(results_dir, "\\.depth\\.txt(\\.gz)?$"),
    assembly = find_all(results_dir, "\\.contigs\\.stats\\.tsv(\\.gz)?$"),
    kos        = find_one("^ko_per_mag\\.tsv$"),
    annotation = find_one("^annotation_stats\\.tsv$"),
    mimag       = find_one("^mimag_quality\\.tsv$"),
    hydrocarbon = find_one("^hydrocarbon_per_mag\\.tsv$"),
    abundance   = find_one("^mag_abundance\\.tsv(\\.gz)?$"),
    catalog         = find_one("^gene_catalog\\.stats\\.tsv$"),
    profile_stats   = find_one("^profile_stats\\.tsv$"),
    contig_taxonomy = find_one("^taxonomy_per_sample\\.tsv(\\.gz)?$"),
    contig_kos      = find_one("^ko_per_sample\\.tsv(\\.gz)?$"),
    contig_canthyd  = find_one("^canthyd_per_sample\\.tsv(\\.gz)?$"),
    contig_hadeg    = find_one("^hadeg_per_sample\\.tsv(\\.gz)?$"),
    singlem         = find_singlem(results_dir),
    singlem_otus    = find_one("^singlem_otu_table\\.tsv(\\.gz)?$"),
    gunc            = find_all(results_dir, "\\.gunc\\.tsv(\\.gz)?$"),
    clusters        = find_one("^dereplication_clusters\\.tsv$"),
    dastool         = find_all(results_dir, "_DASTool_summary\\.tsv(\\.gz)?$"),
    mag_tree        = find_all(results_dir, "^(bac120|ar53)\\.tree$"),
    mag_tree_msa    = find_all(results_dir, "^(bac120|ar53)\\.user_msa\\.fasta(\\.gz)?$"),
    gene_abundance  = find_one("^gene_abundance_stats\\.tsv(\\.gz)?$"),
    run_info        = find_one("^run_info\\.txt$")
  )
}

find_all <- function(results_dir, pattern) {
  hits <- sort(list.files(results_dir, pattern = pattern, recursive = TRUE, full.names = TRUE))
  if (length(hits) == 0) NULL else hits
}

read_pipeline_tables <- function(files) {
  read_if <- function(path, reader) {
    if (is.null(path)) NULL else reader(path)
  }

  out <- list(
    mags     = read_if(files$mags, read_mag_quality),
    bins     = read_if(files$bins, read_bin_summary),
    mapping  = read_if(files$mapping, read_mapping_summary),
    depth    = read_if(files$depth, read_depths),
    assembly = read_if(files$assembly, function(paths) {
      do.call(rbind, lapply(paths, read_pipeline_table))
    }),
    kos        = read_if(files$kos, read_ko_table),
    annotation = read_if(files$annotation, read_annotation_stats),
    mimag       = read_if(files$mimag, read_mimag_quality),
    hydrocarbon = read_if(files$hydrocarbon, read_hydrocarbon_genes)
  )

  clusters <- read_if(files$clusters, function(p) {
    read_pipeline_table(p, required = c("representative", "member"))
  })

  # list() keeps the element when the table is missing (NULL)
  out["abundance"] <- list(read_if(files$abundance, function(p) {
    bins <- if (!is.null(out$mimag)) {
      out$mimag$bin
    } else if (!is.null(clusters) && nrow(clusters) > 0) {
      unique(clusters$representative)
    }
    read_mag_abundance(p, bins = bins)
  }))

  out["catalog"] <- list(read_if(files$catalog, read_catalog_stats))
  out["profile_stats"] <- list(read_if(files$profile_stats, read_profile_stats))
  out["contig_taxonomy"] <- list(read_if(files$contig_taxonomy, read_taxonomy_profile))
  for (name in c("contig_kos", "contig_canthyd", "contig_hadeg")) {
    out[name] <- list(read_if(files[[name]], function(p) {
      read_feature_profile(p, total_tpm = out$profile_stats)
    }))
  }
  out["singlem"] <- list(read_if(files$singlem, read_singlem_tables))
  out["singlem_otus"] <- list(read_if(files$singlem_otus, read_singlem_otus))
  out["gunc"] <- list(read_if(files$gunc, read_gunc))
  out["clusters"] <- list(clusters)
  out["dastool"] <- list(read_if(files$dastool, read_dastool_summary))
  out["unmapped"] <- list(read_if(files$unmapped, read_unmapped_reads))
  out["contig_genes"] <- list(read_if(files$contig_genes, function(paths) {
    do.call(rbind, lapply(paths, read_pipeline_table, required = c("assembly", "n_genes")))
  }))
  out["gene_abundance"] <- list(read_if(files$gene_abundance, function(p) {
    read_pipeline_table(p, required = c("sample", "n_genes_detected"))
  }))
  out["euk_profile"] <- list(read_if(files$euk_profile, read_euk_profile))
  out["euk_summary"] <- list(read_if(files$euk_summary, read_euk_summary))
  out
}

# The SingleM tables of a run: the profile of all samples, else those of each
# sample, else the taxon-by-sample tables of every rank
find_singlem <- function(results_dir) {
  find_all <- function(pattern) {
    sort(list.files(results_dir, pattern = pattern, recursive = TRUE, full.names = TRUE))
  }
  extras <- find_all("^singlem_profiles_with_extras\\.tsv(\\.gz)?$")
  if (length(extras) > 0) {
    return(extras[1])
  }
  per_sample <- find_all("\\.singlem\\.tsv(\\.gz)?$")
  if (length(per_sample) > 0) {
    return(per_sample)
  }
  ranks <- paste(taxonomic_ranks(), collapse = "|")
  by_rank <- find_all(paste0("^singlem_(", ranks, ")\\.tsv(\\.gz)?$"))
  if (length(by_rank) > 0) by_rank else NULL
}

read_singlem_tables <- function(paths) {
  if (length(paths) > 1 && all(grepl("^singlem_[a-z]+\\.tsv", basename(paths)))) {
    out <- do.call(rbind, lapply(paths, read_singlem))
    attr(out, "source") <- "SingleM"
    out
  } else {
    read_singlem(paths)
  }
}

#' Summarise several runs side by side
#'
#' One row per study of runs read together with [read_pipeline()]: samples,
#' bins, MAGs of each quality, bins that fail GUNC and pipeline version. The
#' MAGs are those of the MIMAG table (the dereplicated genomes) when a study
#' has one, else those of the CheckM2 table.
#'
#' @param run A list returned by [read_pipeline()] with several directories.
#'
#' @return A data frame with one row per study and the columns `study`,
#'   `pipeline`, `samples`, `bins`, `high`, `medium`, `low` and `gunc_fail`
#'   (`NA` when the table behind a column is missing).
#' @export
#'
#' @examples
#' runs <- read_pipeline(c(
#'   gut = system.file("extdata", "example_run", package = "magreport"),
#'   sediment = system.file("extdata", "marine_honour", package = "magreport")
#' ))
#' summarise_studies(runs)
summarise_studies <- function(run) {
  studies <- attr(run, "studies")
  if (is.null(studies)) {
    stop("run holds a single run: read several with read_pipeline(c(a = dir1, b = dir2))",
         call. = FALSE)
  }

  in_study <- function(x, study) {
    if (is.null(x)) NULL else x[x$study == study, , drop = FALSE]
  }

  rows <- lapply(studies, function(study) {
    samples <- unique(c(in_study(run$mapping, study)$sample,
                        in_study(run$singlem, study)$sample,
                        in_study(run$profile_stats, study)$sample))
    mimag <- in_study(run$mimag, study)
    mags <- if (!is.null(mimag) && nrow(mimag) > 0) mimag else in_study(run$mags, study)
    count <- function(level) {
      if (is.null(mags) || nrow(mags) == 0) NA_integer_ else sum(mags$quality == level, na.rm = TRUE)
    }
    gunc <- in_study(run$gunc, study)
    info <- attr(run, "run_info")[[study]]
    data.frame(
      study = study,
      pipeline = if (is.null(info$pipeline$version)) NA_character_ else info$pipeline$version,
      samples = if (length(samples) == 0) NA_integer_ else length(samples),
      bins = if (is.null(run$bins) || !study %in% run$bins$study) NA_integer_ else
        nrow(binner_bins(in_study(run$bins, study))),
      high = count("high"),
      medium = count("medium"),
      low = count("low"),
      gunc_fail = if (is.null(gunc) || nrow(gunc) == 0) NA_integer_ else sum(!gunc$pass, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# The depth tables of every assembly, stacked, with a first column `assembly`
# taken from the file name (<assembly>.depth.txt)
read_depths <- function(paths) {
  tables <- lapply(paths, function(path) {
    x <- read_depth(path)
    assembly <- sub("\\.depth\\.txt(\\.gz)?$", "", basename(path))
    cbind(data.frame(assembly = rep(assembly, nrow(x)), stringsAsFactors = FALSE), x)
  })
  out <- do.call(rbind, tables)
  rownames(out) <- NULL
  out
}
