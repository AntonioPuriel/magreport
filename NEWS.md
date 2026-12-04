# magreport 0.14.1

* The example eukaryote tables (`inst/extdata/example_run/11_eukaryotes`)
  now write the lineage as `metaeuk taxtocontig` does, with Eukaryota
  without a rank prefix (`-_Eukaryota`, not `d_Eukaryota`). The readers do
  not parse the lineage, so the results do not change.

# magreport 0.14.0

## Functions of the MAGs

* New `read_eggnog_annotations()` reads the eggNOG-mapper annotation of the
  genes of the MAGs (`07_function/*.emapper.annotations`), and
  `mag_functions()` counts per MAG the genes with each COG category, EC
  number, KEGG module and pathway, CAZy family and class, and Pfam domain.
  `cog_categories()` names the COG categories.
* `read_pipeline()` keeps the path of that annotation in `files$eggnog` (the
  one of the gene catalog, in `08_contigs/`, is left out). It is not read
  there because it is large.
* `export_tables()` (new argument `functions = TRUE`) writes the matrices
  `matrices/mag_<function>_genes.tsv` (COG category, EC, KEGG module and
  pathway, CAZy family and class, Pfam; function x MAG), the long table
  `long/mag_functions.tsv` and `reference/cog_categories.tsv`, and adds to
  `mags.tsv` the number of EC numbers, KEGG modules, CAZy families and Pfam
  domains of each MAG.

## Eukaryotes

* New `read_euk_profile()` and `read_euk_summary()` read the eukaryotic
  contigs of each sample (EukRep, MetaEuk and `metaeuk taxtocontig`), written
  by a separate step on the assemblies in `11_eukaryotes/`.
  `read_pipeline()` reads them into `euk_profile` and `euk_summary`.
* `export_tables()` writes `matrices/euk_<rank>_pct.tsv` (taxon x sample, %
  of the bases of the sample), `long/euk_profile.tsv`, every eukaryotic contig
  in `long/euk_contigs.tsv`, and the % of eukaryotes and fungi of each sample
  in `samples.tsv`.

# magreport 0.13.1

Fixes of the report of several studies (`mag_report()` with several
directories), seen on two real studies:

* The summary counts the samples once (the mapping table has one row per
  sample and assembly), within their study.
* The bins kept by DAS Tool are no longer counted again as bins of another
  binner: the summary and `summarise_studies()` count the bins of the
  binners, and say how many DAS Tool kept.
* "MAGs assessed" is now "Bins assessed with CheckM2" (every bin, before
  dereplication), and a new line counts the dereplicated MAGs (MIMAG). The
  table of quality categories says it counts bins.
* The taxonomy figure draws the dereplicated MAGs, the ones GTDB-Tk
  classifies, instead of every bin (most of them shown as unclassified).
* `plot_mapping_rates()`: one panel per study and assembly, each with only
  its own samples; the rate is written next to the bars only when there are
  40 or fewer (new argument `labels`). The report sizes the figure to the
  number of samples.
* The gene catalog and SingleM lines of the summary say which studies they
  come from, when not every study has them. The section on the community
  represented by the MAGs names the studies with a profile and gives the
  medians per study.
* `describe_run()` leaves the e-mail address of the user (`--email`,
  `--email_on_fail`) out of the parameters and the command line, so it is
  no longer in the methods of the report nor in `export_tables()`.
* The report no longer turns the `--` of command lines into dashes (they
  showed as an unknown character on Windows).
* `plot_mag_recovery()`: the caption spoke of grey marks, which are beige.

# magreport 0.13.0

* `read_pipeline()` reads the SingleM OTU tables of mag-pipeline 2.3.0
  (`singlem_otu_table.tsv.gz`) into `singlem_otus`, and `read_manifest()`
  knows `schema_version` 1.2.
* `mag_report()`: the "Diversity" subsection uses the SingleM OTUs of each
  sample, or the SingleM genera for runs without OTU tables.

# magreport 0.12.0

* New functions for the diversity of the community: `alpha_diversity()`
  (observed taxa or OTUs, Shannon and inverse Simpson) and `beta_diversity()`
  (Bray-Curtis distances and their PCoA), with `plot_alpha_diversity()` and
  `plot_beta_diversity()`. They take a SingleM or CAT profile at one rank, or
  SingleM OTU tables, which do not depend on naming the organisms: each marker
  gene is rarefied to the same depth and the median over genes is kept.
  `plot_alpha_diversity()` draws the samples over time by condition, and the
  samples without a treatment yet (a baseline) in every panel.
* `read_singlem_otus()` reads the OTU tables of SingleM, plain
  (`--otu-table`) or archived (`--archive-otu-table`, `.otu.json.gz`).
* `mag_report()` has a "Diversity" subsection in the community profile: the
  alpha and beta diversity of the SingleM genera of each sample.
* `inst/extdata/example_contigs/singlem_otus.tsv`: a small OTU table with real
  reads of PRJNA1340876 for the examples.

# magreport 0.11.0

* `mag_report()` has three new sections. "Dereplication": the clusters of galah.
  "MAG abundance": the share of the reads in the MAGs, their composition by
  phylum, a heatmap and a table of the most abundant ones. "MAG tree": the tree
  of `--mag_tree`, drawn when ggtree, ggnewscale and ape are installed. The
  section on the bins also counts those kept by DAS Tool, by binner.
* `read_pipeline()` reads the DAS Tool summaries (`dastool`) and
  `unmapped_reads.tsv` (`unmapped`), and finds the trees of the MAGs.
  `export_tables()` writes both tables in `long/`.
* `export_tables()` copies the trees of the MAGs and their alignments to
  `trees/`, and writes the genes called on each assembly and the genes of the
  catalog detected in each sample (also in `samples.tsv`). `README.txt` lists
  the large files left in the results directory and their paths.
* New functions: `read_dastool_summary()`, `read_unmapped_reads()`,
  `plot_reads_in_mags()`, `mag_profile()`, `plot_mag_heatmap()` and
  `summarise_clusters()`.
* `plot_mag_tree()` takes the table of `read_mag_quality()` too: the quality
  ring is then labelled as CheckM2, not as MIMAG.

# magreport 0.10.0

* `export_tables()` writes every table of a run ready for other tools (R,
  Python, Excel, vegan, phyloseq): one row per sample, assembly, bin and MAG
  (`mags.tsv` joins quality, taxonomy, GUNC, abundance across samples, KOs and
  hydrocarbon markers); feature x sample matrices of the MAGs, the CAT and
  SingleM profiles of every rank and the KEGG, CANT-HYD and HADEG profiles of
  the gene catalog, each as measured (depth, TPM, coverage) and as a
  percentage of the sample; the long tables; the methods of the run; an Excel
  file with the summaries and matrices (needs writexl); phyloseq objects of
  the MAGs and of the SingleM lineages (needs phyloseq); and a `README.txt`
  that describes every file and its units. With several studies the samples
  and bins of the matrices are named `<study>__<name>`.
* `export_tables()` notes in the README when every MAG has reads in a single
  sample (each sample mapped only to its own assembly): the MAG matrices then
  cannot compare a MAG between samples.
* `mag_report(tables = TRUE)` also writes those tables in `magreport_tables/`
  next to the report.
* `read_pipeline()` reads the dereplication clusters
  (`dereplication_clusters.tsv`, `--dereplicate`) into `clusters`, and
  restricts the MAG abundance to their representatives when there is no MIMAG
  table. `mags.tsv` then holds the representatives, with the size of their
  cluster.
* When the results hold `mag_abundance_all_samples.tsv` (every sample mapped to
  the dereplicated MAGs, for example with CoverM after a run that mapped each
  sample only to its own assembly), `read_pipeline()` reads it instead of
  `mag_abundance.tsv`. Its extra columns become new outputs of
  `export_tables()`: the % of the reads of each sample in each MAG
  (`matrices/mag_reads_pct.tsv`, and `reads_in_mags_pct` in `samples.tsv`)
  and the covered fraction of each MAG.

# magreport 0.9.1

* Reads `schema_version` 1.1 of the manifest (mag-pipeline 2.2.0) without a
  warning. It lists the alignments and trees of GTDB-Tk and `--mag_tree`; the
  alignment of `--mag_tree` is in `report/`.

# magreport 0.9.0

Goes with mag-pipeline 2.1.0: reads its manifest and `report/` folder, and
compares several runs, for a catalog of studies. Older runs are still read.

* `read_manifest()` reads `manifest.json`, which mag-pipeline 2.1.0 and later
  write in the results directory: pipeline version, run, databases, parameters
  and the list of tables of the run. `read_pipeline()` uses it when it is
  there, so it no longer guesses file names, and keeps it in the attribute
  `"manifest"`. Without a manifest (mag-pipeline 2.0.0 or earlier) the tables
  are still found by name. magreport reads `schema_version` 1.x.
* `read_run_info()` reads `run_info.txt` of older runs into the same form, and
  `describe_run()` turns either into tables for the methods of a paper:
  versions, dates, databases with their modification date and parameters.
* `read_gunc()` reads the GUNC chimera reports (`--gunc_db`) and `plot_gunc()`
  draws the clade separation score of every bin against its CheckM2
  contamination. `read_pipeline()` returns them in `gunc`.
* `mag_report()` has two new sections: "Chimeras (GUNC)", with the bins that
  CheckM2 rates high or medium but GUNC finds chimeric, and "Methods", with
  the pipeline, databases and parameters of the run.
* `mag_recovery()` computes, per sample and rank, the share of the SingleM (or
  CAT) profile in taxa with at least one MAG, and `plot_mag_recovery()` draws
  it. `mag_report()` shows it in "Community profile".
* Several runs at once, for a catalog of studies: `read_pipeline(c(study1 =
  dir1, study2 = dir2))` stacks every table with a `study` column, filling
  with `NA` the columns only some runs have. `plot_gunc()` and
  `mag_recovery()` join tables within each study, since bin and sample names
  may repeat between studies. `summarise_studies()` gives one row per study,
  and `mag_report()` takes several directories: it adds the table of studies,
  splits the quality plots by study and gives the methods of each run.
* `describe_run()` also returns `software`, the version of each tool as the
  tool reported it during the run (`manifest.json` of mag-pipeline 2.1.0), and
  the methods of the report list them.
* `read_pipeline()` reads the assembly statistics and depth tables of every
  assembly, not only the first one found: runs with `--assembly_mode group` or
  `per_sample` have one per assembly. `depth` gains a first column `assembly`.
  `read_pipeline(depth = FALSE)` skips the depth tables (several GB in large
  runs), as `mag_report()` now does. The summary of the report gives the
  total over the assemblies and the range of their N50.
* New example data: the GUNC reports of the 1161 bins of Marine Honour
  (`extdata/marine_honour/gunc`).
* New dependency: jsonlite.

# magreport 0.8.0

## The community without MAGs

mag-pipeline 2.0 profiles the whole community besides recovering MAGs: a gene
catalog of every contig with its abundance (TPM), taxonomy (CAT) and function
(eggNOG, CANT-HYD, HADEG) in each sample, and a SingleM profile of the reads.
magreport now reads and draws these tables.

* `read_taxonomy_profile()` reads `taxonomy_per_sample.tsv`, the CAT profile of
  the gene catalog, and adds the relative abundance of each taxon at each rank.
* `read_singlem()` reads the SingleM profiles (of each sample, of all samples,
  or the taxon-by-sample tables per rank) into the same columns, every rank
  computed from the coverage of the reads.
* `read_feature_profile()` reads the KEGG orthologue and hydrocarbon marker
  profiles (`ko_per_sample.tsv`, `canthyd_per_sample.tsv`,
  `hadeg_per_sample.tsv`); `read_profile_stats()` and `read_catalog_stats()`
  read the annotated share of each sample and the size of the catalog.
* `plot_community()` draws the composition of every sample at any rank, from
  CAT or SingleM. `plot_profile_comparison()` compares the two views taxon by
  taxon. `plot_annotation_fraction()` shows how much of each sample the
  annotations explain, and `plot_feature_heatmap()` the abundance of genes or
  markers, for example those of `hydrocarbon_kos()`.
* `plot_abundance_timeline()` also follows genes, markers and taxa over time,
  not only MAGs.
* `read_pipeline()` finds the new tables and `mag_report()` adds a
  "Community profile" section; it no longer needs MAGs, so a run with
  `--workflow contigs` gets a report too.
* New example data `example_contigs`: a small simulated run of the contig
  branch, in the format of mag-pipeline 2.0.

# magreport 0.7.0

* `plot_mag_tree(interactive = TRUE)` returns an interactive version of the
  tree (a ggiraph htmlwidget). Pointing at a MAG shows its name, taxonomy,
  MIMAG quality, CANT-HYD markers, highest abundance and response, and
  highlights it in every ring. Pointing at a coloured cell of a hydrocarbon ring
  highlights every MAG of that process. A search box above the tree highlights
  and lists the MAGs whose name, taxonomy, lineage or CANT-HYD markers contain
  the text typed (for example "Alcanivorax" or "AhyA"). ggiraph is suggested.

# magreport 0.6.0

* `plot_mag_tree()` draws the MAGs as a circular tree with iTOL-style rings:
  lineage, novelty against GTDB, MIMAG quality (with its thresholds), one ring
  per hydrocarbon degradation process, the response to a disturbance (log2 of
  the mean abundance between two conditions) and bars with the highest
  abundance of each MAG, on a square-root scale by default. Every ring after the
  lineage is optional. It needs ggtree (Bioconductor), ape and ggnewscale, all
  suggested.
* The Marine Honour example data now hold the whole catalogue (281 MAGs) and the
  tree of the 280 bacterial ones (`bac120.tree`).

# magreport 0.5.1

* `plot_abundance_timeline()` gains `condition_labels` and `condition_title`, to
  show readable names in the legend instead of the codes of the sample names
  (for example "H (high)" instead of "O").

# magreport 0.5.0

## New features

* `read_mimag_quality()` reads `mimag_quality.tsv` (mag-pipeline >= 1.8.0): MIMAG
  category, rRNA and tRNA genes, and the GTDB-Tk classification split into
  ranks. The result works with `count_quality()`, `plot_mag_quality()` and
  `plot_taxonomy()`.
* `read_hydrocarbon_genes()` reads `hydrocarbon_per_mag.tsv` (mag-pipeline >=
  1.9.0), the CANT-HYD and HADEG markers of each MAG, and
  `hydrocarbon_groups()` groups the CANT-HYD markers by process.
* `read_mag_abundance()` reads `mag_abundance.tsv` and adds the relative
  abundance of each MAG in each sample. `parse_sample_names()` turns sample
  names into design columns.
* `plot_abundance_timeline()` follows the abundance of groups of MAGs over time,
  per condition, with the mean and standard deviation of the replicates.
* `plot_hydrocarbon_genes()` draws the markers carried by each MAG.
* `read_pipeline()` also finds the MIMAG, hydrocarbon and abundance tables.
* New example data from the Marine Honour oil spill (PRJNA1263040), produced by
  mag-pipeline v1.9.1.

## Bug fixes

* `hydrocarbon_kos()` listed K10944 (`amoA`/`pmoA`, ammonia or methane
  monooxygenase) as an alkane monooxygenase, so `plot_pathway_presence()`
  counted nitrifiers and methanotrophs as alkane degraders. It is removed, as is
  K18089, which was listed as CYP153: KEGG has no specific orthologue for
  CYP153.
