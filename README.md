# magreport

<!-- badges: start -->
[![R-CMD-check](https://github.com/AntonioPuriel/magreport/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/AntonioPuriel/magreport/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

R package to explore and report MAG recovery results from
[mag-pipeline](https://github.com/AntonioPuriel/mag-pipeline).

The pipeline writes plain tables; `magreport` reads them into tidy data frames
with the right types, so you can go straight to analysis and figures.



## Installation

```r
# install.packages("remotes")
remotes::install_github("AntonioPuriel/magreport")
```

## Usage

```r
library(magreport)

results <- "path/to/mag-pipeline/results"

mags    <- read_mag_quality(file.path(results, "05_quality/mag_quality.tsv"))
bins    <- read_bin_summary(file.path(results, "04_binning/bin_summary.tsv"))
mapping <- read_mapping_summary(file.path(results, "03_mapping/mapping_summary.tsv"))
depth   <- read_depth(file.path(results, "03_mapping/coassembly.depth.txt"))

count_quality(mags, by = "binner")

# Everything at once, plus an HTML report
run <- read_pipeline(results)
mag_report(results, "mag_report.html")

# Every table, ready for other tools: TSV, Excel and phyloseq
export_tables(run, "magreport_tables")

plot_mag_quality(mags, facet_by = "binner")
plot_mapping_rates(mapping)
plot_taxonomy(mags, rank = "phylum", fill_by = "quality")
```

The plotting functions need ggplot2, which is a suggested dependency:
`install.packages("ggplot2")`.

Every function ships an example that runs on the output included in the package,
so you can try it without your own data:

```r
path <- system.file("extdata", "example_run", "mag_quality.tsv", package = "magreport")
head(read_mag_quality(path))
```

## Compatibility with mag-pipeline

Which version of magreport reads the output of each version of [mag-pipeline](https://github.com/AntonioPuriel/mag-pipeline):

| mag-pipeline | New output read by magreport | magreport |
|---|---|---|
| < 1.4.0 | `mag_quality.tsv`, `bin_summary.tsv`, `mapping_summary.tsv`, depth and assembly tables | any |
| 1.4.0 | `ko_per_mag.tsv`, `annotation_stats.tsv` (eggNOG) | any |
| 1.4.0 | `mag_abundance.tsv` | ≥ 0.5.0 |
| 1.7.0 | GUNC reports (`--gunc_db`) | ≥ 0.9.0 |
| 1.8.0 | `mimag_quality.tsv` (`--mimag`) | ≥ 0.5.0 |
| 1.9.0 | `hydrocarbon_per_mag.tsv` (CANT-HYD, HADEG) | ≥ 0.5.0 |
| 2.0.0 | `bac120.tree` (`--mag_tree`) | ≥ 0.6.0 |
| 2.0.0 | gene catalog profiles (`--workflow contigs` or `both`) and SingleM | ≥ 0.8.0 |
| 2.1.0 | `manifest.json` (`schema_version` 1.0) and the `report/` folder | ≥ 0.9.0 |
| 2.2.0 | alignments and trees of GTDB-Tk and `--mag_tree` listed in the manifest (`schema_version` 1.1); the alignment of `--mag_tree` in `report/` | ≥ 0.9.1 |

- A newer magreport always reads older runs: without `manifest.json` it finds
  the tables by name, and it reads `run_info.txt` for the methods.
- An older magreport ignores the tables it does not know. Before 0.9.0 it does
  not read `manifest.json` nor the gzipped tables of `report/`: point it to the
  whole results directory instead.
- The manifest has its own version: magreport reads the `schema_version` it
  knows and newer minor versions (with a warning), and refuses a newer major
  version, which renames or removes tables. See
  [docs/manifest.md](https://github.com/AntonioPuriel/mag-pipeline/blob/main/docs/manifest.md).

## Functions

| Function | Reads |
|----------|-------|
| `read_mag_quality()` | `05_quality/mag_quality.tsv` (quality and taxonomy per MAG) |
| `read_bin_summary()` | `04_binning/bin_summary.tsv` (size, N50 and GC per bin) |
| `read_mapping_summary()` | `03_mapping/mapping_summary.tsv` (alignment rate per sample) |
| `read_depth()` | `03_mapping/*.depth.txt` (contig coverage per sample) |
| `read_ko_table()` | `07_function/ko_per_mag.tsv` (KEGG orthologues per MAG) |
| `read_annotation_stats()` | `07_function/annotation_stats.tsv` (annotated fraction per MAG) |
| `read_eggnog_annotations()` | `07_function/*.emapper.annotations` (eggNOG annotation of every gene of the MAGs; `mag_functions()` counts COG, EC, KEGG modules and pathways, CAZy and Pfam per MAG) |
| `read_euk_profile()` | `11_eukaryotes/euk_profile_<rank>.tsv` (eukaryotic contigs of each sample: EukRep, MetaEuk; separate step) |
| `read_mimag_quality()` | `05_quality/mimag_quality.tsv` (MIMAG category, rRNA and tRNA genes, taxonomy) |
| `read_hydrocarbon_genes()` | `07_function/hydrocarbon_per_mag.tsv` (CANT-HYD and HADEG markers per MAG) |
| `read_mag_abundance()` | `04_binning/mag_abundance.tsv` (depth and relative abundance per MAG and sample) |
| `read_dastool_summary()` | `04_binning/dastool/*_DASTool_summary.tsv` (refined bins and their score) |
| `read_unmapped_reads()` | `unmapped_reads.tsv` (reads of each sample outside the MAGs, CoverM) |
| `summarise_clusters()` | Summarises the dereplication clusters |
| `mag_profile()` | Taxonomic profile of the MAGs, for `plot_community()` |
| `plot_mag_heatmap()`, `plot_reads_in_mags()` | Draw the most abundant MAGs and the reads they hold |
| `parse_sample_names()` | Splits sample names such as `T3-BB-O-2` into design columns |
| `count_quality()` | Counts MAGs per MIMAG quality category |
| `read_pipeline()` | Finds and reads every table of a run in one call |
| `mag_report()` | Renders a full HTML report of a run |
| `export_tables()` | Writes every table of a run for other tools: summaries, sample matrices, long tables, methods, Excel and phyloseq |

## Plots

All figures below come from the example output shipped with the package, and are
regenerated with `data-raw/make_readme_figures.R`.

### `plot_mag_quality()`

Completeness against contamination, with the MIMAG thresholds and the
high-quality corner shaded. Point size is the size of the MAG.

![MAG quality](man/figures/README-mag-quality.png)

### `plot_mapping_rates()`

Share of reads of each sample that map back to the assembly. Samples below the
threshold are highlighted, since their coverage is less trustworthy.

![Mapping rates](man/figures/README-mapping-rates.png)

### `plot_taxonomy()`

MAGs per taxon at any rank. Unclassified MAGs are kept as their own group
instead of being dropped.

![Taxonomy](man/figures/README-taxonomy.png)

## Marker genes

`plot_pathway_presence()` crosses the KEGG orthologues of each MAG with a set of
marker genes and answers the question that follows MAG recovery in a polluted
site: which genomes can do what. The package ships `hydrocarbon_kos()`, a curated
set covering aerobic alkane, aromatic and PAH degradation, anaerobic degradation
through fumarate addition and the benzoyl-CoA route, oxidative stress, and sulfur
and nitrogen cycling as environmental context. Any data frame with `pathway` and
`ko` columns can be used instead.

### `plot_pathway_presence()`

![Marker genes](man/figures/README-pathways.png)

## Real data: Marine Honour oil spill

The package ships real output of
[mag-pipeline](https://github.com/AntonioPuriel/mag-pipeline) v1.9.1 on the
public study of the 2024 Marine Honour oil spill in Singapore
([PRJNA1263040](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1263040)):
48 intertidal sediment samples from 8 sampling times (2 to 185 days after the oil
arrived), a low-impact (C) and a high-impact (O) site, 3 replicates each. The
eight co-assemblies gave 1,161 refined bins. After removing 157 chimeric bins
(GUNC) and 184 of low quality, galah grouped the remaining 820 into
**281 species-level MAGs**: 6 of high and 275 of medium MIMAG quality, 280
bacterial and 1 archaeal. 244 of them have no species representative in GTDB.

`inst/extdata/marine_honour` holds the 281 MAGs (MIMAG table, hydrocarbon
markers, abundance in the 48 samples) and the tree of the 280 bacterial ones.

### `plot_mag_tree()`

The catalogue as a circular tree with iTOL-style rings: lineage, novelty against
GTDB, MIMAG quality, hydrocarbon degradation markers, response to the spill and
the highest abundance of each MAG. Every ring after the lineage is optional.

```r
dir <- system.file("extdata", "marine_honour", package = "magreport")
mags      <- read_mimag_quality(file.path(dir, "mimag_quality.tsv"))
genes     <- read_hydrocarbon_genes(file.path(dir, "hydrocarbon_per_mag.tsv"))
abundance <- read_mag_abundance(file.path(dir, "mag_abundance.tsv.gz"))
samples   <- parse_sample_names(abundance$sample,
                                into = c("time", "site", "condition", "replicate"))

plot_mag_tree(file.path(dir, "bac120.tree"), mags,
              genes = genes, abundance = abundance,
              samples = samples, condition = "condition",
              contrast = c(O = "H", C = "L"))
```

![MAG tree, Marine Honour](man/figures/README-marine-honour-tree.png)

With `interactive = TRUE` it returns an interactive figure to explore in a web
browser: pointing at a MAG shows its name, taxonomy, MIMAG quality, CANT-HYD
markers and abundance, and highlights it in every ring; pointing at a coloured
cell of a hydrocarbon ring highlights all the MAGs of that process, and a search
box finds MAGs by name, taxon or marker (for example "Alcanivorax" or "AhyA"). Save it as
a single HTML file with `htmlwidgets::saveWidget(widget, "mag_tree.html")`.
This needs ggiraph. You can try it on the
[Marine Honour article](https://antoniopuriel.github.io/magreport/articles/marine-honour-tree.html)
of the package website.

It needs ggtree from Bioconductor:
`BiocManager::install("ggtree")`, plus `ape` and `ggnewscale`.

### `plot_abundance_timeline()`

Follows groups of MAGs over time. Here, the MAGs grouped by the hydrocarbon
degradation markers that CANT-HYD found in them (`hydrocarbon_groups()`):

```r
dir <- system.file("extdata", "marine_honour", package = "magreport")
abundance <- read_mag_abundance(file.path(dir, "mag_abundance.tsv.gz"))
genes     <- read_hydrocarbon_genes(file.path(dir, "hydrocarbon_per_mag.tsv"))

samples <- parse_sample_names(abundance$sample,
                              into = c("time", "site", "condition", "replicate"))
samples$day <- c(T0 = 2, T1 = 17, T2 = 33, T3 = 48,
                 T4 = 63, T5 = 93, T6 = 124, T7 = 185)[samples$time]

plot_abundance_timeline(abundance, samples,
                        groups = hydrocarbon_groups(genes),
                        time = "day", condition = "condition",
                        time_label = "Days after oil arrival",
                        condition_labels = c(C = "L (low)", O = "H (high)"),
                        condition_title = "Oil impact")
```

![Hydrocarbon degraders over time, Marine Honour](man/figures/README-marine-honour-timeline.png)

### `plot_hydrocarbon_genes()`

Which markers each MAG carries, labelled with its GTDB taxonomy. MAGs without a
genus name take the closest named rank, marked with its initial.

![CANT-HYD markers per MAG, Marine Honour](man/figures/README-marine-honour-genes.png)

## Report

`mag_report()` takes a results directory and writes a self-contained HTML report
with the mapping, assembly, binning, MAG quality, taxonomy, dereplication, MAG
abundance, tree, function and community sections. Sections
without data are skipped with a note, so a run without GTDB-Tk or CheckM2 still
produces a valid report.

With `tables = TRUE` it also writes `magreport_tables/` next to the report
(`export_tables()`), so the same results can be analysed with other tools:

- `samples.tsv`, `assemblies.tsv`, `bins.tsv` and `mags.tsv`, one row per item;
- `matrices/`, one row per MAG, taxon, KO or marker and one column per sample,
  each abundance twice: as measured (depth, TPM, SingleM coverage) and as a
  percentage of the sample;
- the functions of each MAG from its eggNOG annotation (COG categories, EC,
  KEGG modules and pathways, CAZy and Pfam; function x MAG) and, when the run
  has `11_eukaryotes/`, the eukaryotes of each sample;
- `long/`, the same data in tidy form, and `methods/`, the versions, databases
  and parameters of the run;
- `magreport_tables.xlsx` (with writexl) and `phyloseq/*.rds` (with phyloseq);
- `README.txt`, which describes every file and its units.

## Documentation

Full function reference: <https://antoniopuriel.github.io/magreport/>

## License

MIT
