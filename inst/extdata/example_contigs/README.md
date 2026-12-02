# Example output of the contig branch

A small **simulated** run of the contig branch of mag-pipeline 2.0.0
(`--workflow contigs` or `both`, with `--cat_db`, `--canthyd_db`,
`--eggnog_db` and `--singlem_db`), made by `data-raw/example_contigs.R`. The
file names, layout and columns are those written by the pipeline; the numbers
are simulated and mean nothing biologically.

12 samples named `<time>-<site>-<condition>-<replicate>`: times T0, T1 and T2,
site BB, a low-impact (C) and a high-impact (O) condition, 2 replicates.
Hydrocarbon degraders (Alcanivorax, Marinobacter) bloom at T1 in O.

- `profiles/taxonomy_per_sample.tsv.gz`: TPM of the catalog genes of each taxon
  (CAT) in each sample, domain to species.
- `profiles/ko_per_sample.tsv.gz`, `profiles/canthyd_per_sample.tsv.gz`: TPM of
  KEGG orthologues and CANT-HYD markers.
- `profiles/profile_stats.tsv`: share of the TPM of each sample annotated by
  each source.
- `catalog/gene_catalog.stats.tsv`: size of the gene catalog.
- `singlem/<sample>.singlem.tsv`: SingleM profile of the reads of each sample.
- `singlem_otus.tsv`: SingleM OTU table (format of `singlem pipe --otu-table`)
  with **real** reads, unlike the rest of this folder: the 30 OTUs with most
  reads of 3 marker genes in 4 samples of PRJNA1340876 (sand microcosms, George
  et al. 2026, doi:10.1016/j.ese.2026.100750). Day 0 clean (T0-C1) and oiled
  (T0-O1), and day 90 unsaturated clean (T3-C-D-1) and oiled (T3-O-D-1). Made
  by `data-raw/example_singlem_otus.py`. Only the top OTUs are kept, so its
  diversity is far below that of the full samples.
