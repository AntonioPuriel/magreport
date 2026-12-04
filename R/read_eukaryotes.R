#' Read the profile of the eukaryotes of each sample
#'
#' Reads the tables of the eukaryotic contigs of each assembly: contigs found
#' by EukRep, genes predicted by MetaEuk against UniRef90 and the taxonomy of
#' each contig given by `metaeuk taxtocontig`. They are not written by
#' mag-pipeline but by a separate step run on its assemblies, in
#' `11_eukaryotes/`:
#'
#' * `euk_profile_<rank>.tsv` (domain, kingdom, phylum, class, order, family,
#'   genus): per sample and taxon, the eukaryotic contigs, their bases (length
#'   x depth) and their % of the bases of every contig of the sample.
#' * `euk_summary.tsv`: per sample, the % of the sample in the contigs of
#'   EukRep, in those classified as Eukaryota and in those classified as Fungi.
#'
#' The % of a sample is the share of its assembly weighted by depth (the sum of
#' length x depth of its contigs), not the % of its reads.
#'
#' @param path Path of one or several `euk_profile_<rank>.tsv` files for
#'   `read_euk_profile()`, of `euk_summary.tsv` for `read_euk_summary()`.
#'
#' @return `read_euk_profile()`: a data frame with the columns `rank`,
#'   `sample`, `taxon`, `lineage`, `n_contigs`, `bases` and `pct_of_sample`,
#'   the profiles of every rank stacked (rank taken from the file name).
#'   `read_euk_summary()`: one row per sample with the columns of the file.
#' @export
#'
#' @examples
#' dir <- system.file("extdata", "example_run", "11_eukaryotes", package = "magreport")
#' profile <- read_euk_profile(list.files(dir, "^euk_profile_", full.names = TRUE))
#' profile[profile$rank == "kingdom", ]
#' read_euk_summary(file.path(dir, "euk_summary.tsv"))
read_euk_profile <- function(path) {
  if (length(path) == 0) {
    stop("No profile file given", call. = FALSE)
  }
  tables <- lapply(path, function(p) {
    rank <- sub("^euk_profile_([A-Za-z]+)\\.tsv(\\.gz)?$", "\\1", basename(p))
    if (identical(rank, basename(p))) {
      stop("Unexpected file name ", basename(p), ": expected euk_profile_<rank>.tsv", call. = FALSE)
    }
    x <- read_pipeline_table(
      p, required = c("sample", "taxon", "n_contigs", "bases", "pct_of_sample"),
      quote = "", comment.char = ""
    )
    if (nrow(x) == 0) {
      return(NULL)
    }
    for (column in c("n_contigs", "bases", "pct_of_sample")) {
      x[[column]] <- as.numeric(x[[column]])
    }
    cbind(data.frame(rank = rep(rank, nrow(x)), stringsAsFactors = FALSE), x)
  })
  out <- do.call(rbind, Filter(Negate(is.null), tables))
  if (is.null(out)) {
    return(NULL)
  }
  ranks <- c("domain", "kingdom", "phylum", "class", "order", "family", "genus")
  out <- out[order(match(out$rank, ranks), out$sample, -out$pct_of_sample), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname read_euk_profile
#' @export
read_euk_summary <- function(path) {
  x <- read_pipeline_table(path, required = "sample", quote = "", comment.char = "")
  for (column in setdiff(names(x), "sample")) {
    x[[column]] <- as.numeric(x[[column]])
  }
  x
}
