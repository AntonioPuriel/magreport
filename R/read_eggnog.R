#' Read the eggNOG-mapper annotation of the genes of the MAGs
#'
#' Reads `07_function/*.emapper.annotations`, the annotation of every gene of
#' the MAGs written by eggNOG-mapper when mag-pipeline is run with
#' `--eggnog_db`. The pipeline summarises only the KEGG orthologues
#' (`ko_per_mag.tsv`, [read_ko_table()]); this file also has the COG
#' categories, EC numbers, KEGG modules and pathways, CAZy families and Pfam
#' domains, which [mag_functions()] counts per MAG.
#'
#' Genes are named `<bin>|<gene>` by the pipeline, so the bin of each gene is
#' the part before the first `|`.
#'
#' @param path Path of one or several `.emapper.annotations` files, gzipped
#'   or not. Several files are stacked.
#' @param bins Optional character vector: keep only the genes of these bins.
#'
#' @return A data frame with one row per annotated gene and the columns `bin`,
#'   `gene`, `cog_category`, `description`, `preferred_name`, `ec`,
#'   `kegg_ko`, `kegg_pathway`, `kegg_module`, `cazy` and `pfam`, as written
#'   by eggNOG-mapper (several values separated by commas; `-` or `NA` when
#'   there is none).
#' @export
#' @seealso [mag_functions()] to count each function per MAG.
#'
#' @examples
#' path <- system.file("extdata", "example_run", "example.emapper.annotations",
#'                     package = "magreport")
#' genes <- read_eggnog_annotations(path)
#' head(genes)
read_eggnog_annotations <- function(path, bins = NULL) {
  if (length(path) == 0) {
    stop("No annotation file given", call. = FALSE)
  }
  if (length(path) > 1) {
    out <- do.call(rbind, lapply(path, read_eggnog_annotations, bins = bins))
    rownames(out) <- NULL
    return(out)
  }
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }

  # The header is the first line starting with "#query", after the "##" lines
  head_lines <- readLines(path, n = 50, warn = FALSE)
  at <- which(startsWith(head_lines, "#query"))
  if (length(at) == 0) {
    stop("Unexpected format in ", basename(path),
         ": no #query header line (is it an eggNOG-mapper .emapper.annotations file?)",
         call. = FALSE)
  }
  header <- strsplit(sub("^#", "", head_lines[at[1]]), "\t", fixed = TRUE)[[1]]

  wanted <- c(query = "gene", COG_category = "cog_category", Description = "description",
              Preferred_name = "preferred_name", EC = "ec", KEGG_ko = "kegg_ko",
              KEGG_Pathway = "kegg_pathway", KEGG_Module = "kegg_module", CAZy = "cazy",
              PFAMs = "pfam")
  missing <- setdiff(c("query", "COG_category", "EC", "KEGG_ko", "CAZy", "PFAMs"), header)
  if (length(missing) > 0) {
    stop("Unexpected format in ", basename(path), ": missing column(s) ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  classes <- ifelse(header %in% names(wanted), "character", "NULL")

  x <- utils::read.table(
    path, sep = "\t", header = FALSE, skip = at[1], col.names = header,
    colClasses = classes, quote = "", comment.char = "", fill = TRUE,
    na.strings = c("", "NA"), check.names = FALSE, stringsAsFactors = FALSE
  )
  # The last lines of the file are "##" comments
  x <- x[!is.na(x$query) & !startsWith(x$query, "#"), , drop = FALSE]
  names(x) <- unname(wanted[names(x)])

  x$bin <- sub("\\|.*$", "", x$gene)
  if (!any(grepl("|", x$gene, fixed = TRUE)) && nrow(x) > 0) {
    warning("Genes of ", basename(path), " are not named <bin>|<gene>: bin is the gene name",
            call. = FALSE)
  }
  if (!is.null(bins)) {
    x <- x[x$bin %in% bins, , drop = FALSE]
  }
  columns <- c("bin", "gene", intersect(unname(wanted[-1]), names(x)))
  x <- x[columns]
  rownames(x) <- NULL
  x
}

#' Count the functions of each MAG
#'
#' Counts, for every MAG, the genes annotated with each COG category, EC
#' number, KEGG module and pathway, CAZy family and class, and Pfam domain,
#' from the eggNOG-mapper annotation read by [read_eggnog_annotations()].
#'
#' A gene with several values (COG category `KT`, Pfam `PG_binding_1,SLT_2`)
#' counts once for each of them, so the genes of a MAG do not add up to its
#' number of genes. KEGG pathways are kept as their `map` identifiers (eggNOG
#' writes each one twice, as `ko` and `map`). The CAZy class is the prefix of
#' the family: GH (glycoside hydrolases), GT (glycosyltransferases), PL
#' (polysaccharide lyases), CE (carbohydrate esterases), AA (auxiliary
#' activities) and CBM (carbohydrate-binding modules).
#'
#' @param annotations A data frame returned by [read_eggnog_annotations()].
#' @param types Which functions to count, any of `"cog_category"`, `"ec"`,
#'   `"kegg_module"`, `"kegg_pathway"`, `"cazy"`, `"cazy_class"` and
#'   `"pfam"`.
#'
#' @return A data frame with the columns `bin`, `type`, `id` and `n_genes`,
#'   one row per MAG and function found in it (`study` first when the
#'   annotation has one).
#' @export
#' @seealso [cog_categories()] for the names of the COG categories.
#'
#' @examples
#' path <- system.file("extdata", "example_run", "example.emapper.annotations",
#'                     package = "magreport")
#' functions <- mag_functions(read_eggnog_annotations(path))
#' table(functions$type)
#' functions[functions$type == "cog_category", ]
mag_functions <- function(annotations,
                          types = c("cog_category", "ec", "kegg_module", "kegg_pathway",
                                    "cazy", "cazy_class", "pfam")) {
  all_types <- c("cog_category", "ec", "kegg_module", "kegg_pathway", "cazy", "cazy_class", "pfam")
  bad <- setdiff(types, all_types)
  if (length(bad) > 0) {
    stop("Unknown type(s): ", paste(bad, collapse = ", "), "; use any of ",
         paste(all_types, collapse = ", "), call. = FALSE)
  }
  if (!is.data.frame(annotations) || !all(c("bin", "gene") %in% names(annotations))) {
    stop("annotations must be a data frame returned by read_eggnog_annotations()", call. = FALSE)
  }

  key <- if ("study" %in% names(annotations)) {
    paste(annotations$study, annotations$bin, sep = "\r")
  } else {
    annotations$bin
  }

  rows <- lapply(types, function(type) {
    column <- if (type == "cazy_class") "cazy" else type
    if (!column %in% names(annotations)) {
      return(NULL)
    }
    values <- as.character(annotations[[column]])
    split <- if (type == "cog_category") {
      strsplit(ifelse(is.na(values), "", values), "")
    } else {
      strsplit(ifelse(is.na(values), "", values), ",", fixed = TRUE)
    }
    gene <- rep(seq_along(split), lengths(split))
    id <- trimws(unlist(split, use.names = FALSE))
    if (type == "kegg_pathway") {
      keep <- startsWith(id, "map")
      gene <- gene[keep]
      id <- id[keep]
    }
    if (type == "cazy_class") {
      id <- sub("^(GH|GT|PL|CE|AA|CBM).*$", "\\1", id)
      id[!id %in% c("GH", "GT", "PL", "CE", "AA", "CBM")] <- NA
    }
    keep <- !is.na(id) & id != "" & id != "-"
    gene <- gene[keep]
    id <- id[keep]
    # A gene counts once for each value
    first <- !duplicated(paste(gene, id, sep = "\r"))
    gene <- gene[first]
    id <- id[first]
    if (length(id) == 0) {
      return(NULL)
    }
    counts <- table(key[gene], id)
    counts <- as.data.frame(counts, stringsAsFactors = FALSE)
    counts <- counts[counts$Freq > 0, , drop = FALSE]
    data.frame(key = counts$Var1, type = type, id = counts$id,
               n_genes = as.integer(counts$Freq), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(out)) {
    out <- data.frame(key = character(), type = character(), id = character(),
                      n_genes = integer(), stringsAsFactors = FALSE)
  }

  if ("study" %in% names(annotations)) {
    parts <- strsplit(out$key, "\r", fixed = TRUE)
    ids <- data.frame(study = vapply(parts, `[`, "", 1), bin = vapply(parts, `[`, "", 2),
                      stringsAsFactors = FALSE)
  } else {
    ids <- data.frame(bin = out$key, stringsAsFactors = FALSE)
  }
  out <- cbind(ids, out[c("type", "id", "n_genes")])
  out <- out[order(match(out$type, types), out$bin, -out$n_genes, out$id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' The COG functional categories
#'
#' The one-letter COG categories that eggNOG-mapper assigns to each gene, with
#' their name and the group they belong to (Galperin et al. 2021, Nucleic
#' Acids Research 49: D274-D281).
#'
#' @return A data frame with the columns `category`, `name` and `group`.
#' @export
#'
#' @examples
#' cog_categories()
cog_categories <- function() {
  info <- "Information storage and processing"
  cell <- "Cellular processes and signaling"
  meta <- "Metabolism"
  poor <- "Poorly characterized"
  x <- data.frame(
    category = c("J", "A", "K", "L", "B",
                 "D", "Y", "V", "T", "M", "N", "Z", "W", "U", "O", "X",
                 "C", "G", "E", "F", "H", "I", "P", "Q",
                 "R", "S"),
    name = c(
      "Translation, ribosomal structure and biogenesis",
      "RNA processing and modification",
      "Transcription",
      "Replication, recombination and repair",
      "Chromatin structure and dynamics",
      "Cell cycle control, cell division, chromosome partitioning",
      "Nuclear structure",
      "Defense mechanisms",
      "Signal transduction mechanisms",
      "Cell wall/membrane/envelope biogenesis",
      "Cell motility",
      "Cytoskeleton",
      "Extracellular structures",
      "Intracellular trafficking, secretion, and vesicular transport",
      "Posttranslational modification, protein turnover, chaperones",
      "Mobilome: prophages, transposons",
      "Energy production and conversion",
      "Carbohydrate transport and metabolism",
      "Amino acid transport and metabolism",
      "Nucleotide transport and metabolism",
      "Coenzyme transport and metabolism",
      "Lipid transport and metabolism",
      "Inorganic ion transport and metabolism",
      "Secondary metabolites biosynthesis, transport and catabolism",
      "General function prediction only",
      "Function unknown"
    ),
    group = c(rep(info, 5), rep(cell, 11), rep(meta, 8), rep(poor, 2)),
    stringsAsFactors = FALSE
  )
  x
}
