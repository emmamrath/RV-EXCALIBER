#!/usr/bin/env Rscript
#=======================================================================================================================
# Title: make_go_bp_genesets.R
#
# Build Gene Ontology Biological Process (GO BP) gene sets for human genes (fork addition), in the same format as
# make_reactome_genesets.sh, for get_geneset_association_test_rvexcaliber.R:
#   1. GO_BP_<date>.pathways.tsv              master file, one line per GO BP term with at least one gene:
#        go_id <TAB> go_name <TAB> n_genes <TAB> genes (sorted, "|"-separated)
#   2. GO_BP_<date>.rvexcaliber_genesets.tsv  the same, only terms with min_genes <= n_genes <= max_genes
#
# Sources (downloaded unless local files are given):
#   annotations  https://current.geneontology.org/annotations/gaf/HUMAN-uniprot.gaf.gz   (GAF: gene -> GO term)
#   ontology     https://purl.obolibrary.org/obo/go/go-basic.obo                         (GO terms and hierarchy)
#
# How the gene sets are made:
#   - Annotations are kept if aspect = P (biological process), the qualifier does not contain NOT, and the evidence
#     code is not in --exclude_evidence (default ND, "no biological data available").
#   - Each gene is added to the term it is annotated to AND to every ancestor of that term through is_a and part_of
#     links (the GO "true path rule"). Without this, broad terms such as "DNA repair" would hold only the genes
#     annotated directly to them, not those annotated to their more specific child terms.
#   - Obsolete terms are ignored. Gene symbols are the GAF column 3 (DB object symbol).
#
# Usage (run on a login node, which has internet access):
#   Rscript make_go_bp_genesets.R --outdir=DIR [--min_genes=10] [--max_genes=500] [--exclude_evidence=ND]
#     [--gaf=FILE] [--obo=FILE]
#
#   --outdir            output directory (created if needed); downloaded files are kept there
#   --min_genes         smallest term size in the RV-EXCALIBER file (default 10)
#   --max_genes         largest term size in the RV-EXCALIBER file (default 500)
#   --exclude_evidence  comma-separated evidence codes to drop (default ND). e.g. ND,IEA to also drop electronic
#                       annotations
#   --gaf, --obo        local copies to use instead of downloading
#
# Example:
#   Rscript make_go_bp_genesets.R --outdir=/srv/scratch/z3531501/references_and_databases/gene_ontology
#=======================================================================================================================

suppressMessages(library(data.table))


# ---- Arguments -------------------------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[1])
}

outdir    <- get_arg("outdir")
min_genes <- as.integer(get_arg("min_genes", "10"))
max_genes <- as.integer(get_arg("max_genes", "500"))
exclude_evidence <- trimws(strsplit(get_arg("exclude_evidence", "ND"), ",", fixed = TRUE)[[1]])
gaf_file  <- get_arg("gaf", NULL)
obo_file  <- get_arg("obo", NULL)

if (is.null(outdir)) {
  stop("Usage: Rscript make_go_bp_genesets.R --outdir=DIR [--min_genes=10] [--max_genes=500] ",
       "[--exclude_evidence=ND] [--gaf=FILE] [--obo=FILE]")
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gaf_url <- "https://current.geneontology.org/annotations/gaf/HUMAN-uniprot.gaf.gz"
obo_url <- "https://purl.obolibrary.org/obo/go/go-basic.obo"

if (is.null(gaf_file)) {
  gaf_file <- file.path(outdir, "HUMAN-uniprot.gaf.gz")
  message("Downloading ", gaf_url)
  utils::download.file(gaf_url, gaf_file, mode = "wb", quiet = TRUE)
}
if (is.null(obo_file)) {
  obo_file <- file.path(outdir, "go-basic.obo")
  message("Downloading ", obo_url)
  utils::download.file(obo_url, obo_file, mode = "wb", quiet = TRUE)
}
for (f in c(gaf_file, obo_file)) if (!file.exists(f) || file.size(f) == 0) stop("Missing or empty: ", f)


# ---- Ontology: BP terms, names, obsolete flags, is_a / part_of parents ----------------------------------------------
read_obo <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- sub("\r$", "", lines)
  # Each stanza starts at a [Term] / [Typedef] line; keep [Term] stanzas only
  stanza_start <- grepl("^\\[", lines)
  stanza_id    <- cumsum(stanza_start)                 # 0 for the file header, then 1, 2, ...
  stanza_type  <- lines[stanza_start]                  # "[Term]" or "[Typedef]" for stanza 1, 2, ...
  is_term      <- stanza_id > 0 & stanza_type[pmax(stanza_id, 1L)] == "[Term]"
  dt <- data.table::data.table(stanza = stanza_id, line = lines)[is_term & !stanza_start]

  get_tag <- function(tag) {
    x <- dt[startsWith(line, paste0(tag, ": "))]
    x[, value := sub(paste0("^", tag, ": "), "", line)]
    x[, .(stanza, value)]
  }
  ids  <- get_tag("id")
  nms  <- get_tag("name")
  nss  <- get_tag("namespace")
  obs  <- get_tag("is_obsolete")
  isa  <- get_tag("is_a")
  rel  <- get_tag("relationship")

  terms <- merge(ids[, .(stanza, go_id = value)], nms[, .(stanza, go_name = value)], by = "stanza", all.x = TRUE)
  terms <- merge(terms, nss[, .(stanza, namespace = value)], by = "stanza", all.x = TRUE)
  terms[, obsolete := stanza %in% obs[value == "true", stanza]]

  # is_a: GO:0000001 ! name      relationship: part_of GO:0000002 ! name
  parents_isa <- isa[, .(stanza, parent = sub("^(GO:[0-9]+).*$", "\\1", value))]
  parents_po  <- rel[startsWith(value, "part_of "), .(stanza, parent = sub("^part_of (GO:[0-9]+).*$", "\\1", value))]
  edges <- merge(data.table::rbindlist(list(parents_isa, parents_po)), ids[, .(stanza, go_id = value)], by = "stanza")
  list(terms = terms[, .(go_id, go_name, namespace, obsolete)], edges = unique(edges[, .(go_id, parent)]))
}

obo <- read_obo(obo_file)
bp_terms <- obo$terms[namespace == "biological_process" & obsolete == FALSE]
bp_ids <- bp_terms$go_id
edges <- obo$edges[go_id %in% bp_ids & parent %in% bp_ids]
message("GO BP terms (not obsolete): ", length(bp_ids), "  is_a/part_of links: ", nrow(edges))


# ---- Ancestors of every BP term (including itself) -------------------------------------------------------------------
# Repeatedly add parents of the ancestors found so far until nothing new is added.
anc <- data.table::data.table(go_id = bp_ids, ancestor = bp_ids)
frontier <- anc
data.table::setkey(edges, go_id)
round_no <- 0L
continue <- TRUE
while (continue) {
  round_no <- round_no + 1L
  step <- edges[frontier[, .(go_id = ancestor, term = go_id)], on = "go_id", nomatch = NULL, allow.cartesian = TRUE]
  step <- unique(step[, .(go_id = term, ancestor = parent)])
  new  <- step[!anc, on = c("go_id", "ancestor")]
  anc  <- data.table::rbindlist(list(anc, new))
  frontier <- new
  continue <- nrow(new) > 0 && round_no < 100L
}
message("ancestor links (including self): ", nrow(anc), " after ", round_no, " rounds")


# ---- Annotations -----------------------------------------------------------------------------------------------------
gaf_con <- gzfile(gaf_file, "r")
gaf_lines <- readLines(gaf_con, warn = FALSE)
close(gaf_con)
gaf_lines <- gaf_lines[!startsWith(gaf_lines, "!")]
gaf <- data.table::as.data.table(data.table::tstrsplit(gaf_lines, "\t", fixed = TRUE, keep = c(3L, 4L, 5L, 7L, 9L)))
data.table::setnames(gaf, c("gene", "qualifier", "go_id", "evidence", "aspect"))
n_all <- nrow(gaf)
gaf <- gaf[aspect == "P" & !grepl("NOT", qualifier, fixed = TRUE) & !evidence %in% exclude_evidence & nzchar(gene)]
gaf <- unique(gaf[go_id %in% bp_ids, .(gene, go_id)])
message("GAF annotation lines: ", n_all, "  BP gene-term annotations kept: ", nrow(gaf),
        "  genes: ", data.table::uniqueN(gaf$gene))


# ---- Propagate genes to ancestor terms, build gene sets -------------------------------------------------------------
gene_term <- unique(anc[gaf, on = "go_id", nomatch = NULL, allow.cartesian = TRUE][, .(go_id = ancestor, gene)])
sets <- gene_term[order(go_id, gene), .(n_genes = .N, genes = paste(gene, collapse = "|")), by = go_id]
sets <- merge(bp_terms[, .(go_id, go_name)], sets, by = "go_id")
data.table::setorder(sets, go_name)


# ---- Write -----------------------------------------------------------------------------------------------------------
prefix <- file.path(outdir, paste0("GO_BP_", format(Sys.Date(), "%Y%m%d")))
master_file <- paste0(prefix, ".pathways.tsv")
rvx_file    <- paste0(prefix, ".rvexcaliber_genesets.tsv")

data.table::fwrite(sets, master_file, sep = "\t", quote = FALSE)
data.table::fwrite(sets[n_genes >= min_genes & n_genes <= max_genes], rvx_file, sep = "\t", quote = FALSE)

rvx <- sets[n_genes >= min_genes & n_genes <= max_genes]
message("GO BP terms with genes (master file):  ", nrow(sets), "  (", master_file, ")")
message("GO BP terms in RV-EXCALIBER file:      ", nrow(rvx), " with ", min_genes, "-", max_genes, " genes, covering ",
        data.table::uniqueN(unlist(strsplit(rvx$genes, "|", fixed = TRUE))), " distinct genes  (", rvx_file, ")")
message("excluded evidence codes: ", paste(exclude_evidence, collapse = ","))
check <- sets[go_id %in% c("GO:0006281", "GO:0000724")]
if (nrow(check) > 0) {
  message("check: ", paste0(check$go_id, " ", check$go_name, " n_genes=", check$n_genes,
                            " BRCA1=", grepl("(^|\\|)BRCA1(\\||$)", check$genes), collapse = "; "))
}

# FIN

