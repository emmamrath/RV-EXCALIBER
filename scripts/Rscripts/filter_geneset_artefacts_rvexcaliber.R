#!/usr/bin/env Rscript
#=======================================================================================================================
# Title: filter_geneset_artefacts_rvexcaliber.R
#
# Remove gene sets containing artefact-prone genes from gene-set burden results, and recalculate the multiple-testing
# corrections over the gene sets that remain (fork addition).
#
# Run after get_geneset_association_test_rvexcaliber.R. Gene sets are removed whole if any of their genes matches the
# artefact list: highly polymorphic or multi-copy gene families (HLA, KIR, histone clusters, USP17L, ...) produce
# false rare variants, and such genes can make a whole pathway look enriched (e.g. HLA-DRB1/HLA-DQB1 in MHC class II
# pathways, USP17L in deubiquitination pathways).
#
# Usage:
#   Rscript filter_geneset_artefacts_rvexcaliber.R --assoc=FILE [--genes=FILE] [--artefact_genes=FILE[,FILE...]]
#     [--match_status=contributing|all] [--out=FILE]
#
#   --assoc           GeneSetAssociations output of get_geneset_association_test_rvexcaliber.R (also works on the
#                     .with_descriptions version made by add_geneset_descriptions_rvexcaliber.R)
#   --genes           matching GeneSetGenes output (one row per gene set x gene). Default: the --assoc name with
#                     "GeneSetAssociations_" replaced by "GeneSetGenes_" (and any ".with_descriptions" removed)
#   --artefact_genes  one or more comma-separated files listing artefact-prone genes. Default: artefact_prone_genes.txt
#                     in the same directory as this script. Your run's suspicious_genes.txt can be added, e.g.
#                     --artefact_genes=/path/scripts/Rscripts/artefact_prone_genes.txt,$outdir/suspicious_genes.txt
#                     File format: one entry per line, optionally followed by a tab and a reason; # starts a comment.
#                     Each entry is a regular expression matched against the WHOLE gene symbol, so a plain gene name
#                     matches only that gene (PABPC3) and a pattern matches a family (HLA-.* , USP17L.*).
#   --match_status    which genes in a set are checked against the list:
#                       contributing (default)  genes that were in the test: status "tested" or "untested_added"
#                       all                     also genes that were absent from the data or excluded, which did
#                                               not contribute alleles to the result
#   --min_artefact_alleles  an artefact gene only removes a set if it has at least this many observed alleles in
#                           the cohort (default 1). 0 removes sets for any artefact gene, as before.
#   --out             default: the --assoc name with ".txt" replaced by ".without_artefact_genes.txt"
#
# Outputs:
#   <out>                                     the gene sets that remain, with the BH and Bonferroni corrections
#                                             recalculated over them:
#                                               p_rvexcaliber_BH, p_poisson_BH                 (replaced)
#                                               p_rvexcaliber_bonferroni, p_poisson_bonferroni (added)
#   <out without .txt>.removed_gene_sets.txt  the gene sets removed, with the artefact genes that caused it
#=======================================================================================================================

suppressMessages(library(data.table))


# ---- Arguments -------------------------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[1])
}

assoc_file <- get_arg("assoc")
if (is.null(assoc_file)) {
  stop("Usage: Rscript filter_geneset_artefacts_rvexcaliber.R --assoc=FILE [--genes=FILE] ",
       "[--artefact_genes=FILE[,FILE...]] [--match_status=contributing|all] [--out=FILE]")
}

default_genes_file <- sub("\\.with_descriptions(\\.txt)$", "\\1", sub("GeneSetAssociations_", "GeneSetGenes_", assoc_file))
genes_file <- get_arg("genes", default_genes_file)

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
default_artefact_file <- if (is.na(script_path)) "artefact_prone_genes.txt" else
  file.path(dirname(normalizePath(script_path, mustWork = FALSE)), "artefact_prone_genes.txt")
artefact_files <- strsplit(get_arg("artefact_genes", default_artefact_file), ",", fixed = TRUE)[[1]]

match_status <- tolower(get_arg("match_status", "contributing"))
if (!match_status %in% c("contributing", "all")) stop("--match_status must be contributing or all")

out_file <- get_arg("out", sub("\\.txt$", ".without_artefact_genes.txt", assoc_file))
if (identical(out_file, assoc_file)) out_file <- paste0(assoc_file, ".without_artefact_genes.txt")
removed_file <- sub("\\.txt$", ".removed_gene_sets.txt", out_file)

min_artefact_alleles <- as.numeric(get_arg("min_artefact_alleles", "1"))

for (f in c(assoc_file, genes_file, artefact_files)) if (!file.exists(f)) stop("File not found: ", f)


# ---- Read ------------------------------------------------------------------------------------------------------------
assoc <- data.table::fread(assoc_file, sep = "\t", na.strings = c("NA", ""))
genes <- data.table::fread(genes_file, sep = "\t", na.strings = c("NA", ""))
for (col in c("set_name")) if (!col %in% names(assoc)) stop("No ", col, " column in ", assoc_file)
for (col in c("set_name", "gene", "status")) if (!col %in% names(genes)) stop("No ", col, " column in ", genes_file)

# Artefact list: entry <TAB> reason, # comments and blank lines ignored
read_artefact_file <- function(path) {
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  lines <- sub("#.*$", "", lines)
  lines <- lines[nzchar(trimws(lines))]
  parts <- strsplit(lines, "\t", fixed = TRUE)
  data.table::data.table(
    pattern = trimws(vapply(parts, `[`, "", 1)),
    reason  = vapply(parts, function(p) if (length(p) >= 2 && nzchar(trimws(p[2]))) trimws(p[2]) else basename(path), ""),
    source  = basename(path)
  )
}
artefacts <- unique(data.table::rbindlist(lapply(artefact_files, read_artefact_file)), by = "pattern")
if (nrow(artefacts) == 0) stop("No entries in artefact gene file(s): ", paste(artefact_files, collapse = ", "))


# ---- Find artefact genes in each gene set ---------------------------------------------------------------------------
check_status <- if (match_status == "contributing") c("tested", "untested_added") else unique(genes$status)
# Only artefact genes with observed alleles can drive a set's excess; genes with 0 observed only add expected counts
checked <- genes[status %in% check_status &
                   (is.na(observed_alleles) | observed_alleles >= min_artefact_alleles), .(set_name, gene)]

# Each pattern must match the whole gene symbol
gene_symbols <- unique(checked$gene)
match_reason <- rep(NA_character_, length(gene_symbols))
for (k in seq_len(nrow(artefacts))) {
  hit <- is.na(match_reason) & grepl(paste0("^(", artefacts$pattern[k], ")$"), gene_symbols, perl = TRUE)
  match_reason[hit] <- paste0(artefacts$pattern[k], " (", artefacts$reason[k], ")")
}
artefact_gene_table <- data.table::data.table(gene = gene_symbols, artefact_match = match_reason)[!is.na(artefact_match)]

set_hits <- merge(checked, artefact_gene_table, by = "gene")
removed_sets <- set_hits[, .(n_artefact_genes = .N,
                             artefact_genes   = paste(sort(gene), collapse = ","),
                             artefact_matches = paste(unique(artefact_match), collapse = "; ")),
                         by = set_name]


# ---- Filter and recalculate corrections ------------------------------------------------------------------------------
kept    <- assoc[!set_name %in% removed_sets$set_name]
removed <- merge(assoc, removed_sets, by = "set_name", sort = FALSE)

adjust_cols <- function(dt, p_col) {
  if (p_col %in% names(dt)) {
    data.table::set(dt, j = paste0(p_col, "_BH"),         value = stats::p.adjust(dt[[p_col]], method = "BH"))
    data.table::set(dt, j = paste0(p_col, "_bonferroni"), value = stats::p.adjust(dt[[p_col]], method = "bonferroni"))
  }
  dt
}
kept <- adjust_cols(kept, "p_rvexcaliber")
kept <- adjust_cols(kept, "p_poisson")

# Put the corrected p-values next to the raw ones; keep the gene-list columns last
front <- intersect(c("set_description", "set_name"), names(kept))
p_block <- intersect(c("p_rvexcaliber", "p_poisson", "p_rvexcaliber_BH", "p_poisson_BH",
                       "p_rvexcaliber_bonferroni", "p_poisson_bonferroni"), names(kept))
tail_cols <- intersect(c("genes_untested_excluded", "genes_absent"), names(kept))
middle <- setdiff(names(kept), c(front, p_block, tail_cols))
data.table::setcolorder(kept, c(front, middle, p_block, tail_cols))
if ("p_rvexcaliber" %in% names(kept)) data.table::setorder(kept, p_rvexcaliber, na.last = TRUE)


# ---- Write -----------------------------------------------------------------------------------------------------------
data.table::fwrite(kept, out_file, sep = "\t", quote = FALSE, na = "NA")
data.table::fwrite(removed, removed_file, sep = "\t", quote = FALSE, na = "NA")

n_tested_kept <- if ("p_rvexcaliber" %in% names(kept)) sum(!is.na(kept$p_rvexcaliber)) else nrow(kept)
message("artefact gene list(s): ", paste(artefact_files, collapse = ", "), "  (", nrow(artefacts), " entries)")
message("genes checked: ", if (match_status == "contributing") "contributing (tested, untested_added)" else "all")
message("gene sets in: ", nrow(assoc), "  removed: ", nrow(removed), "  kept: ", nrow(kept),
        "  (", n_tested_kept, " with a p-value, used for BH and Bonferroni)")
message("artefact genes found in the data: ", nrow(artefact_gene_table))
message("written: ", out_file)
message("written: ", removed_file)

# FIN

