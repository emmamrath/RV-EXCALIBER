#!/usr/bin/env Rscript
#=======================================================================================================================
# check_multi_gene_labels.R
#
# For a list of genes (e.g. the top gene results), finds qualifying variants whose gene label contains more than one
# gene symbol, such as "GENE;GENE" or "GENE1;GENE2", where one of the symbols is a listed gene. Checks both the cases'
# qualifying-variant list and the gnomAD qualifying-variant list.
#
# Why this matters: the burden step builds each gene's scoring file by EXACT match on the gene label
# (awk '$(NF-2)=="GENE"'). A qualifying variant labelled "GENE;GENE" or "GENE1;GENE2" is therefore not counted in
# GENE, on either the case side (observed) or the gnomAD side (expected); it is tested as a separate pseudo-gene
# instead. For a gene with such variants, the burden test leaves out some of its qualifying alleles, so its result
# cannot be fully trusted until the pipeline assigns those variants to their genes.
#
# Until then, the genes flagged here can be added to the run's problematic-genes file (suspicious_genes.txt), which
# final_gene_results.R uses to exclude genes from the final table.
#
# Usage:
#   Rscript check_multi_gene_labels.R <run_dir> <ds> <filt> <genes_file> [gnomad_ac_file]
#     run_dir        : RV-EXCALIBER input/output directory for this run
#     ds             : cohort file prefix, e.g. ccvANDmpvardb.rmv5dupls.rmv3outliers
#     filt           : filter string, e.g. 0.001_0.5_nfe90_amr7_eas3_rcc
#     genes_file     : genes to check, one per line (# for comments). Use ALL to check every gene tested by
#                      RV-EXCALIBER (the genes in the allele_filter summary file).
#     gnomad_ac_file : optional; output of extract_gnomad_qualifying_AC.sh, for gnomAD allele counts.
#                      Default <run_dir>/gnomAD_qualifying_AC_<filt>.tsv. If absent, gnomAD counts are NA.
#
# Outputs (in run_dir):
#   multi_gene_label_variants.tsv          one row per qualifying variant with a multi-gene label involving a
#                                          listed gene: source (cases or gnomAD), variant ID, label, listed gene,
#                                          alleles in cases, gnomAD allele count
#   multi_gene_label_genes.tsv             one row per listed gene: number of such variants and alleles in cases and
#                                          gnomAD, the labels involved, and the gene's own RV-EXCALIBER p-value
#   multi_gene_label_genes_to_exclude.txt  listed genes with at least one such variant carried by a case or seen in
#                                          gnomAD (one gene per line), ready to add to suspicious_genes.txt
#
# Alleles in cases: SNVs from AF_int in <ds>_preprocessed.mod.frq; indels from genotypes in
# <ds>_preprocessed_indels.raw (as in final_gene_results.R). gnomAD alleles: summed over the ancestries in the AC file.
#=======================================================================================================================

options(width = 200, error = function() { traceback(2); quit(status = 1, save = "no") })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript check_multi_gene_labels.R <run_dir> <ds> <filt> <genes_file|ALL> [gnomad_ac_file]")
run_dir    <- args[1]
ds         <- args[2]
filt       <- args[3]
genes_file <- args[4]
gnomad_ac_file <- if (length(args) >= 5) args[5] else file.path(run_dir, paste0("gnomAD_qualifying_AC_", filt, ".tsv"))

in_run <- function(f) file.path(run_dir, f)

summary_file <- in_run(paste0("rvexcaliber_testing_", ds, "_SummaryAssociations_allele_filter_", filt,
                              "_iCFgCFadjust_rvexcaliber_base.txt"))
case_vl_file <- in_run(paste0(ds, "_variant_list_extracted_", filt, ".txt.gz"))
gno_vl_file  <- in_run(paste0("gnomAD_variant_list_extracted_", filt, ".txt.gz"))
frq_file     <- in_run(paste0(ds, "_preprocessed.mod.frq"))
raw_file     <- in_run(paste0(ds, "_preprocessed_indels.raw"))
for (f in c(summary_file, case_vl_file, gno_vl_file, frq_file, raw_file)) {
  if (!file.exists(f)) stop("Input file not found: ", f)
}

#-----------------------------------------------------------------------------------------------------------------------
# Genes to check
#-----------------------------------------------------------------------------------------------------------------------

summary_df <- data.table::fread(summary_file)
data.table::setnames(summary_df, 1:4, c("Gene", "observed", "expected", "p"))

if (genes_file == "ALL") {
  genes <- unique(summary_df$Gene)
} else {
  if (!file.exists(genes_file)) stop("Genes file not found: ", genes_file)
  g_lines <- trimws(readLines(genes_file, warn = FALSE))
  genes   <- unique(g_lines[g_lines != "" & !startsWith(g_lines, "#")])
}
cat("Genes to check:", length(genes), "\n")

#-----------------------------------------------------------------------------------------------------------------------
# Multi-gene labels involving a listed gene
#-----------------------------------------------------------------------------------------------------------------------

# Variant lists: ID in the first column, gene label in the third-from-last column (as the burden step reads it)
read_vl <- function(file) {
  vl <- data.table::fread(file, header = FALSE)
  unique(data.table::data.table(ID = vl[[1]], label = vl[[ncol(vl) - 2]]))
}

multi_label_hits <- function(vl, list_name) {
  multi <- vl[grepl(";", label, fixed = TRUE)]
  if (nrow(multi) == 0) return(data.table::data.table(source = character(0), ID = character(0),
                                                      label = character(0), Gene = character(0)))
  long <- multi[, .(Gene = unique(unlist(strsplit(label, ";", fixed = TRUE)))), by = .(ID, label)]
  hits <- long[Gene %in% genes]
  hits[, source := list_name]
  hits[, .(source, ID, label, Gene)]
}

case_vl <- read_vl(case_vl_file)
gno_vl  <- read_vl(gno_vl_file)

hits <- rbind(multi_label_hits(case_vl, "cases"), multi_label_hits(gno_vl, "gnomAD"))
cat("Qualifying variants with a multi-gene label involving a listed gene:",
    sum(hits$source == "cases"), "in the cases' list,", sum(hits$source == "gnomAD"), "in the gnomAD list\n")

#-----------------------------------------------------------------------------------------------------------------------
# Alleles in cases for the case-list hits
#-----------------------------------------------------------------------------------------------------------------------

hits[, case_alleles := NA_real_]
case_ids <- unique(hits[source == "cases", ID])

if (length(case_ids) > 0) {
  # Indels: genotypes from the .raw file; columns are chr:pos:REF:ALT_<counted allele>, renamed to the pipeline's IDs
  geno_cols <- names(data.table::fread(raw_file, nrows = 0))[-(1:6)]
  base      <- sub("_[^_]+$", "", geno_cols)
  p_id      <- data.table::tstrsplit(base, ":", fixed = TRUE)
  dl_raw    <- nchar(p_id[[4]]) - nchar(p_id[[3]])
  rid       <- data.table::fifelse(dl_raw > 0, paste(p_id[[1]], p_id[[2]], "I", dl_raw, sep = ":"),
               data.table::fifelse(dl_raw < 0, paste(p_id[[1]], p_id[[2]], "D", -dl_raw, sep = ":"), base))
  dup_raw   <- data.table::rowid(rid) - 1L
  rid[dup_raw > 0] <- paste0(rid[dup_raw > 0], "_var_", dup_raw[dup_raw > 0])

  n_samples <- nrow(data.table::fread(raw_file, select = 1L))
  keep      <- which(rid %in% case_ids)
  indel_ac  <- data.table::data.table(ID = character(0), alleles = numeric(0))
  if (length(keep) > 0) {
    geno     <- as.matrix(data.table::fread(raw_file, select = geno_cols[keep]))
    indel_ac <- data.table::data.table(ID = rid[keep], alleles = colSums(geno, na.rm = TRUE))
  }

  # SNVs: AF_int from .mod.frq (Chr Pos Ref Alt AF_int)
  frq <- data.table::fread(frq_file, colClasses = list(character = c("Chr", "Pos", "Ref", "Alt")))
  hit_pos <- unique(sub("^([^:]+:[^:]+):.*", "\\1", case_ids))
  frq <- frq[paste(Chr, Pos, sep = ":") %in% hit_pos]
  frq[, SNP := paste(Chr, Pos, Ref, Alt, sep = ":")]
  snv_ac <- frq[nchar(Ref) == 1 & nchar(Alt) == 1,
                .(ID = SNP, alleles = round(data.table::fifelse(is.na(AF_int), 0, AF_int) * 2 * n_samples))]

  ac_cases <- unique(rbind(indel_ac, snv_ac), by = "ID")
  hits[source == "cases", case_alleles := ac_cases$alleles[match(ID, ac_cases$ID)]]
  hits[source == "cases" & is.na(case_alleles), case_alleles := 0]
}

#-----------------------------------------------------------------------------------------------------------------------
# gnomAD allele counts for the gnomAD-list hits
#-----------------------------------------------------------------------------------------------------------------------

hits[, gnomad_alleles := NA_real_]
if (!is.na(gnomad_ac_file) && gnomad_ac_file != "NA" && file.exists(gnomad_ac_file)) {
  ac      <- unique(data.table::fread(gnomad_ac_file, na.strings = c(".", "NA")), by = "ID")
  ac_cols <- grep("^AC_", names(ac), value = TRUE)
  for (col in ac_cols) data.table::set(ac, which(is.na(ac[[col]])), col, 0)
  ac[, AC_total := rowSums(.SD), .SDcols = ac_cols]
  hits[source == "gnomAD", gnomad_alleles := ac$AC_total[match(sub("_var_[0-9]+$", "", ID), ac$ID)]]
} else {
  cat("gnomAD AC file not found (", gnomad_ac_file, "): gnomAD allele counts will be NA\n")
}

#-----------------------------------------------------------------------------------------------------------------------
# Per-gene summary
#-----------------------------------------------------------------------------------------------------------------------

gene_df <- data.table::data.table(Gene = genes)
if (nrow(hits) > 0) {
  per_gene <- hits[, .(
    n_multi_label_variants_cases  = sum(source == "cases"),
    multi_label_alleles_cases     = sum(case_alleles[source == "cases"], na.rm = TRUE),
    n_multi_label_variants_gnomAD = sum(source == "gnomAD"),
    multi_label_alleles_gnomAD    = if (all(is.na(gnomad_alleles[source == "gnomAD"]))) NA_real_ else
                                    sum(gnomad_alleles[source == "gnomAD"], na.rm = TRUE),
    multi_gene_labels             = paste(sort(unique(label)), collapse = ",")
  ), by = Gene]
  gene_df <- merge(gene_df, per_gene, by = "Gene", all.x = TRUE)
} else {
  gene_df[, `:=`(n_multi_label_variants_cases = 0L, multi_label_alleles_cases = 0,
                 n_multi_label_variants_gnomAD = 0L, multi_label_alleles_gnomAD = NA_real_,
                 multi_gene_labels = NA_character_)]
}
for (col in c("n_multi_label_variants_cases", "multi_label_alleles_cases", "n_multi_label_variants_gnomAD")) {
  data.table::set(gene_df, which(is.na(gene_df[[col]])), col, 0)
}

gene_df <- merge(gene_df, summary_df[, .(Gene, observed, expected, p)], by = "Gene", all.x = TRUE)

# Flag: at least one multi-labelled qualifying variant actually present (carried by a case, or seen in gnomAD).
# If gnomAD counts are unavailable, any gnomAD-list hit counts as present.
gene_df[, flag_multi_gene_label := multi_label_alleles_cases > 0 |
                                    (!is.na(multi_label_alleles_gnomAD) & multi_label_alleles_gnomAD > 0) |
                                    (is.na(multi_label_alleles_gnomAD) & n_multi_label_variants_gnomAD > 0)]
data.table::setorder(gene_df, -flag_multi_gene_label, p, na.last = TRUE)

#-----------------------------------------------------------------------------------------------------------------------
# Output
#-----------------------------------------------------------------------------------------------------------------------

data.table::setorder(hits, Gene, source, ID)
data.table::fwrite(hits,    in_run("multi_gene_label_variants.tsv"), sep = "\t")
data.table::fwrite(gene_df, in_run("multi_gene_label_genes.tsv"),    sep = "\t")
writeLines(gene_df[flag_multi_gene_label == TRUE, Gene], in_run("multi_gene_label_genes_to_exclude.txt"))

cat("Listed genes with multi-gene-labelled qualifying variants present in cases or gnomAD:",
    sum(gene_df$flag_multi_gene_label), "of", nrow(gene_df), "\n\n")
print(as.data.frame(gene_df[flag_multi_gene_label == TRUE]), row.names = FALSE)
cat("\nWritten:", in_run("multi_gene_label_variants.tsv"), "\n        ", in_run("multi_gene_label_genes.tsv"),
    "\n        ", in_run("multi_gene_label_genes_to_exclude.txt"), "\n")

