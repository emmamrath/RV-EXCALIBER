#!/usr/bin/env Rscript
#=======================================================================================================================
# gene_variant_frequencies_with_gnomad_counts.R
#
# As gene_variant_frequencies.R, plus the number of qualifying alleles observed in gnomAD 2.1.1 exomes in each ancestry
# (NFE, AMR, EAS, AFR, SAS), summed over each gene's qualifying gnomAD variants.
#
# Usage: Rscript gene_variant_frequencies_with_gnomad_counts.R run_dir dataset filter_string suspicious_genes_file
#                                                              gnomad_ac_file [n_top] [summary_type]
#   gnomad_ac_file: output of extract_gnomad_qualifying_AC.sh
#   summary_type:   "allele_filter" (default; RV-EXCALIBER's reported gene set) or "all"
#
# This is not used to run an RV-EXCALIBER burden test.
# It is used to view counts for the gene results from the burden test.
#=======================================================================================================================

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
run_dir         <- args[1]
ds              <- args[2]
filt            <- args[3]
suspicious_file <- args[4]
gnomad_ac_file  <- args[5]
n_top           <- if (length(args) >= 6) as.integer(args[6]) else 50
summary_type    <- if (length(args) >= 7) args[7] else "allele_filter"
id_col          <- 1   # variant ID column in the variant lists
gene_col        <- 4   # gene column in the variant lists
ancestries      <- c("nfe", "amr", "eas", "afr", "sas")

in_run <- function(f) file.path(run_dir, f)

#-----------------------------------------------------------------------------------------------------------------------
# RV-EXCALIBER summary and burden matrices
#-----------------------------------------------------------------------------------------------------------------------
summary_part <- if (summary_type == "allele_filter") "_SummaryAssociations_allele_filter_" else "_SummaryAssociations_"
summary_df <- data.table::fread(in_run(paste0("rvexcaliber_testing_", ds, summary_part, filt, "_iCFgCFadjust_rvexcaliber_base.txt")))
data.table::setnames(summary_df, 1:4, c("Gene", "observed", "expected", "p_rvx"))

int_mat <- data.table::fread(in_run(paste0(ds, "_RVBurdenMatrix_", filt, ".txt.gz")))
gno_mat <- data.table::fread(in_run(paste0("gnomAD_RVBurdenMatrix_", ds, "_", filt, ".txt.gz")))
n_cases <- ncol(int_mat) - 1

int_counts <- data.table::data.table(Gene           = int_mat$Gene,
                                     alleles_cases  = rowSums(as.matrix(int_mat[, -1])),
                                     carriers_cases = rowSums(as.matrix(int_mat[, -1]) > 0))
gno_counts <- data.table::data.table(Gene = gno_mat$Gene, expected_raw = rowSums(as.matrix(gno_mat[, -1])))

#-----------------------------------------------------------------------------------------------------------------------
# Variant lists
#-----------------------------------------------------------------------------------------------------------------------
read_variant_list <- function(file) {
  vl <- data.table::fread(in_run(file), header = FALSE)
  unique(vl[, .(ID = get(paste0("V", id_col)), Gene = get(paste0("V", gene_col)))])
}
int_vl <- read_variant_list(paste0(ds, "_variant_list_extracted_", filt, ".txt.gz"))
gno_vl <- read_variant_list(paste0("gnomAD_variant_list_extracted_", filt, ".txt.gz"))

int_vars <- int_vl[, .(n_variants_cases    = data.table::uniqueN(ID)), by = Gene]
gno_vars <- gno_vl[, .(n_variants_controls = data.table::uniqueN(ID)), by = Gene]

#-----------------------------------------------------------------------------------------------------------------------
# gnomAD qualifying allele counts per ancestry
#-----------------------------------------------------------------------------------------------------------------------
ac_cols <- paste0("AC_", ancestries)
ac <- data.table::fread(gnomad_ac_file, na.strings = c(".", "NA"))
ac <- unique(ac, by = "ID")
for (col in ac_cols) data.table::set(ac, which(is.na(ac[[col]])), col, 0)

gno_matched <- merge(gno_vl, ac[, c("ID", ac_cols), with = FALSE], by = "ID")
cat(sprintf("gnomAD qualifying variants matched to gnomAD AC records: %d of %d\n",
            data.table::uniqueN(gno_matched$ID), data.table::uniqueN(gno_vl$ID)))

gno_ac <- gno_matched[, lapply(.SD, sum), by = Gene, .SDcols = ac_cols]
observed_cols <- paste0(toupper(ancestries), "_observed")
data.table::setnames(gno_ac, ac_cols, observed_cols)

#-----------------------------------------------------------------------------------------------------------------------
# Combine
#-----------------------------------------------------------------------------------------------------------------------
suspicious <- unique(data.table::fread(suspicious_file, header = FALSE)[[1]])

res <- Reduce(function(a, b) merge(a, b, by = "Gene", all.x = TRUE),
              list(summary_df[, .(Gene, observed, expected, p_rvx)],
                   gno_ac, int_counts, gno_counts, int_vars, gno_vars))
for (col in c(observed_cols, "n_variants_cases", "n_variants_controls")) {
  data.table::set(res, which(is.na(res[[col]])), col, 0)
}
res[, freq_cases    := alleles_cases / (2 * n_cases)]
res[, freq_controls := expected_raw  / (2 * n_cases)]

res <- res[!Gene %in% suspicious][order(p_rvx)]
data.table::setcolorder(res, c("Gene", "p_rvx", "observed", "expected", observed_cols,
                               "n_variants_cases", "carriers_cases", "freq_cases",
                               "n_variants_controls", "freq_controls"))

out <- res[seq_len(min(n_top, .N)),
           c(list(Gene = Gene, p_rvx = signif(p_rvx, 3), observed = observed, expected = round(expected, 2)),
             mget(observed_cols),
             list(n_variants_cases = n_variants_cases, carriers_cases = carriers_cases,
                  freq_cases = signif(freq_cases, 3), n_variants_controls = n_variants_controls,
                  freq_controls = signif(freq_controls, 3)))]

cat(sprintf("Summary file: %s | cases: %d | genes after removing %d with suspicious indel pairs: %d\n\n",
            summary_type, n_cases, length(suspicious), nrow(res)))
print(out)
out_file <- in_run(paste0("gene_variant_frequencies_with_gnomad_counts_", ds, "_", filt, ".tsv"))
data.table::fwrite(res, out_file, sep = "\t")
cat("\nFull table written to:", out_file, "\n")
