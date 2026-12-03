#!/usr/bin/env Rscript
#=======================================================================================================================
# final_gene_results.R
#
# Builds the final gene-level results table for one RV-EXCALIBER run: every tested gene that is not a problematic gene,
# with Bonferroni and Benjamini-Hochberg (BH) FDR correction, and per-gene variant counts in cases and gnomAD controls.
#
# This is a post-processing step. It can be run, and rerun, on its own at any time after these steps have been run
# for the same run directory:
#   1. RV-EXCALIBER (get_RVBurdenMatrix_internal..., get_RVBurdenMatrix_gnomAD..., get_SummaryAssociations_iCF_gCF...)
#   2. report_candidate_genes.R   -> candidate_gene_report/candidate_genes_all.tsv
#   3. gene_variant_frequencies.R -> gene_variant_frequencies_<ds>_<filt>.tsv
# Rerun it whenever the problematic-genes file (below) is edited. It overwrites its own outputs and nothing else.
#
# Usage:
#   Rscript final_gene_results.R <run_dir> <ds> <filt> [problematic_genes_file] [gnomad_ac_file]
#     run_dir                : RV-EXCALIBER input/output directory for this run
#     ds                     : cohort file prefix, e.g. ccvANDmpvardb.rmv5dupls.rmv3outliers
#     filt                   : filter string, e.g. 0.001_0.5_nfe90_amr7_eas3_rcc
#     problematic_genes_file : optional; default <run_dir>/suspicious_genes.txt. Use NA for none.
#     gnomad_ac_file         : optional; output of extract_gnomad_qualifying_AC.sh, used for n_variants_in_controls.
#                              Default <run_dir>/gnomAD_qualifying_AC_<filt>.tsv. If absent, that column is NA.
#
# Example:
#   run_dir=/srv/scratch/.../vcf_hg19_to_plink_then_amrevel_rvexcaliber_run21.DPge10.rcc.3_outliers_removed
#   Rscript RV-EXCALIBER-fork/scripts/Rscripts/final_gene_results.R \
#     $run_dir ccvANDmpvardb.rmv5dupls.rmv3outliers 0.001_0.5_nfe90_amr7_eas3_rcc $run_dir/suspicious_genes.txt
#
#-----------------------------------------------------------------------------------------------------------------------
# PROBLEMATIC GENES - what is excluded, and where each rule is defined
#-----------------------------------------------------------------------------------------------------------------------
# A gene is excluded from the final table if ANY of these is TRUE:
#
#   flag_artefact_gene     gene name matches artefact-prone gene families (MUC, KRT, OR, HLA-, NBPF, CEL, ENOSF1, ...).
#                          HARDCODED: artefact_regex in report_candidate_genes.R. Edit it there and rerun
#                          report_candidate_genes.R, then this script.
#
#   flag_many_hom          more than half of the gene's carriers have >= 2 qualifying alleles.
#                          HARDCODED threshold: max_frac_hom in report_candidate_genes.R.
#
#   flag_cohort_imbal      the gene has >= min_alleles_imbal qualifying alleles AND its alleles are split between the
#                          two case cohorts (CCV vs MPVarDB) differently from the cohorts' sample sizes
#                          (two-sided binomial test p < p_imbal). Thresholds are set in this script (Settings, below).
#                          This replaces the ratio-based flag_cohort_imbal in candidate_genes_all.tsv, which flagged
#                          almost every gene with 1-4 alleles (one allele is always 100% in one cohort).
#
#   flag_problematic_gene  gene is listed in the problematic-genes file.
#                          USER-EDITABLE, NOT HARDCODED: a plain text file, one gene symbol per line, kept in the run
#                          directory (default suspicious_genes.txt). Built by reviewing the run, e.g. genes whose
#                          qualifying variants include suspicious overlapping/homopolymer indel pairs (see
#                          suspicious_looking_indel_pairs.txt). Lines starting with # are ignored. Add or remove genes,
#                          then rerun this script.
#
# Excluded genes and their reasons are written to final_gene_results_excluded_problematic_genes.tsv.
#
#-----------------------------------------------------------------------------------------------------------------------
# Multiple-testing correction
#-----------------------------------------------------------------------------------------------------------------------
# p_bonferroni and q_fdr_bh are computed across ALL genes tested (all rows of candidate_genes_all.tsv, i.e. the genes
# passing RV-EXCALIBER's allele filter), BEFORE problematic genes are removed. The excluded genes were tested, and the
# problematic-genes file is curated after looking at results, so recomputing on the reduced set would be optimistic.
#
#-----------------------------------------------------------------------------------------------------------------------
# Output columns (final_gene_results_with_BH_excluding_problematic_genes.tsv), one row per gene, sorted by p
#-----------------------------------------------------------------------------------------------------------------------
#   Gene, p, p_bonferroni, q_fdr_bh          RV-EXCALIBER p-value and its multiple-testing corrections
#   observed, expected                       qualifying alleles in cases; iCF/gCF-adjusted gnomAD-expected alleles
#   ratio_obs_exp, ratio_ci_low/high         observed/expected with Poisson 95% CI (the effect estimate to report)
#   n_unique_variants_in_cases               distinct qualifying variants carried by >= 1 case (each counted once)
#   n_variants_in_cases                      total qualifying alleles in cases (a shared variant counts once per
#                                            allele); equals observed
#   carriers_cases                           cases carrying >= 1 qualifying allele
#   freq_cases                               alleles / (2 x number of cases): gene-level cumulative allele frequency
#   n_unique_variants_in_controls            distinct qualifying variants in gnomAD for the gene
#   n_variants_in_controls                   total qualifying alleles in gnomAD 2.1.1 exomes for the gene, summed over the
#                                            ancestries in the gnomAD AC file (NFE, AMR, EAS, AFR, SAS); raw counts, not
#                                            ancestry-weighted, so not directly comparable with n_variants_in_cases
#   freq_controls                            gnomAD-derived cumulative allele frequency, BEFORE iCF/gCF calibration,
#                                            so freq_cases / freq_controls is not equal to ratio_obs_exp
#
# How n_unique_variants_in_cases is counted:
#   SNVs   : carried if AF_int > 0 in <ds>_preprocessed.mod.frq (PLINK per-variant frequency).
#   Indels : carried if >= 1 case has a non-zero genotype in <ds>_preprocessed_indels.raw. The .mod.frq AF cannot be
#            used for indels, because merge_overlapping_frameshift_indel_AF.R gives every member of an overlapping
#            frameshift-indel group the group's AF, even members that no case carries.
#   Gene labels are used exactly as in the variant list, as the burden test does (awk exact match), so a variant
#   labelled "GENE;GENE" is not counted in GENE.
#=======================================================================================================================

Sys.setenv(TZ = "Australia/Sydney")
options(width = 150, error = function() { traceback(2); quit(status = 1, save = "no") })

#-----------------------------------------------------------------------------------------------------------------------
# Settings
#-----------------------------------------------------------------------------------------------------------------------

min_alleles_imbal <- 5      # cohort-imbalance test applies only to genes with at least this many qualifying alleles
p_imbal           <- 0.01   # cohort-imbalance flag if the binomial p-value is below this

out_name      <- "final_gene_results_with_BH_excluding_problematic_genes.tsv"
excluded_name <- "final_gene_results_excluded_problematic_genes.tsv"

#-----------------------------------------------------------------------------------------------------------------------
# Arguments and input files
#-----------------------------------------------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript final_gene_results.R <run_dir> <ds> <filt> [problematic_genes_file]")
run_dir <- args[1]
ds      <- args[2]
filt    <- args[3]
problematic_file <- if (length(args) >= 4) args[4] else file.path(run_dir, "suspicious_genes.txt")
gnomad_ac_file   <- if (length(args) >= 5) args[5] else file.path(run_dir, paste0("gnomAD_qualifying_AC_", filt, ".tsv"))

in_run <- function(f) file.path(run_dir, f)

candidate_file <- in_run(file.path("candidate_gene_report", "candidate_genes_all.tsv"))
freq_file      <- in_run(paste0("gene_variant_frequencies_", ds, "_", filt, ".tsv"))
frq_file       <- in_run(paste0(ds, "_preprocessed.mod.frq"))
vl_file        <- in_run(paste0(ds, "_variant_list_extracted_", filt, ".txt.gz"))
raw_file       <- in_run(paste0(ds, "_preprocessed_indels.raw"))

for (f in c(candidate_file, freq_file, frq_file, vl_file, raw_file)) {
  if (!file.exists(f)) stop("Input file not found: ", f,
                            "\n(run report_candidate_genes.R and gene_variant_frequencies.R first for this run)")
}

all_df  <- data.table::fread(candidate_file)
freq_df <- data.table::fread(freq_file)

problematic <- character(0)
if (!is.na(problematic_file) && problematic_file != "NA") {
  if (!file.exists(problematic_file)) stop("Problematic-genes file not found: ", problematic_file, " (use NA for none)")
  pg_lines    <- trimws(readLines(problematic_file, warn = FALSE))
  problematic <- unique(pg_lines[pg_lines != "" & !startsWith(pg_lines, "#")])
}
cat("Problematic-genes file:", problematic_file, "|", length(problematic), "genes listed\n")

#-----------------------------------------------------------------------------------------------------------------------
# Qualifying variants carried by >= 1 case
#-----------------------------------------------------------------------------------------------------------------------

vl <- data.table::fread(vl_file, header = FALSE)[, .(ID = V1, Gene = V4)]

# SNVs: .mod.frq has columns Chr Pos Ref Alt AF_int. Rebuild the pipeline's variant IDs:
# chr:pos:I:<len> / chr:pos:D:<len> for indels, chr:pos:ref:alt otherwise, plus _var_N for repeated IDs.
frq    <- data.table::fread(frq_file, colClasses = list(character = c("Chr", "Pos", "Ref", "Alt")))
vl_pos <- unique(sub("^([^:]+:[^:]+):.*", "\\1", vl$ID))
frq    <- frq[paste(Chr, Pos, sep = ":") %in% vl_pos]
frq[, dl := nchar(Alt) - nchar(Ref)]
frq[, SNP := data.table::fifelse(dl > 0, paste(Chr, Pos, "I", dl, sep = ":"),
             data.table::fifelse(dl < 0, paste(Chr, Pos, "D", -dl, sep = ":"),
                                         paste(Chr, Pos, Ref, Alt, sep = ":")))]
frq[, dup := data.table::rowid(SNP) - 1L]
frq[dup > 0, SNP := paste0(SNP, "_var_", dup)]

frac_matched <- mean(vl$ID %in% frq$SNP)
cat("Variant-list IDs found in .mod.frq:", round(100 * frac_matched, 1), "%\n")
if (frac_matched <= 0.95) stop("Fewer than 95% of variant-list IDs matched .mod.frq; check ID construction")

carried_snv_ids <- frq[!grepl(":[DI]:", SNP) & !is.na(AF_int) & AF_int > 0, SNP]

# Indels: per-sample genotypes from the .raw file (columns chr:pos:REF:ALT_<counted allele>)
geno_cols <- names(data.table::fread(raw_file, nrows = 0))[-(1:6)]
base      <- sub("_[^_]+$", "", geno_cols)
p_id      <- data.table::tstrsplit(base, ":", fixed = TRUE)
dl_raw    <- nchar(p_id[[4]]) - nchar(p_id[[3]])
rid       <- data.table::fifelse(dl_raw > 0, paste(p_id[[1]], p_id[[2]], "I", dl_raw, sep = ":"),
             data.table::fifelse(dl_raw < 0, paste(p_id[[1]], p_id[[2]], "D", -dl_raw, sep = ":"), base))
dup_raw   <- data.table::rowid(rid) - 1L
rid[dup_raw > 0] <- paste0(rid[dup_raw > 0], "_var_", dup_raw[dup_raw > 0])
keep      <- which(rid %in% vl$ID)

carried_indel_ids <- character(0)
if (length(keep) > 0) {
  geno <- as.matrix(data.table::fread(raw_file, select = geno_cols[keep]))
  carried_indel_ids <- rid[keep][colSums(geno > 0, na.rm = TRUE) > 0]
}

carried_vars <- vl[ID %in% c(carried_snv_ids, carried_indel_ids),
                   .(n_unique_variants_in_cases = data.table::uniqueN(ID)), by = Gene]

#-----------------------------------------------------------------------------------------------------------------------
# Qualifying alleles in gnomAD controls (n_variants_in_controls)
#-----------------------------------------------------------------------------------------------------------------------
# The AC file has real-allele IDs (chr:pos:REF:ALT). The gnomAD variant list also uses real-allele IDs, so variants are
# matched on the exact ID. As a fallback, the AC IDs are also keyed in the pipeline's renamed indel form
# (chr:pos:I:<len> / chr:pos:D:<len>), in case a variant list uses that form (_var_N suffixes are dropped to match).
# Only IDs in the gnomAD qualifying-variant list are counted, so other alleles at the same position are not included.

gno_ac <- data.table::data.table(Gene = character(0), n_variants_in_controls = numeric(0))
if (!is.na(gnomad_ac_file) && gnomad_ac_file != "NA" && file.exists(gnomad_ac_file)) {
  gno_vl <- unique(data.table::fread(in_run(paste0("gnomAD_variant_list_extracted_", filt, ".txt.gz")),
                                     header = FALSE)[, .(ID = V1, Gene = V4)])
  gno_vl[, ID_base := sub("_var_[0-9]+$", "", ID)]

  ac      <- unique(data.table::fread(gnomad_ac_file, na.strings = c(".", "NA")), by = "ID")
  ac_cols <- grep("^AC_", names(ac), value = TRUE)
  for (col in ac_cols) data.table::set(ac, which(is.na(ac[[col]])), col, 0)
  ac[, AC_total := rowSums(.SD), .SDcols = ac_cols]
  ac_id   <- data.table::tstrsplit(ac$ID, ":", fixed = TRUE)
  ac_dl   <- nchar(ac_id[[4]]) - nchar(ac_id[[3]])
  ac[, ID_renamed := data.table::fifelse(ac_dl > 0, paste(ac_id[[1]], ac_id[[2]], "I", ac_dl, sep = ":"),
                     data.table::fifelse(ac_dl < 0, paste(ac_id[[1]], ac_id[[2]], "D", -ac_dl, sep = ":"), ID))]
  ac_base <- rbind(ac[, .(ID_base = ID, AC_total)],                                    # exact real-allele IDs
                   ac[ID_renamed != ID, .(AC_total = sum(AC_total)), by = .(ID_base = ID_renamed)])  # renamed indels

  gno_keys <- unique(gno_vl[, .(ID_base, Gene)])
  gno_hit  <- merge(gno_keys, ac_base, by = "ID_base")
  cat("gnomAD qualifying variants matched to gnomAD AC records:", data.table::uniqueN(gno_hit$ID_base), "of",
      data.table::uniqueN(gno_keys$ID_base), "\n")
  gno_ac <- gno_hit[, .(n_variants_in_controls = sum(AC_total)), by = Gene]
} else {
  cat("gnomAD AC file not found (", gnomad_ac_file, "): n_variants_in_controls will be NA\n")
}

#-----------------------------------------------------------------------------------------------------------------------
# Multiple-testing correction across all tested genes (before exclusions)
#-----------------------------------------------------------------------------------------------------------------------

if (!"p_bonferroni" %in% names(all_df)) all_df[, p_bonferroni := stats::p.adjust(p, method = "bonferroni")]
if (!"q_fdr_bh"     %in% names(all_df)) all_df[, q_fdr_bh     := stats::p.adjust(p, method = "BH")]

#-----------------------------------------------------------------------------------------------------------------------
# Problematic-gene flags
#-----------------------------------------------------------------------------------------------------------------------

# cohort sizes, recovered from the candidate report (alleles / per-sample rate)
n_ccv <- round(stats::median(all_df$alleles_ccv     / all_df$rate_ccv,     na.rm = TRUE))
n_mpv <- round(stats::median(all_df$alleles_mpvardb / all_df$rate_mpvardb, na.rm = TRUE))
imbal_p <- function(a, b) {
  if (is.na(a) || is.na(b) || a + b == 0) return(NA_real_)
  stats::binom.test(a, a + b, p = n_ccv / (n_ccv + n_mpv))$p.value
}

flagged_df <- all_df |>
  dplyr::mutate(cohort_imbal_p        = mapply(imbal_p, alleles_ccv, alleles_mpvardb),
                flag_cohort_imbal     = observed >= min_alleles_imbal & !is.na(cohort_imbal_p) & cohort_imbal_p < p_imbal,
                flag_problematic_gene = Gene %in% problematic,
                # %in% TRUE: a missing flag counts as not failing that rule, so no gene is silently dropped
                exclude               = (flag_artefact_gene %in% TRUE) | (flag_many_hom %in% TRUE) |
                                        flag_cohort_imbal | flag_problematic_gene)

excluded_df <- flagged_df |>
  dplyr::filter(exclude) |>
  dplyr::select(Gene, p, observed, expected, flag_artefact_gene, flag_many_hom, flag_cohort_imbal, cohort_imbal_p,
                flag_problematic_gene) |>
  dplyr::arrange(p)

#-----------------------------------------------------------------------------------------------------------------------
# Final table
#-----------------------------------------------------------------------------------------------------------------------

final_df <- flagged_df |>
  dplyr::filter(!exclude) |>
  dplyr::left_join(dplyr::select(freq_df, Gene, carriers_cases, freq_cases,
                                 n_unique_variants_in_controls = n_variants_controls, freq_controls), by = "Gene") |>
  dplyr::left_join(carried_vars, by = "Gene") |>
  dplyr::left_join(gno_ac, by = "Gene") |>
  dplyr::mutate(n_unique_variants_in_cases = dplyr::coalesce(n_unique_variants_in_cases, 0L),
                n_variants_in_cases        = observed) |>
  dplyr::select(Gene, p, p_bonferroni, q_fdr_bh, observed, expected, ratio_obs_exp,
                ratio_ci_low, ratio_ci_high,
                n_unique_variants_in_cases, n_variants_in_cases, carriers_cases, freq_cases,
                n_unique_variants_in_controls, n_variants_in_controls, freq_controls) |>
  dplyr::arrange(p)

#-----------------------------------------------------------------------------------------------------------------------
# Checks and output
#-----------------------------------------------------------------------------------------------------------------------

bad <- final_df[final_df$n_unique_variants_in_cases > final_df$observed |
                (final_df$observed > 0 & final_df$n_unique_variants_in_cases == 0), ]
cat("Genes failing n_unique_variants_in_cases check (should be 0):", nrow(bad), "\n")
if (nrow(bad) > 0) print(head(bad[, c("Gene", "observed", "carriers_cases", "n_unique_variants_in_cases")], 10))

data.table::fwrite(final_df,    in_run(out_name),      sep = "\t")
data.table::fwrite(excluded_df, in_run(excluded_name), sep = "\t")

cat("Genes tested:", nrow(all_df), "| excluded:", nrow(excluded_df), "| reported:", nrow(final_df), "\n")
cat("Excluded by rule (a gene can fail several):",
    "artefact_gene =", sum(excluded_df$flag_artefact_gene, na.rm = TRUE),
    "| many_hom =", sum(excluded_df$flag_many_hom, na.rm = TRUE),
    "| cohort_imbal =", sum(excluded_df$flag_cohort_imbal),
    "| problematic_gene =", sum(excluded_df$flag_problematic_gene), "\n")
cat("Cohorts: CCV =", n_ccv, "| MPVarDB =", n_mpv, "| total =", n_ccv + n_mpv, "\n")
cat("Written:", in_run(out_name), "\n        ", in_run(excluded_name), "\n")

