#!/usr/bin/env Rscript
#=======================================================================================================================
# gene_expected_counts.R
#
# For each listed gene, from one RV-EXCALIBER run directory:
#   observed qualifying alleles and carriers in the cohort, summed gnomAD AF of qualifying variants, expected
#   alleles in the cohort, cohort size needed for expected >= 1 and for expected >= the allele filter, an exploratory
#   exact Poisson test of observed vs expected, and whether/how RV-EXCALIBER itself tested the gene.
#
# Usage:
#   Rscript gene_expected_counts.R --run_dir=DIR --ds=DS --filt=FILT --genes=RAD51C,RAD51D [options]
#
# Required:
#   --run_dir      RV-EXCALIBER input/output directory for the run
#   --ds           cohort file prefix, e.g. ccvANDmpvardb.PASS.DPge10.rmv5dupls.rmv3outliers
#   --filt         filter string, e.g. 0.001_0.5_nfe_rcc
#   --genes        comma-separated genes, or a file with one gene per line (# for comments)
# Optional:
#   --n_samples    cohort size used for the expected count. Default: number of samples in the case burden matrix.
#   --allele_filt  allele filter threshold. Default: read from the run's GenomicInflationFactor file, else 1.83.
#   --out          output TSV. Default: <run_dir>/gene_expected_counts_<filt>.tsv
#
# Example:
#   Rscript gene_expected_counts.R --run_dir=$rundir --ds=$ds --filt=0.001_0.5_nfe_rcc \
#     --genes=RAD51C,RAD51D,BRCA1,BRCA2,PALB2
#
# Where the numbers come from:
#   observed_alleles, carriers  case burden matrix <ds>_RVBurdenMatrix_<filt>.txt.gz (PLINK --score sums per sample,
#                               the counts RV-EXCALIBER tests). A gene not in the matrix has 0.
#   summed_gnomAD_AF            gnomAD burden matrix gnomAD_RVBurdenMatrix_<ds>_<filt>.txt.gz holds, per sample,
#                               2 x (sum of gnomAD AF of the gene's qualifying variants) for the 'eth' in filt;
#                               summed_gnomAD_AF = that value / 2.
#   expected_in_cohort          2 x summed_gnomAD_AF x n_samples. This is the RAW expected count that RV-EXCALIBER's
#                               iCF step requires to be >= 1; it is NOT iCF/gCF-adjusted.
#   n_for_expected_ge1          smallest cohort with expected >= 1      = ceiling(1 / (2 x summed_gnomAD_AF))
#   n_for_allele_filt_approx    smallest cohort with expected >= allele_filt, ignoring iCF/gCF adjustment (approx.)
#   ratio_obs_exp               observed / expected_in_cohort
#   poisson_p_one_sided         exact Poisson P(X >= observed | mean = expected_in_cohort)
#   poisson_ratio_ci_low/high   exact Poisson (Garwood) 95% CI for observed / expected
#   binom_p_one_sided           exact binomial P(X >= observed | 2 x n_samples chromosomes, p = summed_gnomAD_AF)
#   binom_ratio_ci_low/high     exact Clopper-Pearson 95% CI for the cohort allele frequency, divided by summed_gnomAD_AF
#                               Both tests are exploratory: raw expected (no iCF/gCF calibration), gnomAD AF treated as
#                               known exactly, no multiple-testing correction. At rare-variant frequencies they agree
#                               closely (RAD51D: 0.0481 Poisson, 0.0480 binomial).
#   rvx_status                  whether RV-EXCALIBER tested the gene, and if not, the likely reason
#   rvx_expected_iCFgCFadjust   RV-EXCALIBER's adjusted expected count (blank if the gene was not tested)
#   burden_test_p               RV-EXCALIBER burden test p-value, test_P_rvexcaliber_base_iCFgCFadjust from the full
#                               SummaryAssociations file (before the allele filter); blank if the gene was not tested.
#                               A gene with a p-value here but rvx_status "failed allele filter" was tested but is not
#                               in the allele-filtered results used for the final gene table.
#=======================================================================================================================

options(width=500)
suppressPackageStartupMessages(library(data.table))

# ---- Arguments -------------------------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[1])
}

run_dir     <- get_arg("run_dir")
ds          <- get_arg("ds")
filt        <- get_arg("filt")
genes_arg   <- get_arg("genes")
n_samples_a <- get_arg("n_samples")
allele_f_a  <- get_arg("allele_filt")
if (is.null(run_dir) || is.null(ds) || is.null(filt) || is.null(genes_arg)) {
  stop("Usage: Rscript gene_expected_counts.R --run_dir=DIR --ds=DS --filt=FILT --genes=G1,G2|file ",
       "[--n_samples=N] [--allele_filt=X] [--out=FILE]")
}
out_file <- get_arg("out", file.path(run_dir, paste0("gene_expected_counts_", filt, ".tsv")))

if (file.exists(genes_arg)) {
  genes <- trimws(readLines(genes_arg, warn = FALSE))
  genes <- genes[genes != "" & !startsWith(genes, "#")]
} else {
  genes <- trimws(strsplit(genes_arg, ",", fixed = TRUE)[[1]])
}
genes <- unique(genes[genes != ""])

in_run <- function(f) file.path(run_dir, f)
obs_file     <- in_run(paste0(ds, "_RVBurdenMatrix_", filt, ".txt.gz"))
gno_file     <- in_run(paste0("gnomAD_RVBurdenMatrix_", ds, "_", filt, ".txt.gz"))
summ_file    <- in_run(paste0("rvexcaliber_testing_", ds, "_SummaryAssociations_", filt,
                              "_iCFgCFadjust_rvexcaliber_base.txt"))
summ_af_file <- in_run(paste0("rvexcaliber_testing_", ds, "_SummaryAssociations_allele_filter_", filt,
                              "_iCFgCFadjust_rvexcaliber_base.txt"))
gif_file     <- in_run(paste0("rvexcaliber_testing_", ds, "_GenomicInflationFactor_allele_filter_", filt,
                              "_iCFgCFadjust_rvexcaliber_base.txt"))

for (f in c(obs_file, gno_file)) if (!file.exists(f)) stop("File not found: ", f)

# ---- Read only the needed gene rows from a burden matrix (rows = genes, first column Gene) -------------------------
read_gene_rows <- function(f, genes) {
  gene_list <- tempfile()
  writeLines(genes, gene_list)
  cmd <- sprintf("zcat -f %s | awk 'NR==FNR{g[$1]=1; next} FNR==1 || ($1 in g)' %s -",
                 shQuote(f), shQuote(gene_list))
  dt <- data.table::fread(cmd = cmd, header = TRUE)
  unlink(gene_list)
  data.table::setnames(dt, 1, "Gene")
  dt
}

matrix_summary <- function(dt) {
  m <- as.matrix(dt[, -1, with = FALSE])
  storage.mode(m) <- "numeric"
  data.table::data.table(
    Gene      = dt$Gene,
    total     = rowSums(m, na.rm = TRUE),
    nonzero   = rowSums(m > 0, na.rm = TRUE),
    perperson = rowMeans(m, na.rm = TRUE)
  )
}

obs_dt <- read_gene_rows(obs_file, genes)
gno_dt <- read_gene_rows(gno_file, genes)

n_in_data <- ncol(obs_dt) - 1
n_samples <- if (is.null(n_samples_a)) n_in_data else as.numeric(n_samples_a)
if (n_samples != n_in_data) {
  warning("n_samples (", n_samples, ") differs from samples in the burden matrix (", n_in_data,
          "); observed counts are from the matrix, expected counts use n_samples.")
}

allele_filt <- 1.83
allele_filt_source <- "default 1.83"
if (!is.null(allele_f_a)) {
  allele_filt <- as.numeric(allele_f_a); allele_filt_source <- "--allele_filt"
} else if (file.exists(gif_file)) {
  gif <- data.table::fread(gif_file)
  if ("allele_filt" %in% names(gif)) {
    allele_filt <- as.numeric(gif$allele_filt[1]); allele_filt_source <- basename(gif_file)
  }
}

obs_s <- matrix_summary(obs_dt)
gno_s <- matrix_summary(gno_dt)

# ---- RV-EXCALIBER's own results, if present ----------------------------------------------------------------------------
pick_col <- function(dt, pattern) {
  hit <- grep(pattern, names(dt), value = TRUE)
  if (length(hit) == 0) NA_character_ else hit[1]
}
summ   <- if (file.exists(summ_file))    data.table::fread(summ_file)    else NULL
summ_af <- if (file.exists(summ_af_file)) data.table::fread(summ_af_file) else NULL
# Column names as written by get_gCF_association_test_rvexcaliber.R
p_col   <- if (is.null(summ)) NA_character_ else pick_col(summ, "^test_P_rvexcaliber_base_iCFgCFadjust$")
exp_col <- if (is.null(summ)) NA_character_ else pick_col(summ, "^test_gnomAD_allele_count_iCFgCFadjust$")
if (!is.null(summ) && is.na(p_col)) {
  warning("No test_P_rvexcaliber_base_iCFgCFadjust column in ", basename(summ_file),
          "; burden_test_p will be blank. Columns are: ", paste(names(summ), collapse = ", "))
}

# ---- Per-gene results --------------------------------------------------------------------------------------------------
one_gene <- function(g) {
  in_obs <- g %in% obs_s$Gene
  in_gno <- g %in% gno_s$Gene

  observed <- if (in_obs) obs_s[Gene == g, total]   else 0
  carriers <- if (in_obs) obs_s[Gene == g, nonzero] else 0
  summed_af <- if (in_gno) gno_s[Gene == g, perperson] / 2 else NA_real_

  has_af   <- !is.na(summed_af) && summed_af > 0
  expected <- if (has_af) 2 * summed_af * n_samples else NA_real_

  n_ge1    <- if (has_af) ceiling(1 / (2 * summed_af)) else NA_real_
  n_filt   <- if (has_af) ceiling(allele_filt / (2 * summed_af)) else NA_real_

  ratio  <- NA_real_
  pois_p <- NA_real_; pois_lo <- NA_real_; pois_hi <- NA_real_
  binom_p <- NA_real_; binom_lo <- NA_real_; binom_hi <- NA_real_
  if (has_af) {
    k      <- round(observed)
    n_chr  <- 2 * n_samples
    ratio  <- observed / expected

    # Poisson: count ~ Poisson(expected); ratio CI = exact (Garwood) CI for the rate ratio
    pois_p  <- stats::ppois(k - 1, expected, lower.tail = FALSE)
    pt      <- stats::poisson.test(k, T = expected)
    pois_lo <- pt$conf.int[1]; pois_hi <- pt$conf.int[2]

    # Binomial: count ~ Binomial(2 x n_samples chromosomes, summed_af);
    # ratio CI = exact (Clopper-Pearson) CI for the allele frequency / summed_af
    binom_p  <- stats::pbinom(k - 1, size = n_chr, prob = summed_af, lower.tail = FALSE)
    bt       <- stats::binom.test(k, n = n_chr, p = summed_af)
    binom_lo <- bt$conf.int[1] / summed_af; binom_hi <- bt$conf.int[2] / summed_af
  }

  tested    <- !is.null(summ) && g %in% summ$Gene
  passed_af <- !is.null(summ_af) && g %in% summ_af$Gene
  rvx_p     <- if (tested && !is.na(p_col))   summ[Gene == g][[p_col]][1]   else NA_real_
  rvx_exp   <- if (tested && !is.na(exp_col)) summ[Gene == g][[exp_col]][1] else NA_real_

  status <- "tested, passed allele filter"
  if (!passed_af) status <- "tested, failed allele filter"
  if (!tested)    status <- "not tested"
  if (!tested && has_af && expected < 1)  status <- "not tested: raw expected < 1"
  if (!tested && observed < 1)            status <- "not tested: observed < 1"
  if (!tested && !has_af)                 status <- "not tested: no qualifying gnomAD variants"
  if (is.null(summ))                      status <- "unknown (SummaryAssociations file missing)"

  data.table::data.table(
    Gene                        = g,
    n_samples                   = n_samples,
    observed_alleles            = observed,
    carriers                    = carriers,
    summed_gnomAD_AF            = signif(summed_af, 4),
    expected_in_cohort          = round(expected, 3),
    n_for_expected_ge1          = n_ge1,
    allele_filt                 = allele_filt,
    n_for_allele_filt_approx    = n_filt,
    ratio_obs_exp               = round(ratio, 2),
    poisson_ratio_ci_low        = round(pois_lo, 2),
    poisson_ratio_ci_high       = round(pois_hi, 2),
    poisson_p_one_sided         = signif(pois_p, 3),
    binom_ratio_ci_low          = round(binom_lo, 2),
    binom_ratio_ci_high         = round(binom_hi, 2),
    binom_p_one_sided           = signif(binom_p, 3),
    rvx_status                  = status,
    rvx_expected_iCFgCFadjust   = rvx_exp,
    burden_test_p               = rvx_p
  )
}

res <- data.table::rbindlist(lapply(genes, one_gene))

# ---- Output columns, in order (edit to change) ------------------------------------------------------------------------
output_columns <- c(
  "Gene", "n_samples", "observed_alleles", "carriers", "summed_gnomAD_AF", "expected_in_cohort",
  "n_for_expected_ge1", "allele_filt", "n_for_allele_filt_approx",
  "ratio_obs_exp",
  "poisson_ratio_ci_low", "poisson_ratio_ci_high", "poisson_p_one_sided",
  "binom_ratio_ci_low", "binom_ratio_ci_high", "binom_p_one_sided",
  "rvx_status", "rvx_expected_iCFgCFadjust", "burden_test_p"
)
res <- res[, intersect(output_columns, names(res)), with = FALSE]

# RV-EXCALIBER result columns are blank (not NA) for genes it did not test
for (col in intersect(c("rvx_expected_iCFgCFadjust", "burden_test_p"), names(res))) {
  v <- res[[col]]
  data.table::set(res, j = col,
                  value = vapply(v, function(x) if (is.na(x)) "" else format(signif(as.numeric(x), 4)), character(1)))
}

data.table::fwrite(res, out_file, sep = "\t", na = "NA")

cat("run_dir:     ", run_dir, "\n")
cat("filt:        ", filt, "\n")
cat("n_samples:   ", n_samples, if (is.null(n_samples_a)) "(from burden matrix)" else "(from --n_samples)", "\n")
cat("allele_filt: ", allele_filt, "(", allele_filt_source, ")\n")
cat("poisson_p and binom_p are exploratory:raw gnomAD expected, no iCF/gCF calibration, no multiple-testing correction.\n\n")
print(res, row.names = FALSE)
cat("\nWritten:", out_file, "\n")

