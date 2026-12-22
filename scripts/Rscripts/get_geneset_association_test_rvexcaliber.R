#!/usr/bin/env Rscript
#=======================================================================================================================
# Title: get_geneset_association_test_rvexcaliber.R
#
# Gene-set rare variant burden test (fork addition).
#
# Run AFTER the per-gene pipeline (get_SummaryAssociations_iCF_gCF_rvexcaliber.clean.sh) has finished in <outdir>.
# It re-uses the per-gene, per-sample matrices that the pipeline already wrote, so no calibration is redone:
#   observed   rvexcaliber_testing_<study>_RVBurdenMatrix_pruned_<filt>_rvexcaliber_base.txt[.gz]
#   iCF        rvexcaliber_gnomAD_RVBurdenMatrix_pruned_<study>_<filt>_iCFadjust_rvexcaliber_base.txt[.gz]
#   iCF + gCF  rvexcaliber_gnomAD_RVBurdenMatrix_pruned_<filt>_iCFgCFadjust_rvexcaliber_base.txt[.gz]
# where <filt> = <MAF>_<MCAP>_<eth>_<coverage>, e.g. 0.001_0.5_nfe_rcc.
# All matrices have one row per gene (first column "Gene") and one column per sample.
#
# The test for a gene set S is the per-gene RV-EXCALIBER test applied to set totals. For each sample i:
#   O_i = sum over genes g in S of observed qualifying alleles
#   E_i = sum over genes g in S of adjusted expected alleles (iCF+gCF by default)
#   delta_i = O_i - E_i
#   z = mean(delta) / (sd(delta) / sqrt(n_samples)),  p_rvexcaliber = 1 - pnorm(z)   (one-sided, excess burden)
# Summing within a sample before testing means a sample carrying variants in two genes of the set counts once per
# allele, exactly as the per-gene matrices count them.
#
# Also reported, because sets can be sparse (few carriers), where the z-test is approximate:
#   p_poisson = exact one-sided Poisson P(X >= sum O | mean = sum E)   (same adjusted expected count)
#
# Genes in a set that are not in the tested (pruned) matrices:
#   - "untested": present in the raw burden matrices but dropped by the iCF step (raw observed < 1 or raw expected
#     < 1, e.g. small genes). By default (--include_untested=yes) they are added to the test, because leaving them
#     out biases a set upwards: genes with 0 observed alleles are exactly the ones the iCF step drops, so excluding
#     them removes deficits from the set. They are added using the raw counts and the existing calibration, with
#     nothing recalculated:
#       observed = raw case matrix
#       expected = raw gnomAD expected x the sample's iCF (recovered exactly from the pruned matrices)
#                  x the gCF of the bin the gene would have been in (--untested_gCF=bin, the default).
#     The gCF bin of a gene is set by its values in the RANKING dataset (expected-count quintile, then P-value
#     decile within the quintile), so a dropped gene that is in the ranking dataset is placed between the tested
#     genes' bin boundaries and given that bin's existing gCF. Genes not in the ranking dataset get gCF = 1.
#     --untested_gCF=1 gives every untested gene gCF = 1 (useful as a sensitivity check).
#     With --include_untested=no they are left out of the test and listed.
#     Untested genes failed the iCF filter, which selects for low observed counts, so with the tested genes' iCF and
#     gCF they have fewer observed than expected alleles as a group, biasing sets towards a deficit.
#     --untested_calibration=quintile scales their expected counts so that, within each ranking-dataset quintile (plus
#     one group for genes not in the ranking dataset), untested genes have observed = expected overall; "global" uses
#     one factor for all untested genes; "none" (default) leaves them unscaled. Genes matched by --exclude_genes are
#     left out of the calculation. The factors are written to the log and to the uCF_used column of the genes table.
#   - "absent": not in the raw matrices at all (no qualifying variants in gnomAD controls or cases, or a gene symbol
#     that does not match). A warning is printed and they are listed.
#
# Usage:
#   Rscript get_geneset_association_test_rvexcaliber.R \
#     --outdir=DIR --study=STUDY --filt=MAF_MCAP_eth_coverage --genesets=FILE \
#     [--adjust=iCFgCFadjust|iCFadjust] [--include_untested=yes|no] [--untested_gCF=bin|1]
#     [--untested_calibration=none|quintile|global] [--exclude_genes=FILE[,FILE]] [--ranking=FILE]
#     [--min_genes=1] [--out_prefix=PREFIX]
#
#   --outdir            RV-EXCALIBER output directory of the per-gene run
#   --study             internal testing dataset name used in that run (the <study> in the file names)
#   --filt              <MAF>_<MCAP>_<eth>_<coverage>, e.g. 0.001_0.5_nfe_rcc
#   --genesets          gene set file, one of
#                         - one line per set, tab-separated, with a header that has a "genes" column holding
#                           "|"-separated genes; the set name is the "set_name" column if there is one, else the
#                           first column; other columns are ignored. e.g. (from make_reactome_genesets.sh):
#                             reactome_id<TAB>reactome_name<TAB>n_genes<TAB>genes
#                             R-HSA-164843<TAB>2-LTR circle formation<TAB>5<TAB>BANF1|LIG4|XRCC4|XRCC5|XRCC6
#                         - two tab-separated columns per line: set_name<TAB>gene  (header line optional,
#                           skipped if it is "set_name<TAB>gene" or starts with #), or
#                         - GMT (file name ends .gmt): set_name<TAB>description<TAB>gene1<TAB>gene2...
#   --adjust            expected counts to use: iCFgCFadjust (default, as the per-gene final results) or iCFadjust
#   --include_untested  yes (default) or no, see above
#   --untested_gCF      bin (default) or 1: gCF for untested genes added with --include_untested=yes and
#                       --adjust=iCFgCFadjust (with --adjust=iCFadjust no gCF is used for any gene)
#   --untested_calibration  none (default), quintile or global: calibration of untested genes' expected counts, see above
#   --exclude_genes     comma-separated files of gene patterns (full-match regex, one per line, optional tab and reason,
#                       # comments) removed from every gene set before testing (status "excluded")
#   --ranking           ranking SummaryAssociations file used for the per-gene gCF step (the 10th argument of
#                       get_gCF_association_test_rvexcaliber.R). Default: the MIGen file in default_ranking_dataset/
#                       of this repository. Must be the same file the per-gene run used, or the bins will differ.
#   --min_genes         sets with fewer usable genes than this are reported but not tested (default 1)
#   --out_prefix        default rvexcaliber_testing_<study>_GeneSet
#
# Outputs (in --outdir):
#   <out_prefix>Associations_<filt>_<adjust>_rvexcaliber_base.txt   one row per gene set
#   <out_prefix>Genes_<filt>_<adjust>_rvexcaliber_base.txt          one row per gene set x gene: status, counts,
#                                                                    the gCF used and where it came from, and uCF_used
#=======================================================================================================================

suppressMessages(library(data.table))
suppressMessages(library(dplyr))   # dplyr::ntile, to reproduce the gCF bins exactly as the gCF step made them


# ---- Arguments -------------------------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[1])
}

outdir           <- get_arg("outdir")
study            <- get_arg("study")
filt             <- get_arg("filt")
genesets_file    <- get_arg("genesets")
adjust_type      <- get_arg("adjust", "iCFgCFadjust")
include_untested <- tolower(get_arg("include_untested", "yes")) %in% c("yes", "y", "true", "1")
untested_gcf     <- tolower(get_arg("untested_gCF", "bin"))
untested_cal     <- tolower(get_arg("untested_calibration", "none"))
min_genes        <- as.integer(get_arg("min_genes", "1"))
out_prefix       <- get_arg("out_prefix", NULL)
exclude_files    <- get_arg("exclude_genes", NULL)

# Default ranking file: default_ranking_dataset/ of the repository this script is in
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
repo_dir <- if (is.na(script_path)) NA_character_ else normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = FALSE)
ranking_file <- get_arg(
  "ranking",
  file.path(repo_dir, "default_ranking_dataset",
            "rvexcaliber_ranking_MIGen_exome_controls_0.001_0.025_nfe_high_coverage_coding_iCFadjust_rvexcaliber_base.txt")
)
if (!untested_gcf %in% c("bin", "1")) stop("--untested_gCF must be bin or 1")
if (!untested_cal %in% c("none", "quintile", "global")) stop("--untested_calibration must be none, quintile or global")

if (is.null(outdir) || is.null(study) || is.null(filt) || is.null(genesets_file)) {
  stop("Usage: Rscript get_geneset_association_test_rvexcaliber.R --outdir=DIR --study=STUDY ",
       "--filt=MAF_MCAP_eth_coverage --genesets=FILE [--adjust=iCFgCFadjust|iCFadjust] ",
       "[--include_untested=yes|no] [--untested_gCF=bin|1] [--untested_calibration=none|quintile|global] ",
       "[--exclude_genes=FILE[,FILE]] [--ranking=FILE] [--min_genes=1] [--out_prefix=PREFIX]")
}

if (!adjust_type %in% c("iCFgCFadjust", "iCFadjust")) stop("--adjust must be iCFgCFadjust or iCFadjust")
if (is.null(out_prefix)) out_prefix <- paste0("rvexcaliber_testing_", study, "_GeneSet")
assoc_mod <- "rvexcaliber_base"

# --exclude_genes patterns, read here because the untested-gene calibration also needs them.
# Same file format as filter_geneset_artefacts_rvexcaliber.R: one pattern per line, matched against the whole
# gene symbol, optionally followed by a tab and a reason; # starts a comment.
ex_regex <- NULL
if (!is.null(exclude_files)) {
  ex_patterns <- unlist(lapply(strsplit(exclude_files, ",", fixed = TRUE)[[1]], function(f) {
    if (!file.exists(f)) stop("Exclude-genes file not found: ", f)
    x <- sub("\r$", "", readLines(f, warn = FALSE))
    x <- trimws(sub("\t.*$", "", sub("#.*$", "", x)))
    x[nzchar(x)]
  }))
  ex_regex <- paste0("^(", paste(unique(ex_patterns), collapse = "|"), ")$")
}

setwd(outdir)


# ---- Functions -------------------------------------------------------------------------------------------------------

# First existing file among the name with and without .gz
find_file <- function(name) {
  hit <- c(name, paste0(name, ".gz"))
  hit <- hit[file.exists(hit)]
  if (length(hit) == 0) NA_character_ else hit[1]
}

# Read a burden matrix with genes as rows into a numeric matrix [gene x sample]; any whitespace delimiter
read_gene_matrix <- function(path) {
  dt <- data.table::fread(path, header = TRUE)
  data.table::setnames(dt, 1, "Gene")
  m <- as.matrix(dt[, -1, with = FALSE])
  storage.mode(m) <- "numeric"
  rownames(m) <- dt$Gene
  m
}

# The per-gene test from get_iCF/gCF_association_test_rvexcaliber.R, unchanged
rvexcaliber_base <- function(p_list, obs_list) {
  delta_count_mean <- mean(obs_list - p_list)
  delta_count_sd   <- sd(obs_list - p_list)
  z_score <- delta_count_mean / (delta_count_sd / (sqrt(length(obs_list))))
  1 - pnorm(z_score)
}

# Read gene sets into a data.table with columns set_name, gene
read_genesets <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- sub("\r$", "", lines)
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
  is_gmt <- grepl("\\.gmt$", path, ignore.case = TRUE)
  header_fields <- tolower(trimws(strsplit(lines[1], "\t", fixed = TRUE)[[1]]))
  is_bar <- !is_gmt && "genes" %in% header_fields
  if (is_bar) {
    # One line per set, with a header; genes column holds "|"-separated genes.
    # Set name column: "set_name" if present, else the first column. Other columns (names, counts) are ignored.
    genes_col <- match("genes", header_fields)
    set_col   <- if ("set_name" %in% header_fields) match("set_name", header_fields) else 1L
    parts <- strsplit(lines[-1], "\t", fixed = TRUE)
    gs <- data.table::rbindlist(lapply(parts, function(p) {
      genes <- if (length(p) >= genes_col) strsplit(p[genes_col], "|", fixed = TRUE)[[1]] else character(0)
      if (length(genes) == 0) NULL else data.table::data.table(set_name = p[set_col], gene = genes)
    }))
  } else if (is_gmt) {
    parts <- strsplit(lines, "\t", fixed = TRUE)
    gs <- data.table::rbindlist(lapply(parts, function(p) {
      genes <- if (length(p) >= 3) p[3:length(p)] else character(0)
      if (length(genes) == 0) NULL else data.table::data.table(set_name = p[1], gene = genes)
    }))
  } else {
    parts <- strsplit(lines, "\t", fixed = TRUE)
    bad <- vapply(parts, length, integer(1)) < 2
    if (any(bad)) stop("Gene set file lines without a tab between set name and gene, e.g.: ", lines[which(bad)[1]])
    gs <- data.table::data.table(set_name = vapply(parts, `[`, "", 1), gene = vapply(parts, `[`, "", 2))
    header_row <- tolower(gs$set_name) == "set_name" & tolower(gs$gene) == "gene"
    gs <- gs[!header_row]
  }
  gs[, set_name := trimws(set_name)]
  gs[, gene := trimws(gene)]
  unique(gs[nzchar(set_name) & nzchar(gene)])
}


# ---- Input files -----------------------------------------------------------------------------------------------------
obs_pruned_file <- find_file(paste0("rvexcaliber_testing_", study, "_RVBurdenMatrix_pruned_", filt, "_", assoc_mod, ".txt"))
exp_icf_file    <- find_file(paste0("rvexcaliber_gnomAD_RVBurdenMatrix_pruned_", study, "_", filt, "_iCFadjust_", assoc_mod, ".txt"))
exp_icfgcf_file <- find_file(paste0("rvexcaliber_gnomAD_RVBurdenMatrix_pruned_", filt, "_iCFgCFadjust_", assoc_mod, ".txt"))
obs_raw_file    <- find_file(paste0(study, "_RVBurdenMatrix_", filt, ".txt"))
exp_raw_file    <- find_file(paste0("gnomAD_RVBurdenMatrix_", study, "_", filt, ".txt"))
gif_file        <- find_file(paste0("rvexcaliber_testing_", study, "_GenomicInflationFactor_allele_filter_", filt,
                                    "_iCFgCFadjust_", assoc_mod, ".txt"))

exp_file <- if (adjust_type == "iCFgCFadjust") exp_icfgcf_file else exp_icf_file
needed <- c(observed_pruned = obs_pruned_file, expected_adjusted = exp_file)
if (include_untested) {
  needed <- c(needed, expected_iCF = exp_icf_file, observed_raw = obs_raw_file, expected_raw = exp_raw_file)
}
if (any(is.na(needed))) {
  stop("Input matrices not found in ", outdir, ": ", paste(names(needed)[is.na(needed)], collapse = ", "),
       ". Check --study and --filt match the per-gene run.")
}

message("observed (pruned):  ", obs_pruned_file)
message("expected (", adjust_type, "): ", exp_file)


# ---- Read matrices ---------------------------------------------------------------------------------------------------
obs <- read_gene_matrix(obs_pruned_file)
expd <- read_gene_matrix(exp_file)

samples <- colnames(obs)
if (!setequal(samples, colnames(expd))) stop("Observed and expected matrices have different samples")
expd <- expd[, samples, drop = FALSE]
if (!setequal(rownames(obs), rownames(expd))) stop("Observed and expected matrices have different genes")
expd <- expd[rownames(obs), , drop = FALSE]
tested_genes <- rownames(obs)
message("tested genes: ", length(tested_genes), "  samples: ", length(samples))

obs_raw <- NULL; exp_raw <- NULL; icf_per_sample <- NULL
if (include_untested) {
  obs_raw <- read_gene_matrix(obs_raw_file)
  exp_raw <- read_gene_matrix(exp_raw_file)
  exp_icf <- read_gene_matrix(exp_icf_file)
  if (!all(samples %in% colnames(obs_raw)) || !all(samples %in% colnames(exp_raw)) || !all(samples %in% colnames(exp_icf))) {
    stop("Raw or iCF matrices do not contain all tested samples")
  }
  obs_raw <- obs_raw[, samples, drop = FALSE]
  exp_raw <- exp_raw[, samples, drop = FALSE]
  exp_icf <- exp_icf[, samples, drop = FALSE]
  # Per-sample iCF: the iCF step multiplied every gene's raw expected by the same per-sample factor
  common <- intersect(rownames(exp_icf), rownames(exp_raw))
  icf_per_sample <- colSums(exp_icf[common, , drop = FALSE]) / colSums(exp_raw[common, , drop = FALSE])
  message("include_untested=yes: per-sample iCF recovered (median ", signif(stats::median(icf_per_sample), 4), ")")
}


# ---- gCF for untested genes: the bin each would have been in -------------------------------------------------------
# The gCF step (get_gCF_association_test_rvexcaliber.R) merges the ranking file with the tested genes (merge() sorts
# by Gene), puts genes into 5 quintiles of ranking expected count with dplyr::ntile, then into 10 deciles of ranking
# P-value with dplyr::ntile within each quintile, and gives every gene in a bin the same gCF. Here the bins are rebuilt
# the same way, each tested gene's gCF is recovered from the saved matrices (iCF+gCF expected / iCF expected), and an
# untested gene in the ranking file is placed in the bin whose value range it falls into.

use_bin_gcf <- include_untested && adjust_type == "iCFgCFadjust" && untested_gcf == "bin"
gcf_untested <- numeric(0)          # named by gene
gcf_untested_source <- character(0) # named by gene
gcf_tested <- numeric(0)            # named by gene

# Position of x among increasing bin upper bounds: first bin whose upper bound is >= x, else the last bin
bin_of <- function(x, upper) {
  k <- which(x <= upper)[1]
  if (is.na(k)) length(upper) else k
}

if (use_bin_gcf) {
  if (is.na(ranking_file) || !file.exists(ranking_file)) {
    stop("Ranking file not found: ", ranking_file, ". Give the file the per-gene gCF step used with --ranking=FILE, ",
         "or use --untested_gCF=1.")
  }
  message("ranking file: ", ranking_file)
  rank <- utils::read.delim(ranking_file, header = TRUE, sep = "\t")[, 1:4]
  colnames(rank) <- c("Gene", "rank_allele_count", "rank_gnomAD_allele_count_iCFadjust", "rank_P_rvexcaliber_base_iCFadjust")

  tg <- intersect(tested_genes, rownames(exp_icf))
  gcf_tested <- rowSums(expd[tg, , drop = FALSE]) / rowSums(exp_icf[tg, , drop = FALSE])

  rt <- merge(rank, data.frame(Gene = tg, gCF = gcf_tested[tg]), by = "Gene")
  rt$q <- dplyr::ntile(rt$rank_gnomAD_allele_count_iCFadjust, 5)
  rt$d <- NA_integer_
  for (q in sort(unique(rt$q))) {
    idx <- which(rt$q == q)
    rt$d[idx] <- dplyr::ntile(rt$rank_P_rvexcaliber_base_iCFadjust[idx], 10)
  }
  rt$bin <- paste0(rt$q, ".", rt$d)

  # Check the rebuilt bins: every tested gene in a bin should have the same recovered gCF
  spread <- tapply(rt$gCF, rt$bin, function(v) diff(range(v)) / max(abs(mean(v)), 1e-12))
  n_bad_bins <- sum(spread > 1e-6, na.rm = TRUE)
  if (n_bad_bins > 0) {
    warning(n_bad_bins, " of ", length(spread), " rebuilt gCF bins contain genes with different gCFs, so the bins do ",
            "not match the per-gene run (different --ranking file?). Untested genes will still be placed, but ",
            "check, or use --untested_gCF=1.", call. = FALSE)
  } else {
    message("gCF bins rebuilt: ", length(spread), " bins, each with a single gCF, matching the per-gene run")
  }
  bin_gcf <- c(tapply(rt$gCF, rt$bin, stats::median))   # c() keeps names, drops the array dim

  q_upper <- tapply(rt$rank_gnomAD_allele_count_iCFadjust, rt$q, max)
  d_upper <- lapply(split(rt, rt$q), function(x) tapply(x$rank_P_rvexcaliber_base_iCFadjust, x$d, max))

  untested_genes <- setdiff(unique(c(rownames(obs_raw), rownames(exp_raw))), tested_genes)
  for (g in untested_genes) {
    r <- match(g, rank$Gene)
    in_rank <- !is.na(r) && !is.na(rank$rank_gnomAD_allele_count_iCFadjust[r]) &&
               !is.na(rank$rank_P_rvexcaliber_base_iCFadjust[r])
    if (in_rank) {
      q <- bin_of(rank$rank_gnomAD_allele_count_iCFadjust[r], q_upper)
      d <- bin_of(rank$rank_P_rvexcaliber_base_iCFadjust[r], d_upper[[as.character(q)]])
      b <- paste0(q, ".", d)
      gcf_untested[g] <- bin_gcf[[b]]
      gcf_untested_source[g] <- paste0("bin ", b)
    } else {
      gcf_untested[g] <- 1
      gcf_untested_source[g] <- "1 (not in ranking dataset)"
    }
  }
  message("untested genes given a bin gCF: ", sum(startsWith(gcf_untested_source, "bin")),
          "; gCF = 1 (not in ranking dataset): ", sum(!startsWith(gcf_untested_source, "bin")))
}

# gCF applied to an untested gene's expected count, and where it came from
untested_gcf_for <- function(g) {
  if (g %in% names(gcf_untested)) gcf_untested[[g]] else 1
}
gcf_source_for <- function(g, st) {
  src <- "none"
  if (adjust_type == "iCFadjust") src <- "none (iCFadjust)"
  if (adjust_type == "iCFgCFadjust" && st == "tested") src <- "per-gene run"
  if (adjust_type == "iCFgCFadjust" && st == "untested_added" && untested_gcf == "1") src <- "1 (--untested_gCF=1)"
  if (adjust_type == "iCFgCFadjust" && st == "untested_added" && g %in% names(gcf_untested_source)) {
    src <- gcf_untested_source[[g]]
  }
  src
}
# ---- Calibration of untested genes (--untested_calibration) ---------------------------------------------------------
# Factor per group = total observed / total expected (raw x iCF x gCF) over all untested genes in the group, excluding
# --exclude_genes matches. Applied to untested genes' expected counts, so each group has observed = expected overall,
# as the gCF does for tested genes.
ucf_group <- character(0)   # calibration group, named by gene
ucf       <- numeric(0)     # calibration factor, named by group
if (include_untested && untested_cal != "none") {
  ug <- setdiff(unique(c(rownames(obs_raw), rownames(exp_raw))), tested_genes)
  if (!is.null(ex_regex)) ug <- ug[!grepl(ex_regex, ug, perl = TRUE)]

  grp <- stats::setNames(rep("all untested genes", length(ug)), ug)
  if (untested_cal == "quintile") {
    src     <- unname(gcf_untested_source[ug])   # NA where no bin was assigned
    is_bin  <- !is.na(src) & startsWith(src, "bin ")
    not_bin <- !is.na(src) & !is_bin
    grp[is_bin]  <- paste0("quintile ", sub("^bin ([0-9]+)\\..*$", "\\1", src[is_bin]))
    grp[not_bin] <- "not in ranking dataset"
    if (!any(is_bin)) warning("--untested_calibration=quintile needs bin gCFs (--adjust=iCFgCFadjust and ",
                              "--untested_gCF=bin); using one factor for all untested genes", call. = FALSE)
  }

  o_g <- stats::setNames(numeric(length(ug)), ug)
  e_g <- stats::setNames(numeric(length(ug)), ug)
  in_o <- ug %in% rownames(obs_raw)
  in_e <- ug %in% rownames(exp_raw)
  o_g[in_o] <- rowSums(obs_raw[ug[in_o], , drop = FALSE])
  e_g[in_e] <- as.vector(exp_raw[ug[in_e], , drop = FALSE] %*% icf_per_sample) *
               vapply(ug[in_e], untested_gcf_for, numeric(1))

  o_k <- c(tapply(o_g, grp, sum))
  e_k <- c(tapply(e_g, grp, sum))
  ucf <- o_k / e_k
  ucf[!is.finite(ucf)] <- 1
  ucf_group <- grp

  for (k in sort(names(ucf))) {
    message("untested calibration, ", k, ": ", sum(grp == k), " genes, observed ", round(o_k[[k]]),
            ", expected ", signif(e_k[[k]], 5), ", factor ", signif(ucf[[k]], 4))
  }
}
untested_ucf_for <- function(g) if (g %in% names(ucf_group)) ucf[[ucf_group[[g]]]] else 1

allele_filt <- NA_real_
if (!is.na(gif_file)) {
  gif <- data.table::fread(gif_file)
  if ("allele_filt" %in% names(gif)) allele_filt <- as.numeric(gif$allele_filt[1])
}


# ---- Gene sets -------------------------------------------------------------------------------------------------------
gs <- read_genesets(genesets_file)
message("gene sets: ", data.table::uniqueN(gs$set_name), "  set-gene pairs: ", nrow(gs))

raw_genes <- unique(c(if (!is.null(obs_raw)) rownames(obs_raw), if (!is.null(exp_raw)) rownames(exp_raw)))

gs[, status := "absent"]
gs[gene %in% tested_genes, status := "tested"]
if (include_untested) gs[status == "absent" & gene %in% raw_genes, status := "untested_added"]
if (!include_untested) {
  # Without the raw matrices loaded, untested and absent genes cannot be told apart: read the gene names only
  obs_raw_names <- if (!is.na(obs_raw_file)) data.table::fread(obs_raw_file, select = 1, header = TRUE)[[1]] else character(0)
  exp_raw_names <- if (!is.na(exp_raw_file)) data.table::fread(exp_raw_file, select = 1, header = TRUE)[[1]] else character(0)
  gs[status == "absent" & gene %in% c(obs_raw_names, exp_raw_names), status := "untested_excluded"]
}

absent <- gs[status == "absent"]
if (nrow(absent) > 0) {
  warning(nrow(absent), " gene-set genes are not in the burden matrices at all (no qualifying variants, or the ",
          "symbol does not match): ",
          paste(utils::head(unique(paste0(absent$set_name, ":", absent$gene)), 30), collapse = ", "),
          if (nrow(absent) > 30) ", ..." else "", call. = FALSE)
}


# ---- Per-gene counts (for the genes table) and per-sample set totals -------------------------------------------------
gene_obs <- function(g, st) {
  if (st == "tested") obs[g, ] else if (st == "untested_added") {
    if (g %in% rownames(obs_raw)) obs_raw[g, ] else rep(0, length(samples))
  } else rep(NA_real_, length(samples))
}
gene_exp <- function(g, st) {
  if (st == "tested") expd[g, ] else if (st == "untested_added") {
    if (g %in% rownames(exp_raw)) exp_raw[g, ] * icf_per_sample * untested_gcf_for(g) * untested_ucf_for(g) else rep(0, length(samples))
  } else rep(NA_real_, length(samples))
}

gs[, `:=`(observed_alleles = NA_real_, expected_alleles = NA_real_, carriers = NA_integer_,
          gCF_used = NA_real_, gCF_source = NA_character_, uCF_used = NA_real_)]
for (r in seq_len(nrow(gs))) {
  g  <- gs$gene[r]
  st <- gs$status[r]
  if (st %in% c("tested", "untested_added")) {
    o <- gene_obs(g, st)
    e <- gene_exp(g, st)
    data.table::set(gs, r, "observed_alleles", sum(o))
    data.table::set(gs, r, "expected_alleles", sum(e))
    data.table::set(gs, r, "carriers", as.integer(sum(o > 0)))
    data.table::set(gs, r, "gCF_source", gcf_source_for(g, st))
    gcf_val <- NA_real_
    if (st == "tested" && g %in% names(gcf_tested)) gcf_val <- gcf_tested[[g]]
    if (st == "untested_added" && adjust_type == "iCFgCFadjust") gcf_val <- untested_gcf_for(g)
    data.table::set(gs, r, "gCF_used", gcf_val)
    if (st == "untested_added") data.table::set(gs, r, "uCF_used", untested_ucf_for(g))
  }
}

# Genes matching --exclude_genes are removed from every gene set before testing (status "excluded").
if (!is.null(ex_regex)) {
  gs[grepl(ex_regex, gene, perl = TRUE), status := "excluded"]
  message("genes excluded from gene sets by --exclude_genes: ", data.table::uniqueN(gs[status == "excluded", gene]),
          " (", nrow(gs[status == "excluded"]), " set-gene pairs)")
}

test_one_set <- function(set) {
  rows   <- gs[set_name == set]
  use    <- rows[status %in% c("tested", "untested_added")]
  n_used <- nrow(use)

  O <- NA_real_; E <- NA_real_; ratio <- NA_real_; n_carriers <- NA_integer_
  passes <- NA; p_rvx <- NA_real_; p_pois <- NA_real_

  run_test <- n_used >= max(1, min_genes)
  if (run_test) {
    # Per-sample set totals: add up the genes' per-sample vectors
    O_i <- Reduce(`+`, lapply(seq_len(n_used), function(k) gene_obs(use$gene[k], use$status[k])))
    E_i <- Reduce(`+`, lapply(seq_len(n_used), function(k) gene_exp(use$gene[k], use$status[k])))
    O <- sum(O_i)
    E <- sum(E_i)
    if (E > 0) ratio <- O / E
    n_carriers <- as.integer(sum(O_i > 0))
    if (!is.na(allele_filt)) passes <- E >= allele_filt
    if (isTRUE(stats::sd(O_i - E_i) > 0)) p_rvx <- rvexcaliber_base(E_i, O_i)
    if (E > 0) p_pois <- stats::ppois(round(O) - 1, E, lower.tail = FALSE)
  }

  data.table::data.table(
    set_name                  = set,
    n_genes_in_set            = nrow(rows),
    n_genes_tested            = sum(rows$status == "tested"),
    n_genes_untested_added    = sum(rows$status == "untested_added"),
    n_genes_untested_excluded = sum(rows$status == "untested_excluded"),
    n_genes_absent            = sum(rows$status == "absent"),
    n_genes_excluded          = sum(rows$status == "excluded"),
    n_samples                 = length(samples),
    observed_alleles          = O,
    expected_alleles          = E,
    ratio_obs_exp             = ratio,
    carriers                  = n_carriers,
    passes_allele_filt        = passes,
    p_rvexcaliber             = p_rvx,
    p_poisson                 = p_pois,
    genes_untested_excluded   = paste(rows[status == "untested_excluded", gene], collapse = ","),
    genes_absent              = paste(rows[status == "absent", gene], collapse = ",")
  )
}

results <- data.table::rbindlist(lapply(unique(gs$set_name), test_one_set))
results[, p_rvexcaliber_BH := stats::p.adjust(p_rvexcaliber, method = "BH")]
results[, p_poisson_BH     := stats::p.adjust(p_poisson, method = "BH")]
data.table::setorder(results, p_rvexcaliber, na.last = TRUE)
data.table::setcolorder(results, c(setdiff(names(results), c("genes_untested_excluded", "genes_absent")),
                                   "genes_untested_excluded", "genes_absent"))

# ---- Write -----------------------------------------------------------------------------------------------------------
suffix     <- paste0(filt, "_", adjust_type, "_", assoc_mod, ".txt")
assoc_out  <- paste0(out_prefix, "Associations_", suffix)
genes_out  <- paste0(out_prefix, "Genes_", suffix)

data.table::fwrite(results, assoc_out, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(gs[order(set_name, status, gene)], genes_out, sep = "\t", na = "NA", quote = FALSE)

message("allele filter threshold (set expected count): ", if (is.na(allele_filt)) "not found" else allele_filt)
message("include_untested: ", if (include_untested) "yes" else "no",
        if (include_untested && adjust_type == "iCFgCFadjust") paste0("  untested_gCF: ", untested_gcf) else "")
message("untested_calibration: ", untested_cal)
message("written: ", normalizePath(assoc_out))
message("written: ", normalizePath(genes_out))

# FIN

