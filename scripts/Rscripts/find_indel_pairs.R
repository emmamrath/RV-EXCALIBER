#!/usr/bin/env Rscript
#=======================================================================================================================
# find_indel_pairs.R
#
# Finds suspicious deletion + insertion pairs among QUALIFYING variants of an RV-EXCALIBER run: a deletion and an
# insertion of the same length, in the same gene, a few bases apart. Together they cause no net frameshift, so they are
# probably one complex/block substitution that was split into two "frameshift" calls.
#
# For the internal cohort it also counts carriers from <ds>_preprocessed_indels.raw: if (nearly) the same samples carry
# both members of a pair, the pair is almost certainly one event on one haplotype.
#
# Usage:
#   Rscript find_indel_pairs.R <run_dir> <ds> <filt> [max_dist]
#     max_dist : maximum distance in bp between the two indels (default 20)
#
# Output (in run_dir):
#   indel_pairs_internal_<filt>.tsv
#   indel_pairs_gnomAD_<filt>.tsv
#
# Variant IDs are the RV-EXCALIBER abbreviated IDs: chr:pos:D:<len> or chr:pos:I:<len> (rename_ID in the internal
# shell script), optionally with a _var_<n> suffix when two indels share chr:pos:type:len.
#=======================================================================================================================

options(width = 260, error = function() { traceback(2); quit(status = 1, save = "no") })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript find_indel_pairs.R <run_dir> <ds> <filt> [max_dist]")
run_dir  <- args[1]
ds       <- args[2]
filt     <- args[3]
max_dist <- if (length(args) >= 4) as.integer(args[4]) else 20L

in_run <- function(f) file.path(run_dir, f)

#-----------------------------------------------------------------------------------------------------------------------
# Read a variant list and keep its indels
#-----------------------------------------------------------------------------------------------------------------------

read_indels <- function(file) {
  vl <- data.table::fread(file, header = FALSE, sep = " ", fill = TRUE)
  vl <- unique(vl[, .(ID = V1, Gene = V4)])
  parts <- data.table::tstrsplit(vl$ID, ":", fixed = TRUE)
  a <- parts[[3]]; b <- sub("_var_.*$", "", parts[[4]])
  abbreviated <- a %in% c("D", "I")
  # abbreviated IDs (internal, after rename_ID): chr:pos:D|I:len
  # full IDs (gnomAD list): chr:pos:ref:alt -> classify by allele lengths
  type <- ifelse(abbreviated, a,
                 ifelse(nchar(a) > nchar(b), "D", ifelse(nchar(a) < nchar(b), "I", "S")))
  len  <- ifelse(abbreviated, suppressWarnings(as.integer(b)), abs(nchar(a) - nchar(b)))
  vl[, `:=`(Chr  = sub("^chr", "", parts[[1]]),
            Pos  = suppressWarnings(as.integer(parts[[2]])),
            Type = type,
            Len  = as.integer(len))]
  vl[Type %in% c("D", "I") & !is.na(Pos) & !is.na(Len) & Len > 0]
}

# Map abbreviated IDs (chr:pos:D|I:len[_var_n]) back to the full IDs (chr:pos:ref:alt) used in the .raw file, by
# repeating rename_ID on the .frq SNP column (same order as the .bim that rename_ID processed)
abbrev_map <- function(frq_file) {
  full  <- data.table::fread(frq_file, select = "SNP")$SNP
  p     <- data.table::tstrsplit(full, ":", fixed = TRUE)
  ref   <- p[[3]]; alt <- p[[4]]
  d     <- nchar(alt) - nchar(ref)
  short <- ifelse(d > 0, paste0(p[[1]], ":", p[[2]], ":I:", d),
           ifelse(d < 0, paste0(p[[1]], ":", p[[2]], ":D:", -d),
                         paste0(p[[1]], ":", p[[2]], ":", ref, ":", alt)))
  n_seen <- stats::ave(seq_along(short), short, FUN = seq_along) - 1L
  short  <- ifelse(n_seen > 0, paste0(short, "_var_", n_seen), short)
  stats::setNames(full, short)
}

#-----------------------------------------------------------------------------------------------------------------------
# Pair each deletion with insertions of the same length, same gene and chromosome, within max_dist bp
#-----------------------------------------------------------------------------------------------------------------------

find_pairs <- function(indels) {
  dels <- indels[Type == "D", .(Gene, Chr, Len, del_ID = ID, del_pos = Pos)]
  ins  <- indels[Type == "I", .(Gene, Chr, Len, ins_ID = ID, ins_pos = Pos)]
  pairs <- merge(dels, ins, by = c("Gene", "Chr", "Len"), allow.cartesian = TRUE)
  pairs[, distance := abs(ins_pos - del_pos)]
  pairs <- pairs[distance <= max_dist]
  pairs[, frameshift_len := (Len %% 3) != 0]
  data.table::setorder(pairs, Chr, del_pos, ins_pos)
  pairs[]
}

#-----------------------------------------------------------------------------------------------------------------------
# Internal cohort
#-----------------------------------------------------------------------------------------------------------------------

int_indels <- read_indels(in_run(paste0(ds, "_variant_list_extracted_", filt, ".txt.gz")))
int_pairs  <- find_pairs(int_indels)

raw_file <- in_run(paste0(ds, "_preprocessed_indels.raw"))
frq_file <- in_run(paste0(ds, "_preprocessed.frq"))
has_raw  <- file.exists(raw_file) && file.exists(frq_file)

if (has_raw && nrow(int_pairs) > 0) {
  raw <- data.table::fread(raw_file)
  geno_cols <- names(raw)[7:ncol(raw)]
  geno_ids  <- sub("_[^_]+$", "", geno_cols)   # plink --recode A names columns <full ID>_<counted allele>
  col_of    <- stats::setNames(geno_cols, geno_ids)
  full_of   <- abbrev_map(frq_file)

  int_pairs[, `:=`(del_full = unname(full_of[del_ID]), ins_full = unname(full_of[ins_ID]))]
  n_unmapped <- sum(is.na(int_pairs$del_full) | is.na(int_pairs$ins_full))
  if (n_unmapped > 0) cat("Warning:", n_unmapped, "pairs have an ID not found in", frq_file, "\n")

  carriers <- function(id) {
    col <- col_of[full_of[id]]
    if (is.na(col)) return(rep(NA, nrow(raw)))
    raw[[col]] > 0
  }

  int_pairs[, c("carriers_del", "carriers_ins", "carriers_both") := {
    cd <- integer(.N); ci <- integer(.N); cb <- integer(.N)
    for (k in seq_len(.N)) {
      d <- carriers(del_ID[k]); i <- carriers(ins_ID[k])
      cd[k] <- if (all(is.na(d))) NA_integer_ else sum(d, na.rm = TRUE)
      ci[k] <- if (all(is.na(i))) NA_integer_ else sum(i, na.rm = TRUE)
      cb[k] <- if (all(is.na(d)) || all(is.na(i))) NA_integer_ else sum(d & i, na.rm = TRUE)
    }
    list(cd, ci, cb)
  }]
} else if (!has_raw) {
  cat("Note:", raw_file, "or", frq_file, "not found; carrier counts not computed\n")
}

out_int <- in_run(paste0("indel_pairs_internal_", filt, ".tsv"))
data.table::fwrite(int_pairs, out_int, sep = "\t")

#-----------------------------------------------------------------------------------------------------------------------
# gnomAD controls (no genotypes, pairs only)
#-----------------------------------------------------------------------------------------------------------------------

gno_indels <- read_indels(in_run(paste0("gnomAD_variant_list_extracted_", filt, ".txt.gz")))
gno_pairs  <- find_pairs(gno_indels)
out_gno    <- in_run(paste0("indel_pairs_gnomAD_", filt, ".tsv"))
data.table::fwrite(gno_pairs, out_gno, sep = "\t")

#-----------------------------------------------------------------------------------------------------------------------
# Summary
#-----------------------------------------------------------------------------------------------------------------------

cat("\nQualifying indels: internal =", nrow(int_indels), "| gnomAD =", nrow(gno_indels), "\n")
cat("Same-length del+ins pairs within", max_dist, "bp:\n")
cat("  internal:", nrow(int_pairs), "pairs in", data.table::uniqueN(int_pairs$Gene), "genes\n")
cat("  gnomAD  :", nrow(gno_pairs), "pairs in", data.table::uniqueN(gno_pairs$Gene), "genes\n")

if (nrow(int_pairs) > 0) {
  cat("\nInternal pairs:\n")
  print(int_pairs)
  if ("carriers_both" %in% names(int_pairs)) {
    co <- int_pairs[!is.na(carriers_both) & carriers_both > 0 &
                    carriers_both >= 0.8 * pmin(carriers_del, carriers_ins)]
    cat("\nPairs where >= 80% of carriers of the rarer member carry both (likely one split event):", nrow(co), "\n")
  }
}
cat("\nWritten:", out_int, "\n        ", out_gno, "\n")

