#!/usr/bin/env Rscript
#=======================================================================================================================
# list_gene_case_variants.R
#
# For a list of genes, lists every QUALIFYING variant in the burden test that at least one case carries, one row per
# (gene, variant, carrier), with an IGV locus, so the reads can be checked in the BAMs.
#
# Qualifying variants come from <ds>_variant_list_extracted_<filt>.txt.gz (the variants the burden test scored).
# Genotypes come from the input plink files (<bfile>.bed/.bim/.fam), because <ds>_preprocessed.* is deleted at the
# end of the internal RV-EXCALIBER script. Annotation (Func, ExonicFunc, gnomAD AF, pathogenic_missense) comes from
# <ds>_pruned_annotation_for_R_input_<coverage>.tract.txt.gz.
#
# Usage:
#   Rscript list_gene_case_variants.R <run_dir> <ds> <filt> <bfile> <genes_file> [out_file] [plink]
#     run_dir    : RV-EXCALIBER output directory
#     ds         : file prefix of the RV-EXCALIBER outputs in run_dir, e.g. ccvANDmpvardb.PASS.DPge10.rmv5dupls
#     filt       : e.g. 0.001_0.5_nfe90_amr7_eas3_rcc (the last field is the coverage, e.g. rcc)
#     bfile      : input plink files as path + prefix, without extension (as for plink --bfile), i.e. <indir>/<name>
#                  from the internal RunJob. Can differ from ds, e.g. when the run's output files were renamed.
#     genes_file : one gene per line; lines starting with # are ignored
#     out_file   : default <run_dir>/case_variants_for_IGV_<filt>.tsv
#     plink      : plink 1.9 executable, default "plink" (module load plink first)
#
# Coordinates are hg19 (the build the plink data and annotation use). If the BAMs are on another build, lift the
# positions over first.
#=======================================================================================================================

options(width = 200, error = function() { traceback(2); quit(status = 1, save = "no") })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: Rscript list_gene_case_variants.R <run_dir> <ds> <filt> <bfile> <genes_file> [out_file] [plink]")
run_dir    <- args[1]
ds         <- args[2]
filt       <- args[3]
bfile      <- args[4]
genes_file <- args[5]
out_file   <- if (length(args) >= 6) args[6] else file.path(run_dir, paste0("case_variants_for_IGV_", filt, ".tsv"))
plink      <- if (length(args) >= 7) args[7] else "plink"

coverage <- sub("^.*_", "", filt)
in_run   <- function(f) file.path(run_dir, f)
igv_pad  <- 20L   # bases either side of the variant in the IGV locus

#-----------------------------------------------------------------------------------------------------------------------
# Genes
#-----------------------------------------------------------------------------------------------------------------------

genes <- trimws(readLines(genes_file))
genes <- unique(genes[genes != "" & !startsWith(genes, "#")])
cat("Genes requested:", length(genes), "\n")

#-----------------------------------------------------------------------------------------------------------------------
# Qualifying variants in those genes (abbreviated IDs: chr:pos:D|I:len[_var_n] for indels, chr:pos:ref:alt for SNVs)
#-----------------------------------------------------------------------------------------------------------------------

vl <- data.table::fread(in_run(paste0(ds, "_variant_list_extracted_", filt, ".txt.gz")),
                        header = FALSE, sep = " ", fill = TRUE)
vl <- unique(vl[, .(short_ID = V1, Gene = V4)])
vl <- vl[Gene %in% genes]
cat("Qualifying variants in those genes:", data.table::uniqueN(vl$short_ID), "\n")
missing_genes <- setdiff(genes, vl$Gene)
if (length(missing_genes) > 0) cat("Genes with no qualifying variants:", paste(missing_genes, collapse = ", "), "\n")
if (nrow(vl) == 0) stop("No qualifying variants for the requested genes")

#-----------------------------------------------------------------------------------------------------------------------
# Map abbreviated IDs to full IDs (chr:pos:ref:alt), repeating rename_ID on the .frq SNP column (same order as the .bim
# that rename_ID processed)
#-----------------------------------------------------------------------------------------------------------------------

full  <- data.table::fread(in_run(paste0(ds, "_preprocessed.frq")), select = "SNP")$SNP
p     <- data.table::tstrsplit(full, ":", fixed = TRUE)
d     <- nchar(p[[4]]) - nchar(p[[3]])
short <- ifelse(d > 0, paste0(p[[1]], ":", p[[2]], ":I:", d),
         ifelse(d < 0, paste0(p[[1]], ":", p[[2]], ":D:", -d),
                       paste0(p[[1]], ":", p[[2]], ":", p[[3]], ":", p[[4]])))
n_seen <- stats::ave(seq_along(short), short, FUN = seq_along) - 1L
short  <- ifelse(n_seen > 0, paste0(short, "_var_", n_seen), short)
full_of <- stats::setNames(full, short)

vl[, variant := unname(full_of[short_ID])]
if (anyNA(vl$variant)) {
  cat("Warning: no full ID for", sum(is.na(vl$variant)), "variants; they are skipped:\n")
  print(vl[is.na(variant)])
  vl <- vl[!is.na(variant)]
}

#-----------------------------------------------------------------------------------------------------------------------
# Genotypes from the input plink files, with the .bim IDs rebuilt as chr:pos:ref:alt (as convert_bim does)
#-----------------------------------------------------------------------------------------------------------------------

tmp <- tempfile("case_variants_")
dir.create(tmp)
for (ext in c(".bed", ".bim", ".fam")) {
  if (!file.exists(paste0(bfile, ext))) stop("Input plink file not found: ", paste0(bfile, ext))
}
bim <- data.table::fread(paste0(bfile, ".bim"), header = FALSE)
bim[, V2 := paste0(V1, ":", V4, ":", V6, ":", V5)]
data.table::fwrite(bim, file.path(tmp, "re.bim"), sep = "\t", col.names = FALSE)
writeLines(unique(vl$variant), file.path(tmp, "extract.txt"))

status <- system2(plink, c("--noweb", "--silent",
                           "--bed", paste0(bfile, ".bed"),
                           "--bim", file.path(tmp, "re.bim"),
                           "--fam", paste0(bfile, ".fam"),
                           "--extract", file.path(tmp, "extract.txt"),
                           "--keep-allele-order", "--recode", "A",
                           "--out", file.path(tmp, "geno")))
if (status != 0) stop("plink failed (exit status ", status, ")")

raw <- data.table::fread(file.path(tmp, "geno.raw"))
geno_cols <- names(raw)[7:ncol(raw)]
long <- data.table::melt(raw[, c("IID", geno_cols), with = FALSE], id.vars = "IID",
                         variable.name = "raw_col", value.name = "alt_alleles", variable.factor = FALSE)
long <- long[!is.na(alt_alleles) & alt_alleles > 0]
long[, variant := sub("_[^_]+$", "", raw_col)]   # plink --recode A names columns <ID>_<counted allele>
long[, raw_col := NULL]

#-----------------------------------------------------------------------------------------------------------------------
# Annotation
#-----------------------------------------------------------------------------------------------------------------------

ann <- data.table::fread(in_run(paste0(ds, "_pruned_annotation_for_R_input_", coverage, ".tract.txt.gz")))
ann[, short_ID := paste0(Chr, ":", Pos, ":", Ref, ":", Alt)]
ann_cols <- intersect(c("short_ID", "Func.refGene", "ExonicFunc.refGene", "AF_nfe", "AF_amr", "AF_eas",
                        "pathogenic_missense"), names(ann))
ann <- unique(ann[, ..ann_cols], by = "short_ID")

#-----------------------------------------------------------------------------------------------------------------------
# Combine and write
#-----------------------------------------------------------------------------------------------------------------------

res <- merge(vl, long, by = "variant", allow.cartesian = TRUE)
res <- merge(res, ann, by = "short_ID", all.x = TRUE)
vp  <- data.table::tstrsplit(res$variant, ":", fixed = TRUE)
res[, `:=`(chr = vp[[1]], pos = as.integer(vp[[2]]), ref = vp[[3]], alt = vp[[4]])]
res[, type := data.table::fifelse(nchar(ref) == nchar(alt), "SNV",
              data.table::fifelse(nchar(alt) > nchar(ref), "ins", "del"))]
res[, igv_locus_hg19 := paste0(chr, ":", pmax(1L, pos - igv_pad), "-", pos + nchar(ref) + igv_pad)]
res[, n_carriers_variant := data.table::uniqueN(IID), by = variant]

data.table::setnames(res, "IID", "sample")
first <- c("Gene", "variant", "type", "sample", "alt_alleles", "igv_locus_hg19", "n_carriers_variant",
           "Func.refGene", "ExonicFunc.refGene")
data.table::setcolorder(res, intersect(first, names(res)))
res[, c("chr", "pos", "ref", "alt") := NULL]
data.table::setorder(res, Gene, variant, sample)

data.table::fwrite(res, out_file, sep = "\t")
unlink(tmp, recursive = TRUE)

cat("\nCarried qualifying variants:", data.table::uniqueN(res$variant),
    "| (variant, carrier) rows:", nrow(res),
    "| samples:", data.table::uniqueN(res$sample), "\n")
cat("Per gene:\n")
print(res[, .(variants = data.table::uniqueN(variant), carriers = data.table::uniqueN(sample),
              alleles = sum(alt_alleles)), by = Gene])
cat("\nWritten:", out_file, "\n")
