#!/usr/bin/env Rscript
#=======================================================================================================================
# Title: add_geneset_descriptions_rvexcaliber.R
#
# Add a description column to the gene-set results of get_geneset_association_test_rvexcaliber.R (fork addition).
#
# Usage:
#   Rscript add_geneset_descriptions_rvexcaliber.R <GeneSetAssociations file> <descriptions file> <output file>
#
#   <GeneSetAssociations file>  output of get_geneset_association_test_rvexcaliber.R (has a set_name column)
#   <descriptions file>         tab-separated with a header; column 1 = set name (e.g. reactome_id),
#                               column 2 = description (e.g. reactome_name). Other columns are ignored, so the
#                               master or rvexcaliber_genesets file from make_reactome_genesets.sh can be used.
#   <output file>               the GeneSetAssociations rows, in the same order, with set_description as the first
#                               column. Sets with no match get "NA" and a warning.
#
# Example:
#   Rscript add_geneset_descriptions_rvexcaliber.R \
#     rvexcaliber_testing_<study>_GeneSetAssociations_0.001_0.5_nfe_rcc_iCFgCFadjust_rvexcaliber_base.txt \
#     /srv/scratch/z3531501/references_and_databases/reactome/ReactomePathways_20261218.pathways.tsv \
#     rvexcaliber_testing_<study>_GeneSetAssociations_0.001_0.5_nfe_rcc_iCFgCFadjust_rvexcaliber_base.with_descriptions.txt
#=======================================================================================================================

suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript add_geneset_descriptions_rvexcaliber.R <GeneSetAssociations file> <descriptions file> <output file>")
}
assoc_file <- args[1]
desc_file  <- args[2]
out_file   <- args[3]

for (f in c(assoc_file, desc_file)) if (!file.exists(f)) stop("File not found: ", f)

# All columns as character so p-values and counts are written back exactly as they were read
assoc <- data.table::fread(assoc_file, sep = "\t", colClasses = "character", na.strings = NULL)
if (!"set_name" %in% names(assoc)) stop("No set_name column in ", assoc_file)

desc <- data.table::fread(desc_file, sep = "\t", colClasses = "character", quote = "", na.strings = NULL,
                          select = 1:2)
data.table::setnames(desc, c("set_name", "set_description"))
desc <- unique(desc, by = "set_name")

# Look up each set's description, keeping the results' row order
assoc[, set_description := desc$set_description[match(set_name, desc$set_name)]]

n_missing <- sum(is.na(assoc$set_description))
if (n_missing > 0) {
  warning(n_missing, " of ", nrow(assoc), " gene sets have no description in ", desc_file, ", e.g. ",
          paste(utils::head(assoc$set_name[is.na(assoc$set_description)], 5), collapse = ", "), call. = FALSE)
}

data.table::setcolorder(assoc, c("set_description", setdiff(names(assoc), "set_description")))
data.table::fwrite(assoc, out_file, sep = "\t", quote = FALSE, na = "NA")

message("gene sets: ", nrow(assoc), "  with description: ", nrow(assoc) - n_missing)
message("written: ", out_file)

# FIN

