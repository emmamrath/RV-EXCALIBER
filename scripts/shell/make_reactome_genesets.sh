#!/bin/bash
#=======================================================================================================================
# make_reactome_genesets.sh
#
# Download the Reactome human pathway gene sets (GMT) and write:
#   1. <prefix>.pathways.tsv   master file, one line per pathway:
#        reactome_id <TAB> reactome_name <TAB> n_genes <TAB> genes (sorted, "|"-separated)
#   2. <prefix>.rvexcaliber_genesets.tsv   gene-set file for get_geneset_association_test_rvexcaliber.R:
#        set_name <TAB> gene   (one line per pathway x gene; set_name = reactome_id)
#      Only pathways with min_genes <= n_genes <= max_genes go into this file.
#
# Usage:
#   bash make_reactome_genesets.sh <outdir> [min_genes] [max_genes] [gmt_or_zip]
#     min_genes, max_genes  size limits for the RV-EXCALIBER file only (default 5 and 500); the master file has all
#     gmt_or_zip            optional local ReactomePathways.gmt or .gmt.zip; if omitted it is downloaded
#
# Example (run on a login node, which has internet access):
#   bash make_reactome_genesets.sh /srv/scratch/z3531501/references_and_databases/reactome 5 500
#=======================================================================================================================
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: bash make_reactome_genesets.sh <outdir> [min_genes] [max_genes] [gmt_or_zip]" >&2
  exit 1
fi
outdir=$1
min_genes=${2:-5}
max_genes=${3:-500}
src=${4:-}
url="https://reactome.org/download/current/ReactomePathways.gmt.zip"

mkdir -p "$outdir"
cd "$outdir"

# ---- Get the GMT -----------------------------------------------------------------------------------------------------
if [[ -z $src ]]; then
  echo "Downloading $url"
  wget -q -O ReactomePathways.gmt.zip "$url"
  src=ReactomePathways.gmt.zip
fi
if [[ $src == *.zip ]]; then
  unzip -o -q "$src" ReactomePathways.gmt
  gmt=ReactomePathways.gmt
else
  gmt=$src
fi
[[ -s $gmt ]] || { echo "Empty or missing GMT: $gmt" >&2; exit 1; }

prefix="ReactomePathways_$(date +%Y%m%d)"
master="${prefix}.pathways.tsv"
rvx="${prefix}.rvexcaliber_genesets.tsv"

# ---- Master file: id, name, n_genes, genes ---------------------------------------------------------------------------
# The ID column is found by its R-HSA- pattern, so it works whichever of the first two columns holds it.
# Genes are de-duplicated and sorted within each pathway.
sed 's/\r$//' "$gmt" | awk -F'\t' -v OFS='\t' '
  BEGIN { print "reactome_id", "reactome_name", "n_genes", "genes" }
  NF >= 3 {
    id = $2; name = $1
    if ($1 ~ /^R-[A-Z]+-[0-9]+/) { id = $1; name = $2 }
    delete seen; n = 0; list = ""
    for (i = 3; i <= NF; i++) {
      g = $i; gsub(/^ +| +$/, "", g)
      if (g != "" && !(g in seen)) { seen[g] = 1; genes[++n] = g }
    }
    # simple insertion sort, so output does not depend on GMT order
    for (i = 2; i <= n; i++) { v = genes[i]; j = i - 1; while (j >= 1 && genes[j] > v) { genes[j+1] = genes[j]; j-- } genes[j+1] = v }
    for (i = 1; i <= n; i++) list = list (i > 1 ? "|" : "") genes[i]
    print id, name, n, list
  }' > "$master"

# ---- RV-EXCALIBER gene-set file: set_name <TAB> gene, size-filtered --------------------------------------------------
awk -F'\t' -v OFS='\t' -v lo="$min_genes" -v hi="$max_genes" '
  NR == 1 { print "set_name", "gene" }
  NR > 1 && $3 >= lo && $3 <= hi {
    n = split($4, g, "|")
    for (i = 1; i <= n; i++) print $1, g[i]
  }' "$master" > "$rvx"

# ---- Summary ---------------------------------------------------------------------------------------------------------
n_all=$(($(wc -l < "$master") - 1))
n_rvx=$(awk -F'\t' 'NR > 1 {print $1}' "$rvx" | sort -u | wc -l)
n_genes=$(awk -F'\t' 'NR > 1 {print $2}' "$rvx" | sort -u | wc -l)
echo "Pathways in master file:        $n_all  ($outdir/$master)"
echo "Pathways in RV-EXCALIBER file:  $n_rvx with $min_genes-$max_genes genes, covering $n_genes distinct genes  ($outdir/$rvx)"
echo "Non-human IDs in master (should be 0): $(awk -F'\t' 'NR > 1 && $1 !~ /^R-HSA-/' "$master" | wc -l)"
echo
head -n 3 "$master" | cut -c1-200

