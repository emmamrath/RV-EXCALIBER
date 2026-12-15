#!/bin/bash
# trace_gene_rvexcaliber.sh
# For each gene, report whether it is present at each RV-EXCALIBER step, to see where it was dropped.
#
# Usage: bash trace_gene_rvexcaliber.sh <run_dir> <ds> <filt|auto> GENE1 [GENE2 ...]
#   filt = the RV-EXCALIBER filter string (MAF_MCAP_eth_coverage), e.g. 0.001_0.5_nfe_rcc.
#          Use "auto" to take it from the allele_filter SummaryAssociations file in run_dir.
#   e.g. bash trace_gene_rvexcaliber.sh $run_dir ccvANDmpvardb.PASS.DPge10.rmv5dupls.rmv3outliers auto RAD51C RAD51D

run_dir=$1; ds=$2; filt=$3; shift 3
cd "$run_dir" || exit 1

# ---- Work out filt from the run directory if asked ---------------------------
if [[ $filt == auto ]]; then
  f=$(ls rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_*_iCFgCFadjust_rvexcaliber_base.txt 2>/dev/null | head -1)
  if [[ -z $f ]]; then
    echo "Cannot auto-detect filt: no rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_*_iCFgCFadjust_rvexcaliber_base.txt"
    echo "SummaryAssociations files present:"; ls | grep SummaryAssociations | sed 's/^/  /'
    exit 1
  fi
  filt=${f#rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_}
  filt=${filt%_iCFgCFadjust_rvexcaliber_base.txt}
fi
echo "run_dir: $run_dir"
echo "ds:      $ds"
echo "filt:    $filt"
echo

# ---- Find a file: first existing match among the given names/globs -----------
find_file() {
  local p m
  for p in "$@"; do
    for m in $p; do [[ -f $m ]] && { echo "$m"; return; }; done
  done
}

vl=$(find_file "${ds}_variant_list_extracted_${filt}.txt.gz" "${ds}_variant_list_extracted_${filt}.txt")
obs=$(find_file "${ds}_RVBurdenMatrix_${filt}.txt.gz" "${ds}_RVBurdenMatrix_${filt}.txt")
gno=$(find_file "gnomAD_RVBurdenMatrix_${ds}_${filt}.txt.gz" "gnomAD_RVBurdenMatrix_${ds}_${filt}.txt")
pruned=$(find_file "rvexcaliber_testing_${ds}_RVBurdenMatrix_pruned_${filt}_rvexcaliber_base.txt*")
summ=$(find_file "rvexcaliber_testing_${ds}_SummaryAssociations_${filt}_iCFgCFadjust_rvexcaliber_base.txt")
summ_af=$(find_file "rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_${filt}_iCFgCFadjust_rvexcaliber_base.txt")
gif=$(find_file "rvexcaliber_testing_${ds}_GenomicInflationFactor_allele_filter_${filt}_iCFgCFadjust_rvexcaliber_base.txt" \
                "rvexcaliber_testing_${ds}_GenomicInflationFactor_allele_filter_${filt}*")
cand=$(find_file candidate_gene_report/candidate_genes_all.tsv)
excl=$(find_file final_gene_results_excluded_problematic_genes.tsv)
final=$(find_file final_gene_results_with_BH_excluding_problematic_genes.tsv)

echo "Files used (MISSING = not found):"
for v in vl obs gno pruned summ summ_af gif cand excl final; do
  printf "  %-8s %s\n" "$v" "${!v:-MISSING}"
done
echo
if [[ -z $vl || -z $summ ]]; then
  echo "Some key files are missing. Files in run_dir that look like RV-EXCALIBER outputs for this ds:"
  ls | grep -F "$ds" | grep -E 'variant_list_extracted|RVBurdenMatrix|SummaryAssociations' | sed 's/^/  /'
  echo
fi

if [[ -n $gif ]]; then
  echo "Allele filter threshold used:"; sed 's/^/  /' "$gif"; echo
fi

# ---- Helpers -------------------------------------------------------------------
# Sum of a gene's counts in a burden matrix. RV-EXCALIBER matrices have one row per gene
# (first field = gene, then one value per sample); the full matrices are space-delimited and the
# pruned ones tab-delimited, so split on any whitespace.
matrix_sum() {
  local f=$1 g=$2
  [[ -n $f ]] || { echo "file missing"; return; }
  zcat -f "$f" | awk -v g="$g" '
    NR>1 && $1==g { for (i=2;i<=NF;i++) { s+=$i; if ($i+0 != 0) nz++ }; found=1 }
    END { if (found) printf "present, total = %s, samples with >0 = %d\n", s, nz; else print "NOT PRESENT" }'
}

# Print the header plus the gene's line(s) from a table
show_rows() {
  local f=$1 g=$2
  [[ -n $f ]] || { echo "  (file missing)"; return; }
  local hits
  hits=$(zcat -f "$f" | awk -F'\t' -v g="$g" 'NR==1{h=$0; next} $1==g || $0 ~ "(^|[\t;])" g "([\t;]|$)" {print}' | head -5)
  if [[ -z $hits ]]; then echo "  NOT PRESENT"
  else
    zcat -f "$f" | head -1 | cut -c1-300 | sed 's/^/  /'
    echo "$hits" | cut -c1-300 | sed 's/^/  /'
  fi
}

# ---- Per gene ------------------------------------------------------------------
for g in "$@"; do
  echo "=================== $g ==================="

  echo "1. Qualifying variants in the PLINK data (column 4 = gene label; a listed variant may have 0 carriers):"
  if [[ -z $vl ]]; then echo "  (file missing)"
  else
    n=$(zcat -f "$vl" | awk -v g="$g" '$4==g' | wc -l)
    echo "  labelled exactly $g (counted in burden test): $n"
    zcat -f "$vl" | awk -v g="$g" '$4!=g {n=split($4,a,";"); for(i=1;i<=n;i++) if(a[i]==g){print $4; break}}' \
      | sort | uniq -c | sed 's/^/  multi-gene label NOT counted in this gene: /'
    zcat -f "$vl" | awk -v g="$g" '$4==g' | head -5 | cut -c1-200 | sed 's/^/    e.g. /'
  fi

  echo "2. Case burden matrix:   $(matrix_sum "$obs" "$g")"
  echo "3. gnomAD burden matrix: $(matrix_sum "$gno" "$g")"
  echo "   -> dropped at iCF step if either total is < 1"

  echo "4. Pruned case matrix after iCF step: $(matrix_sum "$pruned" "$g")"
  echo "   (NOT PRESENT here = dropped at iCF step)"

  echo "5. Full SummaryAssociations (before allele filter):"; show_rows "$summ" "$g"
  echo "6. SummaryAssociations after allele filter (test_gnomAD_allele_count_iCFgCFadjust >= threshold):"; show_rows "$summ_af" "$g"
  echo "7. candidate_genes_all.tsv:"; show_rows "$cand" "$g"
  echo "8. Excluded as problematic (with reason flags):"; show_rows "$excl" "$g"
  echo "9. Final table:"; show_rows "$final" "$g"
  echo
done


