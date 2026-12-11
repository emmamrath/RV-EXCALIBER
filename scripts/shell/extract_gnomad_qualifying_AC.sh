#!/bin/bash
# Extract gnomAD 2.1.1 exome allele counts (AC) and allele numbers (AN) per ancestry for the
# qualifying gnomAD variants in an RV-EXCALIBER run.
# This is not used to run an RV-EXCALIBER burden test.
# It is used to view counts for the gene results from the burden test.
# Usage: bash extract_gnomad_qualifying_AC.sh run_dir filter_string gnomad_vcf_pattern
#   gnomad_vcf_pattern: path with {chr} where the chromosome goes, e.g.
#     /path/gnomad.exomes.r2.1.1.sites.{chr}.vcf.bgz   (one file per chromosome)
#     /path/gnomad.exomes.r2.1.1.sites.vcf.bgz         (one file for all chromosomes)
# Without the 4th input parameter, this script will look up all ~20,000 genes.
# Use the genes_file parameter to restrict the look up to only your genes of interest
# (eg. the ones that burden test found to have a higher burden in cases and thus these genes will be reported).
set -euo pipefail
run_dir=$1
filt=$2
gnomad_vcf_pattern=$3
genes_file=${4:-}

variant_list=${run_dir}/gnomAD_variant_list_extracted_${filt}.txt.gz
out=${run_dir}/gnomAD_qualifying_AC_${filt}.tsv
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

zcat "$variant_list" \
  | { if [[ -n ${genes_file} ]]; then awk 'NR==FNR {g[$1]; next} ($4 in g)' "${genes_file}" -; else cat; fi; } \
  | awk '{split($1, a, ":"); print a[1] "\t" a[2]}' | sort -k1,1V -k2,2n -u > "$tmp/regions.tsv"

printf "ID\tAC_nfe\tAC_amr\tAC_eas\tAC_afr\tAC_sas\tAN_nfe\tAN_amr\tAN_eas\tAN_afr\tAN_sas\n" > "$out"
for chr in $(cut -f1 "$tmp/regions.tsv" | sort -uV); do
  vcf=${gnomad_vcf_pattern//\{chr\}/$chr}
  if [[ ! -f "$vcf" ]]; then echo "Missing gnomAD VCF: $vcf" >&2; exit 1; fi
  awk -v c="$chr" '$1 == c' "$tmp/regions.tsv" > "$tmp/regions_${chr}.tsv"
  bcftools query -R "$tmp/regions_${chr}.tsv" \
    -f '%CHROM:%POS:%REF:%ALT\t%INFO/AC_nfe\t%INFO/AC_amr\t%INFO/AC_eas\t%INFO/AC_afr\t%INFO/AC_sas\t%INFO/AN_nfe\t%INFO/AN_amr\t%INFO/AN_eas\t%INFO/AN_afr\t%INFO/AN_sas\n' \
    "$vcf" >> "$out"
  echo "chr${chr} done"
done
echo "Written: $out"

