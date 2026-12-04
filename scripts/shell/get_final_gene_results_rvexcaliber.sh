#!/bin/bash
#===============================================================================================================================
# get_final_gene_results_rvexcaliber.sh
#
# Post-processing after get_SummaryAssociations_iCF_gCF_rvexcaliber.clean.sh. Runs, in order:
#   1. report_candidate_genes.R   -> <run_dir>/candidate_gene_report/candidate_genes_all.tsv
#   2. gene_variant_frequencies.R -> <run_dir>/gene_variant_frequencies_<ds>_<filt>.tsv
#   3. final_gene_results.R       -> <run_dir>/final_gene_results_with_BH_excluding_problematic_genes.tsv
#                                    <run_dir>/final_gene_results_excluded_problematic_genes.tsv
# final_gene_results.R reads the outputs of steps 1 and 2, so all three are rerun together.
#
# Usage:
#   bash get_final_gene_results_rvexcaliber.sh <run_dir> <ds> <filt> <problematic_genes_file> [gnomad_ac_file]
#     run_dir                : RV-EXCALIBER output directory (the 'outdir' of the other scripts)
#     ds                     : internal_dataset name, e.g. ccvANDmpvardb.PASS.DPge10.rmv5dupls
#     filt                   : <gnomAD_MAF>_<MCAP>_<eth>_<coverage>, e.g. 0.001_0.5_nfe90_amr7_eas3_rcc
#     problematic_genes_file : one gene per line (required by gene_variant_frequencies.R)
#     gnomad_ac_file         : optional; default <run_dir>/gnomAD_qualifying_AC_<filt>.tsv.
#                              If the file does not exist, n_variants_in_controls is NA.
#===============================================================================================================================

set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: bash $0 <run_dir> <ds> <filt> <problematic_genes_file> [gnomad_ac_file]" >&2
    exit 1
fi

run_dir=$(echo "$1" | sed 's/\/$//')
ds=$2
filt=$3
problematic_file=$4
gnomad_ac_file=${5:-${run_dir}/gnomAD_qualifying_AC_${filt}.tsv}

rscripts="$(cd "$(dirname "${BASH_SOURCE[0]}")/../Rscripts" && pwd)"
log=${run_dir}/final_gene_results.log

# Check inputs
inputs_ok=1
for f in \
    "${run_dir}/rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_${filt}_iCFgCFadjust_rvexcaliber_base.txt" \
    "${run_dir}/${ds}_RVBurdenMatrix_${filt}.txt.gz" \
    "${run_dir}/gnomAD_RVBurdenMatrix_${ds}_${filt}.txt.gz" \
    "${run_dir}/${ds}_variant_list_extracted_${filt}.txt.gz" \
    "${run_dir}/gnomAD_variant_list_extracted_${filt}.txt.gz" \
    "${run_dir}/${ds}_preprocessed.mod.frq" \
    "${run_dir}/${ds}_preprocessed_indels.raw"; do
    if [[ ! -f ${f} ]]; then
        echo "Error: missing input: ${f}" >&2
        inputs_ok=0
    fi
done
if [[ ${inputs_ok} -eq 0 ]]; then
    exit 1
fi

if [[ ! -f ${gnomad_ac_file} ]]; then
    echo "Note: gnomAD AC file not found (${gnomad_ac_file}); n_variants_in_controls will be NA"
fi

# Problematic-genes file: if missing, create one with only a comment line, so no genes are excluded on that rule.
# (A comment line, not an empty file: fread in gene_variant_frequencies.R fails on an empty file.)
if [[ ! -f ${problematic_file} ]]; then
    echo "# no problematic genes; created $(date '+%F %T') by get_final_gene_results_rvexcaliber.sh" > ${problematic_file}
    echo "Note: ${problematic_file} not found; created it with no genes"
fi

echo "Scripts from: ${rscripts}" | tee ${log}
echo "Commit: $(git -C "${rscripts}" rev-parse --short HEAD 2>/dev/null || echo unknown)" | tee -a ${log}

summary_file=${run_dir}/rvexcaliber_testing_${ds}_SummaryAssociations_allele_filter_${filt}_iCFgCFadjust_rvexcaliber_base.txt

echo -e "\n=== 0a. qq_midp_rvexcaliber.R ===" | tee -a ${log}
Rscript ${rscripts}/qq_midp_rvexcaliber.R ${summary_file} ${run_dir}/qqplots 2>&1 | tee -a ${log}

echo -e "\n=== 0b. multiple_testing_correction.R ===" | tee -a ${log}
Rscript ${rscripts}/multiple_testing_correction.R ${summary_file} 2>&1 | tee -a ${log}

echo -e "\n=== 1. report_candidate_genes.R ===" | tee -a ${log}
Rscript ${rscripts}/report_candidate_genes.R ${run_dir} ${ds} ${filt} 2>&1 | tee -a ${log}

echo -e "\n=== 2. gene_variant_frequencies.R ===" | tee -a ${log}
Rscript ${rscripts}/gene_variant_frequencies.R ${run_dir} ${ds} ${filt} ${problematic_file} 2>&1 | tee -a ${log}

echo -e "\n=== 3. final_gene_results.R ===" | tee -a ${log}
Rscript ${rscripts}/final_gene_results.R ${run_dir} ${ds} ${filt} ${problematic_file} ${gnomad_ac_file} 2>&1 | tee -a ${log}

echo -e "\n=== Summary ===" | tee -a ${log}
grep -E "matched|failing|Genes tested|Excluded by rule|Cohorts" ${log} || true

echo -e "\n** Successful completion **" | tee -a ${log}

