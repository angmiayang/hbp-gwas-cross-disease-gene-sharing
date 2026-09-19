#!/usr/bin/env bash
set -euo pipefail

project_root="${1:-$(pwd)}"
magma="${project_root}/software/magma/v1.10/magma"
gene_loc="${project_root}/reference/magma/NCBI37.3/NCBI37.3.gene.loc"
reference="${project_root}/reference/magma/g1000_eur/g1000_eur"
traits="${project_root}/config/locus_traits.tsv"
input_dir="${project_root}/data_processed/magma/pval"
annotation_dir="${project_root}/results/magma/annotation"
result_root="${project_root}/results/magma/gene"
log="${project_root}/logs/magma_gene_analysis_$(date -u +%Y-%m-%d).log"

mkdir -p "${annotation_dir}" "${result_root}/primary_10kb" "${result_root}/sensitivity_body_only"
touch "${log}"
printf '%s\tRESUME_START\tduplicate_policy=drop\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" | tee -a "${log}"

for required in "${magma}" "${gene_loc}" "${reference}.bed" "${reference}.bim" "${reference}.fam" "${reference}.synonyms"; do
  if [[ ! -r "${required}" ]]; then
    echo "STOP: missing MAGMA input ${required}" | tee -a "${log}" >&2
    exit 2
  fi
done

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

run_annotation() {
  local label="$1"
  local window="$2"
  local prefix="${annotation_dir}/${label}"
  if [[ -s "${prefix}.genes.annot" ]] && grep -q 'End time is' "${prefix}.log" && ! grep -q 'ERROR' "${prefix}.log"; then
    printf '%s\tANNOTATION_SKIP_VALID_COMPLETE\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${label}" | tee -a "${log}"
    return
  fi
  printf '%s\tANNOTATION_START\t%s\twindow=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${label}" "${window}" | tee -a "${log}"
  "${magma}" --annotate window="${window}" --snp-loc "${reference}.bim" --gene-loc "${gene_loc}" --out "${prefix}" 2>&1 | tee -a "${log}"
  test -s "${prefix}.genes.annot"
  printf '%s\tANNOTATION_COMPLETE\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${label}" | tee -a "${log}"
}

run_gene_set() {
  local analysis_label="$1"
  local annotation_prefix="$2"
  local output_dir="${result_root}/${analysis_label}"
  tail -n +2 "${traits}" | while IFS=$'\t' read -r trait_id _label _category _scope _input_path; do
    local pval="${input_dir}/${trait_id}.pval.tsv"
    local prefix="${output_dir}/${trait_id}"
    if [[ ! -s "${pval}" ]]; then
      echo "STOP: missing MAGMA P-value input ${pval}" | tee -a "${log}" >&2
      exit 2
    fi
    if [[ -s "${prefix}.genes.out" ]] && [[ -s "${prefix}.genes.raw" ]] && grep -q 'End time is' "${prefix}.log" && ! grep -q 'ERROR' "${prefix}.log"; then
      printf '%s\tGENE_SKIP_VALID_COMPLETE\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${analysis_label}" "${trait_id}" | tee -a "${log}"
      continue
    fi
    printf '%s\tGENE_START\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${analysis_label}" "${trait_id}" | tee -a "${log}"
    "${magma}" --bfile "${reference}" --pval "${pval}" ncol=N duplicate=drop truncate=-300 --gene-annot "${annotation_prefix}.genes.annot" --gene-model snp-wise=mean --out "${prefix}" 2>&1 | tee -a "${log}"
    test -s "${prefix}.genes.out"
    test -s "${prefix}.genes.raw"
    printf '%s\tGENE_COMPLETE\t%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${analysis_label}" "${trait_id}" | tee -a "${log}"
  done
}

run_annotation "ncbi37_10kb" "10,10"
run_gene_set "primary_10kb" "${annotation_dir}/ncbi37_10kb"
run_annotation "ncbi37_body_only" "0,0"
run_gene_set "sensitivity_body_only" "${annotation_dir}/ncbi37_body_only"
