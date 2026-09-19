#!/usr/bin/env bash
set -euo pipefail

project_root="${1:-$(pwd)}"
analysis_label="${2:-primary}"
clump_r2="${3:-0.10}"
clump_kb="${4:-1000}"
plink_bin="${project_root}/software/plink/plink"
reference="${project_root}/reference/1000G_phase3_grch37_eur/mrcieu_analysis/EUR"
trait_config="${project_root}/config/locus_traits.tsv"
input_dir="${project_root}/results/loci/reference_matching_mrcieu/clump_inputs"
output_dir="${project_root}/results/loci/clumping/${analysis_label}"
log_file="${project_root}/logs/locus_clumping_${analysis_label}_$(date -u +%Y-%m-%d).log"

threads=4
memory_mb=8192

mkdir -p "${output_dir}"
: > "${log_file}"

if [[ ! -x "${plink_bin}" ]]; then
  echo "STOP: PLINK executable missing: ${plink_bin}" | tee -a "${log_file}" >&2
  exit 2
fi
for extension in bed bim fam; do
  if [[ ! -r "${reference}.${extension}" ]]; then
    echo "STOP: reference file missing: ${reference}.${extension}" | tee -a "${log_file}" >&2
    exit 2
  fi
done

tail -n +2 "${trait_config}" | while IFS=$'\t' read -r trait_id _label _category _scope _input_path; do
  clump_input="${input_dir}/${trait_id}.clump.tsv"
  output_prefix="${output_dir}/${trait_id}"
  if [[ ! -s "${clump_input}" ]]; then
    echo "STOP: clump input missing or empty: ${clump_input}" | tee -a "${log_file}" >&2
    exit 2
  fi
  printf '%s\tSTART\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${trait_id}" | tee -a "${log_file}"
  OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    "${plink_bin}" \
      --bfile "${reference}" \
      --clump "${clump_input}" \
      --clump-p1 5e-8 \
      --clump-p2 5e-8 \
      --clump-r2 "${clump_r2}" \
      --clump-kb "${clump_kb}" \
      --threads "${threads}" \
      --memory "${memory_mb}" \
      --out "${output_prefix}" 2>&1 | tee -a "${log_file}"
  if [[ ! -s "${output_prefix}.clumped" ]]; then
    echo "STOP: PLINK did not create a nonempty clumped report for ${trait_id}" | tee -a "${log_file}" >&2
    exit 2
  fi
  printf '%s\tCOMPLETE\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "${trait_id}" | tee -a "${log_file}"
done
