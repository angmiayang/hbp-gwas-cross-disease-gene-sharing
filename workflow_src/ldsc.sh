#!/usr/bin/env bash
# LD score regression in the order the analysis needs it: munge each study and
# estimate observed-scale heritability, then run the pairwise genetic
# correlations over the studies that passed the heritability gate.

estimate_heritability() (
set -euo pipefail

project_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
python="$project_root/software/ldsc-env/bin/python"
munge="$project_root/software/ldsc-cbiit/munge_sumstats.py"
ldsc="$project_root/software/ldsc-cbiit/ldsc.py"
reference="$project_root/reference/ldsc/eur_w_ld_chr"
trait_config="$project_root/config/ldsc_traits.tsv"
command_log="$project_root/logs/ldsc_commands_2026-08-12.log"
mode=${1:-all}

case "$mode" in
  munge|h2|all) ;;
  *) echo "Usage: $0 [munge|h2|all]" >&2; exit 2 ;;
esac

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

mkdir -p "$project_root/data_processed/ldsc" "$project_root/results/ldsc/h2" "$project_root/logs"
touch "$command_log"

record_command() {
  printf '%s\t' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$command_log"
  printf '%q ' "$@" >> "$command_log"
  printf '\n' >> "$command_log"
}

run_munge() {
  local trait=$1 ignore_columns=$2 info_min=$3
  local input="$project_root/data_processed/harmonised/${trait}.grch37.canonical.tsv.gz"
  local output="$project_root/data_processed/ldsc/${trait}"
  local command=(
    "$python" "$munge"
    --sumstats "$input"
    --out "$output"
    --merge-alleles "$reference/w_hm3.snplist"
    --signed-sumstats BETA,0
    --chunksize 500000
  )
  [[ "$ignore_columns" == "NA" ]] || command+=(--ignore "$ignore_columns")
  [[ "$info_min" == "NA" ]] || command+=(--info-min "$info_min")
  [[ ! -e "${output}.sumstats.gz" && ! -e "${output}.log" ]] || {
    echo "Refusing to overwrite LDSC munging output for $trait" >&2
    return 1
  }
  record_command "${command[@]}"
  "${command[@]}"
  gzip -t "${output}.sumstats.gz"
}

run_h2() {
  local trait=$1
  local input="$project_root/data_processed/ldsc/${trait}.sumstats.gz"
  local output="$project_root/results/ldsc/h2/${trait}"
  local command=(
    "$python" "$ldsc"
    --h2 "$input"
    --ref-ld-chr "$reference/"
    --w-ld-chr "$reference/"
    --out "$output"
  )
  [[ -s "$input" ]] || { echo "Missing munged input for $trait" >&2; return 1; }
  [[ ! -e "${output}.log" ]] || {
    echo "Refusing to overwrite LDSC heritability output for $trait" >&2
    return 1
  }
  record_command "${command[@]}"
  "${command[@]}"
}

while IFS=$'\t' read -r trait scope cases controls study_total_n n_source ignore_columns info_min; do
  [[ "$trait" == "trait_id" ]] && continue
  if [[ "$mode" == "munge" || "$mode" == "all" ]]; then
    run_munge "$trait" "$ignore_columns" "$info_min"
  fi
done < "$trait_config"

while IFS=$'\t' read -r trait scope cases controls study_total_n n_source ignore_columns info_min; do
  [[ "$trait" == "trait_id" ]] && continue
  if [[ "$mode" == "h2" || "$mode" == "all" ]]; then
    run_h2 "$trait"
  fi
done < "$trait_config"
)

estimate_genetic_correlation() (
set -euo pipefail

project_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
python="$project_root/software/ldsc-env/bin/python"
ldsc="$project_root/software/ldsc-cbiit/ldsc.py"
reference="$project_root/reference/ldsc/eur_w_ld_chr"
output_dir="$project_root/results/ldsc/rg"
command_log="$project_root/logs/ldsc_rg_commands_$(date -u +%Y-%m-%d).log"

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

mkdir -p "$output_dir" "$project_root/logs"
[[ ! -e "$command_log" ]] || {
  echo "Refusing to overwrite command log: $command_log" >&2
  exit 1
}
: > "$command_log"

run_batch() {
  local batch_name=$1
  shift
  local rg_inputs=() trait_id
  for trait_id in "$@"; do
    local input="$project_root/data_processed/ldsc/${trait_id}.sumstats.gz"
    [[ -s "$input" ]] || { echo "Missing input: $input" >&2; return 1; }
    gzip -t "$input"
    rg_inputs+=("$input")
  done
  local joined
  joined=$(IFS=,; printf '%s' "${rg_inputs[*]}")
  local output="$output_dir/$batch_name"
  [[ ! -e "${output}.log" ]] || {
    echo "Refusing to overwrite LDSC rg output: ${output}.log" >&2
    return 1
  }
  local command=(
    "$python" "$ldsc"
    --rg "$joined"
    --ref-ld-chr "$reference/"
    --w-ld-chr "$reference/"
    --out "$output"
  )
  printf '%s\t' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$command_log"
  printf '%q ' "${command[@]}" >> "$command_log"
  printf '\n' >> "$command_log"
  "${command[@]}"
}

run_batch cirrhosis_vs_remaining cirrhosis gallstones acute_pancreatitis pbc psc
run_batch gallstones_vs_remaining gallstones acute_pancreatitis pbc psc
run_batch acute_pancreatitis_vs_remaining acute_pancreatitis pbc psc
run_batch pbc_vs_psc pbc psc
)

estimate_heritability "$@"
estimate_genetic_correlation "$@"
