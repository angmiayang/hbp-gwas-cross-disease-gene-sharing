#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
CONFIG="$ROOT/config/twas_analysis.tsv"
MODELS="$ROOT/data_raw/reference/predictdb/gtex_v8_elastic_net_phi"
PYTHON="$ROOT/software/envs/metaxcan-0.8.1/bin/python"
SPREDIXCAN="$ROOT/software/metaxcan-v0.8.1/software/SPrediXcan.py"
OUT="$ROOT/results/twas/raw"
LOGS="$ROOT/logs/twas/runs"
JOBS="${TWAS_JOBS:-4}"

mkdir -p "$OUT" "$LOGS"

run_one() {
  local trait="$1"
  local scope="$2"
  local gwas_n="$3"
  local h2="$4"
  local input_path="$5"
  local tissue="$6"
  local model="$MODELS/en_${tissue}.db"
  local covariance="$MODELS/en_${tissue}.txt.gz"
  local output="$OUT/${trait}.${tissue}.csv"
  local log="$LOGS/${trait}.${tissue}.log"
  if [[ -s "$output" ]] && [[ "$(wc -l < "$output")" -gt 1 ]]; then
    printf 'TWAS_SKIP\t%s\t%s\n' "$trait" "$tissue"
    return 0
  fi
  if [[ ! -s "$ROOT/$input_path" || ! -s "$model" || ! -s "$covariance" ]]; then
    printf 'TWAS_MISSING_INPUT\t%s\t%s\n' "$trait" "$tissue" >&2
    return 1
  fi
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    "$PYTHON" -X faulthandler "$SPREDIXCAN" \
      --gwas_file "$ROOT/$input_path" \
      --gwas_N "$gwas_n" \
      --gwas_h2 "$h2" \
      --snp_column SNP \
      --effect_allele_column A1 \
      --non_effect_allele_column A2 \
      --zscore_column Z \
      --model_db_path "$model" \
      --covariance "$covariance" \
      --model_db_snp_key rsid \
      --additional_output \
      --throw \
      --verbosity 10 \
      --output_file "$output" > "$log" 2>&1
  if [[ ! -s "$output" || "$(wc -l < "$output")" -le 1 ]]; then
    printf 'TWAS_EMPTY_OUTPUT\t%s\t%s\n' "$trait" "$tissue" >&2
    return 1
  fi
  if ! grep -q 'calibrated successfully' "$log"; then
    printf 'TWAS_UNCALIBRATED\t%s\t%s\n' "$trait" "$tissue" >&2
    return 1
  fi
  printf 'TWAS_DONE\t%s\t%s\t%s\n' "$trait" "$tissue" "$scope"
}
export ROOT MODELS PYTHON SPREDIXCAN OUT LOGS
export -f run_one

QUEUE="$ROOT/logs/twas/twas_queue.tsv"
awk -F '\t' 'BEGIN{OFS="\t"} NR>1 && $7 ~ /^RUN_/ {print $1,$2,$3,$4,$6}' "$CONFIG" |
  while IFS=$'\t' read -r trait scope gwas_n h2 input_path; do
    for model in "$MODELS"/en_*.db; do
      tissue=$(basename "$model" .db)
      tissue=${tissue#en_}
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$trait" "$scope" "$gwas_n" "$h2" "$input_path" "$tissue"
    done
  done > "$QUEUE"

queue_rows=$(wc -l < "$QUEUE" | tr -d ' ')
if [[ "$queue_rows" != "245" ]]; then
  printf 'STOP: expected 245 TWAS runs (5 phenotypes x 49 tissues); found %s\n' "$queue_rows" >&2
  exit 1
fi

xargs -P "$JOBS" -n 6 bash -c 'run_one "$@"' _ < "$QUEUE"

result_files=$(find "$OUT" -type f -name '*.csv' | wc -l | tr -d ' ')
if [[ "$result_files" != "$queue_rows" ]]; then
  printf 'STOP: expected %s result files; found %s\n' "$queue_rows" "$result_files" >&2
  exit 1
fi
printf 'TWAS_MATRIX_PASS\truns=%s\tjobs=%s\n' "$result_files" "$JOBS"
