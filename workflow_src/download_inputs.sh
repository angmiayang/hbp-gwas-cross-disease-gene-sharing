#!/usr/bin/env bash
# Fetches the two external inputs the pipeline needs: GWAS Catalog summary
# statistics for the seven studies listed in metadata/file_access_manifest.tsv,
# and the GTEx v8 elastic-net prediction models used later by S-PrediXcan.
#
# Each stage runs in a subshell, so the two keep the shell options and variable
# names they were written with. Pass a project root as $1 to override the
# default (the parent of this script's directory).

fetch_summary_statistics() (
# BSD and GNU coreutils spell these differently; pick whichever is present.
md5_of()  { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'; else md5 -q "$1"; fi; }
sha256_of() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | awk '{print $1}'; else shasum -a 256 "$1" | awk '{print $1}'; fi; }
size_of() { if stat -c %s "$1" >/dev/null 2>&1; then stat -c %s "$1"; else stat -f %z "$1"; fi; }
first_line_nonempty() { if [[ "$1" == *.gz ]]; then gzip -cd "$1" 2>/dev/null | head -n 1 | grep -q .; else head -n 1 "$1" | grep -q .; fi; }
set -uo pipefail

# macOS local downloader for the eight GRCh37 GWAS Catalog files in
# metadata/file_access_manifest.tsv. Safe to rerun: .part files are resumed and
# validated final files are never overwritten.
#
# Usage:
#   ./scripts/01_download_inputs.sh [project_root]
#   HBP_STATUS_ONLY=1 ./scripts/download_gwas_catalog.sh

HBP_PROJECT_ROOT="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
HBP_FILE_MANIFEST="$HBP_PROJECT_ROOT/metadata/file_access_manifest.tsv"
HBP_LOG_FILE="$HBP_PROJECT_ROOT/logs/download_$(date -u '+%Y-%m-%d').log"
HBP_DOWNLOAD_MANIFEST="$HBP_PROJECT_ROOT/metadata/download_manifest.tsv"
HBP_FAILURES=0

mkdir -p "$HBP_PROJECT_ROOT/logs" "$HBP_PROJECT_ROOT/data_raw"

for hbp_command in curl gzip awk tee wc tr; do
  if ! command -v "$hbp_command" >/dev/null 2>&1; then
    printf 'Missing required command: %s\n' "$hbp_command" >&2
    exit 2
  fi
done

if [[ ! -r "$HBP_FILE_MANIFEST" ]]; then
  printf 'Missing or unreadable manifest: %s\n' "$HBP_FILE_MANIFEST" >&2
  exit 2
fi

timestamp() {
  date -u '+%Y-%m-%dT%H:%M:%SZ'
}

record() {
  printf '%s\t%b\n' "$(timestamp)" "$*" | tee -a "$HBP_LOG_FILE"
}

file_size() {
  LC_ALL=C wc -c < "$1" | tr -d '[:space:]'
}

validate_file() {
  local hbp_path="$1"
  local hbp_expected_size="$2"
  local hbp_expected_md5="$3"
  local hbp_format="$4"
  local hbp_actual_size hbp_actual_md5

  hbp_actual_size="$(file_size "$hbp_path")" || return 1
  [[ "$hbp_actual_size" =~ ^[0-9]+$ ]] || return 1
  [[ "$hbp_actual_size" == "$hbp_expected_size" ]] || return 1

  if [[ "$hbp_expected_md5" != "NA_catalog_original" ]]; then
    hbp_actual_md5="$(md5_of "$hbp_path")" || return 1
    [[ "$hbp_actual_md5" == "$hbp_expected_md5" ]] || return 1
  fi

  if [[ "$hbp_format" == gzip_* ]]; then
    gzip -t "$hbp_path" || return 1
    first_line_nonempty "$hbp_path" || return 1
  else
    first_line_nonempty "$hbp_path" || return 1
  fi
}

download_one() {
  local hbp_trait="$1"
  local hbp_accession="$2"
  local hbp_name="$3"
  local hbp_url="$4"
  local hbp_expected_size="$5"
  local hbp_format="$6"
  local hbp_expected_md5="$7"
  local hbp_dir="$HBP_PROJECT_ROOT/data_raw/$hbp_trait/$hbp_accession"
  local hbp_final="$hbp_dir/$hbp_name"
  local hbp_part="$hbp_final.part"
  local hbp_sha256 hbp_before hbp_after hbp_stalls=0

  mkdir -p "$hbp_dir"

  if [[ -e "$hbp_final" ]]; then
    if validate_file "$hbp_final" "$hbp_expected_size" "$hbp_expected_md5" "$hbp_format"; then
      hbp_sha256="$(sha256_of "$hbp_final")"
      record "VALID_EXISTING\t$hbp_accession\t$hbp_expected_size\t$hbp_sha256"
      return 0
    fi
    record "FAIL_EXISTING_INVALID\t$hbp_accession\t$hbp_final"
    return 1
  fi

  record "DOWNLOAD_START\t$hbp_accession\t$hbp_url"
  while :; do
    hbp_before=0
    [[ -e "$hbp_part" ]] && hbp_before="$(file_size "$hbp_part")"
    [[ "$hbp_before" =~ ^[0-9]+$ ]] || return 1
    [[ "$hbp_before" -eq "$hbp_expected_size" ]] && break
    [[ "$hbp_before" -gt "$hbp_expected_size" ]] && return 1

    curl -4 --fail --location --silent --show-error --connect-timeout 30 --max-time 180 \
      --speed-time 60 --speed-limit 1024 --continue-at - --output "$hbp_part" "$hbp_url" || true

    hbp_after=0
    [[ -e "$hbp_part" ]] && hbp_after="$(file_size "$hbp_part")"
    [[ "$hbp_after" =~ ^[0-9]+$ ]] || return 1
    if [[ "$hbp_after" -le "$hbp_before" ]]; then
      hbp_stalls=$((hbp_stalls + 1))
      if [[ "$hbp_stalls" -ge 5 ]]; then
        record "FAIL_TRANSFER_STALLED\t$hbp_accession\t$hbp_part"
        return 1
      fi
    else
      hbp_stalls=0
      record "DOWNLOAD_PROGRESS\t$hbp_accession\t$hbp_after/$hbp_expected_size"
    fi
    sleep 2
  done

  if ! validate_file "$hbp_part" "$hbp_expected_size" "$hbp_expected_md5" "$hbp_format"; then
    record "FAIL_INTEGRITY\t$hbp_accession\t$hbp_part"
    return 1
  fi

  hbp_sha256="$(sha256_of "$hbp_part")" || return 1
  mv "$hbp_part" "$hbp_final"
  chmod a-w "$hbp_final"
  record "DOWNLOAD_COMPLETE\t$hbp_accession\t$hbp_expected_size\t$hbp_sha256"
}

fetch_auxiliary() {
  local hbp_trait="$1"
  local hbp_accession="$2"
  local hbp_url="$3"
  local hbp_name="$4"
  local hbp_dir="$HBP_PROJECT_ROOT/data_raw/$hbp_trait/$hbp_accession"
  local hbp_final="$hbp_dir/$hbp_name"
  local hbp_part="$hbp_final.part"

  [[ -e "$hbp_final" ]] && return 0
  mkdir -p "$hbp_dir"
  if curl -4 --fail --location --silent --show-error --retry 3 --retry-all-errors --output "$hbp_part" "$hbp_url"; then
    mv "$hbp_part" "$hbp_final"
    chmod a-w "$hbp_final"
    record "AUX_COMPLETE\t$hbp_accession\t$hbp_name"
  else
    record "AUX_UNAVAILABLE\t$hbp_accession\t$hbp_url"
    return 1
  fi
}

write_download_manifest() {
  local hbp_tmp="$HBP_DOWNLOAD_MANIFEST.part"
  local hbp_trait hbp_accession hbp_decision hbp_name hbp_expected_size hbp_format hbp_server_md5
  local hbp_relative hbp_final hbp_part hbp_status hbp_actual_size hbp_local_md5 hbp_sha256 hbp_gzip_status

  printf 'trait_id\tcatalog_accession\tfile_decision\tstatus\tlocal_path\texpected_size_bytes\tactual_size_bytes\tserver_md5\tlocal_md5\tsha256\tgzip_status\tchecked_at_utc\n' > "$hbp_tmp"
  while IFS=$'\t' read -r hbp_trait hbp_accession hbp_decision hbp_name hbp_expected_size hbp_format hbp_server_md5; do
    hbp_relative="data_raw/$hbp_trait/$hbp_accession/$hbp_name"
    hbp_final="$HBP_PROJECT_ROOT/$hbp_relative"
    hbp_part="$hbp_final.part"
    hbp_status=missing
    hbp_actual_size=0
    hbp_local_md5=NA
    hbp_sha256=NA
    hbp_gzip_status=not_tested

    if [[ -e "$hbp_final" ]]; then
      hbp_status=complete_validated
      hbp_actual_size="$(file_size "$hbp_final")"
      hbp_local_md5="$(md5_of "$hbp_final")"
      hbp_sha256="$(sha256_of "$hbp_final")"
      [[ "$hbp_format" == gzip_* ]] && hbp_gzip_status=pass || hbp_gzip_status=not_applicable
    elif [[ -e "$hbp_part" ]]; then
      hbp_status=partial_resumable
      hbp_actual_size="$(file_size "$hbp_part")"
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "$hbp_trait" "$hbp_accession" "$hbp_decision" "$hbp_status" "$hbp_relative" \
      "$hbp_expected_size" "$hbp_actual_size" "$hbp_server_md5" "$hbp_local_md5" \
      "$hbp_sha256" "$hbp_gzip_status" "$(timestamp)" >> "$hbp_tmp"
  done < <(awk -F '\t' 'BEGIN { OFS="\t" } NR > 1 { print $1,$2,$3,$4,$7,$9,$11 }' "$HBP_FILE_MANIFEST")
  mv "$hbp_tmp" "$HBP_DOWNLOAD_MANIFEST"
}

if [[ "${HBP_STATUS_ONLY:-0}" == "1" ]]; then
  write_download_manifest
  record "STATUS_ONLY_COMPLETE"
  exit 0
fi

HBP_PIDS=()
while IFS=$'\t' read -r hbp_trait hbp_accession hbp_name hbp_url hbp_size hbp_format hbp_md5; do
  download_one "$hbp_trait" "$hbp_accession" "$hbp_name" "$hbp_url" "$hbp_size" "$hbp_format" "$hbp_md5" &
  HBP_PIDS+=("$!")
  if [[ "${#HBP_PIDS[@]}" -eq 2 ]]; then
    for hbp_pid in "${HBP_PIDS[@]}"; do
      wait "$hbp_pid" || HBP_FAILURES=$((HBP_FAILURES + 1))
    done
    HBP_PIDS=()
  fi
done < <(awk -F '\t' 'BEGIN { OFS="\t" } NR > 1 { print $1,$2,$4,$5,$7,$9,$11 }' "$HBP_FILE_MANIFEST")

if [[ "${#HBP_PIDS[@]}" -gt 0 ]]; then
  for hbp_pid in "${HBP_PIDS[@]}"; do
    wait "$hbp_pid" || HBP_FAILURES=$((HBP_FAILURES + 1))
  done
fi

fetch_auxiliary masld_proxy GCST90091033 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90091001-GCST90092000/GCST90091033/GCST90091033_buildGRCh37.tsv.gz-meta.yaml catalog_meta.yaml || true
fetch_auxiliary masld_proxy GCST90091033 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90091001-GCST90092000/GCST90091033/README.txt catalog_README.txt || true
fetch_auxiliary masld_proxy GCST90091033 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90091001-GCST90092000/GCST90091033/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary cirrhosis GCST90319877 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319877/GCST90319877.tsv-meta.yaml catalog_meta.yaml || true
fetch_auxiliary cirrhosis GCST90319877 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319877/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary gallstones GCST90128518 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90128001-GCST90129000/GCST90128518/GCST90128518.tsv-meta.yaml catalog_meta.yaml || true
fetch_auxiliary gallstones GCST90128518 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90128001-GCST90129000/GCST90128518/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary acute_pancreatitis GCST90255375 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90255001-GCST90256000/GCST90255375/GCST90255375_buildGRCh37.tsv.gz-meta.yaml catalog_meta.yaml || true
fetch_auxiliary acute_pancreatitis GCST90255375 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90255001-GCST90256000/GCST90255375/README.txt catalog_README.txt || true
fetch_auxiliary acute_pancreatitis GCST90255375 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90255001-GCST90256000/GCST90255375/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary chronic_pancreatitis GCST90018821 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018821/GCST90018821_buildGRCh37.tsv.gz-meta.yaml catalog_meta.yaml || true
fetch_auxiliary chronic_pancreatitis GCST90018821 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018821/README.txt catalog_README.txt || true
fetch_auxiliary chronic_pancreatitis GCST90018821 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018821/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary pbc GCST90061440 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90061001-GCST90062000/GCST90061440/GCST90061440_buildGRCh37.tsv-meta.yaml catalog_meta.yaml || true
fetch_auxiliary pbc GCST90061440 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90061001-GCST90062000/GCST90061440/README.txt catalog_README.txt || true
fetch_auxiliary pbc GCST90061440 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90061001-GCST90062000/GCST90061440/md5sum.txt catalog_md5sum.txt || true

fetch_auxiliary psc GCST004030 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004030/harmonised/27992413-GCST004030-EFO_0004268.h.tsv.gz-meta.yaml catalog_harmonised_meta.yaml || true
fetch_auxiliary psc GCST004030 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST004001-GCST005000/GCST004030/harmonised/readme.txt catalog_README.txt || true

fetch_auxiliary hepatocellular_carcinoma GCST90809296 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90809001-GCST90810000/GCST90809296/GCST90809296.tsv-meta.yaml catalog_meta.yaml || true
fetch_auxiliary hepatocellular_carcinoma GCST90809296 https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90809001-GCST90810000/GCST90809296/md5sum.txt catalog_md5sum.txt || true

write_download_manifest
record "RUN_COMPLETE\tfailures=$HBP_FAILURES"
exit "$HBP_FAILURES"
)

fetch_prediction_models() (
size_of() { if stat -c %s "$1" >/dev/null 2>&1; then stat -c %s "$1"; else stat -f %z "$1"; fi; }
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DEST="$ROOT/data_raw/reference/predictdb/gtex_v8_elastic_net_phi"
MANIFEST="$ROOT/metadata/twas_model_manifest.tsv"
SHARE_NAME="w0nzszuvuwcsznvo8x4c15o4hujqrwm7"
JOBS="${TWAS_DOWNLOAD_JOBS:-4}"
TMP_DIR=$(mktemp -d "${TMPDIR:-/tmp}/hbp-twas-models.XXXXXX")
trap 'rm -rf "$TMP_DIR"' EXIT

mkdir -p "$DEST" "$(dirname "$MANIFEST")"

for page in 1 2 3 4 5 6; do
  curl -L --fail --silent --show-error \
    "https://uchicago.box.com/s/${SHARE_NAME}?sortColumn=name&sortDirection=asc&page=${page}" \
    >> "$TMP_DIR/folder_pages.html"
done

python3 - "$TMP_DIR/folder_pages.html" "$TMP_DIR/files.tsv" <<'PY'
import re
import sys
from pathlib import Path

source, output = map(Path, sys.argv[1:])
text = source.read_text()
items = re.findall(
    r'"typedID":"([^"]+)".*?"name":"(en_[^"]+\.(?:db|txt\.gz))".*?"itemSize":(\d+)',
    text,
)
unique = {name: (typed_id, name, int(size)) for typed_id, name, size in items}
if len(unique) != 98:
    raise SystemExit(f"STOP: expected 98 model files (49 tissues), found {len(unique)}")
db_stems = {name[:-3] for name in unique if name.endswith(".db")}
cov_stems = {name[:-7] for name in unique if name.endswith(".txt.gz")}
if db_stems != cov_stems or len(db_stems) != 49:
    raise SystemExit("STOP: model database/covariance tissue pairs are incomplete")
with output.open("w") as handle:
    for name in sorted(unique):
        typed_id, _, size = unique[name]
        handle.write(f"{typed_id}\t{name}\t{size}\n")
PY

download_one() {
  local typed_id="$1"
  local name="$2"
  local expected_size="$3"
  local target="$DEST/$name"
  local part="$target.part"
  local actual_size=0
  if [[ -f "$target" ]]; then
    actual_size=$(size_of "$target")
  fi
  if [[ "$actual_size" == "$expected_size" ]]; then
    printf 'MODEL_SKIP\t%s\t%s\n' "$name" "$actual_size"
    return 0
  fi
  curl -L --fail --silent --show-error --retry 5 --retry-delay 2 --continue-at - \
    --output "$part" \
    "https://uchicago.box.com/index.php?rm=box_download_shared_file&shared_name=${SHARE_NAME}&file_id=${typed_id}"
  actual_size=$(size_of "$part")
  if [[ "$actual_size" != "$expected_size" ]]; then
    printf 'STOP: size mismatch for %s: expected %s, got %s\n' "$name" "$expected_size" "$actual_size" >&2
    return 1
  fi
  mv "$part" "$target"
  printf 'MODEL_DOWNLOADED\t%s\t%s\n' "$name" "$actual_size"
}
export ROOT DEST SHARE_NAME
export -f download_one

xargs -P "$JOBS" -n 3 bash -c 'download_one "$@"' _ < "$TMP_DIR/files.tsv"

while IFS=$'\t' read -r typed_id name expected_size; do
  target="$DEST/$name"
  if [[ "$name" == *.txt.gz ]]; then
    gzip -t "$target"
  else
    [[ "$(sqlite3 "$target" 'pragma quick_check;')" == "ok" ]]
    [[ "$(sqlite3 "$target" "select count(*) from pragma_table_info('extra') where name='phi';")" == "1" ]]
  fi
done < "$TMP_DIR/files.tsv"

python3 - "$TMP_DIR/files.tsv" "$DEST" "$MANIFEST" "$SHARE_NAME" <<'PY'
import csv
import hashlib
import os
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

source, destination, manifest = map(Path, sys.argv[1:4])
share = sys.argv[4]
rows = []
for line in source.read_text().splitlines():
    typed_id, name, expected_size = line.split("\t")
    path = destination / name
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    rows.append({
        "tissue": name.removeprefix("en_").removesuffix(".txt.gz").removesuffix(".db"),
        "file_name": name,
        "box_typed_id": typed_id,
        "expected_bytes": expected_size,
        "actual_bytes": path.stat().st_size,
        "sha256": digest.hexdigest(),
        "source_url": f"https://uchicago.box.com/s/{share}",
        "accessed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "status": "PASS",
    })
manifest.parent.mkdir(parents=True, exist_ok=True)
with tempfile.NamedTemporaryFile("w", newline="", dir=manifest.parent, delete=False, prefix=f".{manifest.name}.") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    temporary = Path(handle.name)
os.replace(temporary, manifest)
print(f"MODEL_SET_PASS\tfiles={len(rows)}\ttissues={len(rows)//2}\tbytes={sum(int(r['actual_bytes']) for r in rows)}")
PY
)

fetch_summary_statistics "$@"
fetch_prediction_models
