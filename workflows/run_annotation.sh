#!/usr/bin/env bash
# Apply the study-specific annotation profiles to externally supplied FlaiMapper predictions.
set -euo pipefail
if (( $# != 3 )); then
  echo "Usage: $0 AGO_FLAIMAPPER_DIR TOTAL_FLAIMAPPER_DIR NEW_OUTPUT_DIR" >&2
  exit 2
fi
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
ago=$1 total=$2 out=$3
# Explicit lists prevent accidental inclusion of unrelated predictions.
# The discovery manifest defines the study-specific input grouping.
mapfile -t ago_names < <(awk -F '\t' '$1=="miRNA_like"{print $2}' "$ROOT/config/discovery_inputs.tsv")
mapfile -t total_names < <(awk -F '\t' '$1=="Total"{print $2}' "$ROOT/config/discovery_inputs.tsv")
ago_files=(); total_files=()
for n in "${ago_names[@]}"; do ago_files+=("$ago/$n"); done
for n in "${total_names[@]}"; do total_files+=("$total/$n"); done
python3 "$ROOT/scripts/annotate_svtRNAs.py" --mode mirna-like --inputs "${ago_files[@]}" \
    --name-map "$ROOT/config/miRNA_like_names.tsv" --output-dir "$out/miRNA_like"
# The Total discovery inputs contain some malformed/non-numeric GFF records.
# Skipping these records is explicit and counted in input_manifest.tsv.
python3 "$ROOT/scripts/annotate_svtRNAs.py" --mode total --inputs "${total_files[@]}" \
    --skip-invalid --name-map "$ROOT/config/Total_names.tsv" --output-dir "$out/Total"
