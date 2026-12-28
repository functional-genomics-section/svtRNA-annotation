#!/usr/bin/env bash
# Quantify an existing, combined miRBase + svtRNA GFF against independent BAMs.
# Use the same GRCh38 assembly and chromosome labels for the BAM and GFF.
set -euo pipefail
if (( $# < 4 )); then
  echo "Usage: $0 COMBINED.gff3 OUTPUT.txt THREADS SAMPLE1.bam [SAMPLE2.bam ...]" >&2
  exit 2
fi
annotation=$1 output=$2 threads=$3
shift 3
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid thread count" >&2; exit 2; }
[[ -s "$annotation" && ! -e "$output" && ! -e "$output.summary" ]] || { echo "Missing annotation or existing output" >&2; exit 2; }
command -v featureCounts >/dev/null; command -v samtools >/dev/null
declare -A seen_bam seen_name
for bam in "$@"; do
  [[ -s "$bam" ]] || { echo "Missing BAM: $bam" >&2; exit 2; }
  key=$(realpath "$bam"); name=$(basename "$bam")
  [[ "$name" != all.bam && "$name" != aggregate.bam && "$name" != pooled.bam ]] || { echo "Do not include the pooled BAM" >&2; exit 2; }
  [[ -z "${seen_bam[$key]+x}" && -z "${seen_name[$name]+x}" ]] || { echo "Duplicate BAM: $bam" >&2; exit 2; }
  seen_bam[$key]=1; seen_name[$name]=1
  samtools quickcheck "$bam"
done
mkdir -p "$(dirname "$output")"
# Use the specified featureCounts options for stranded fractional assignment.
featureCounts -T "$threads" -a "$annotation" -o "$output" \
  -t miRNA -g Name --minOverlap 16 --fracOverlap 0.9 -O --fraction --primary -M -s 1 "$@"
