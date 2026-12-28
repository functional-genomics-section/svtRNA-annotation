#!/usr/bin/env bash
# Prepare a single-end library. The adapter must be specific to that library.
# Obtain FASTQ separately using SRA Toolkit or the original repository.
set -euo pipefail
if (( $# != 5 )); then
  echo "Usage: $0 RAW.fastq[.gz] ADAPTER_SEQUENCE BOWTIE2_INDEX OUTPUT_PREFIX THREADS" >&2
  exit 2
fi
raw=$1 adapter=$2 index=$3 out=$4 threads=$5
[[ -s "$raw" && -n "$adapter" && "$threads" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid inputs" >&2; exit 2; }
[[ ! -e "$out.trimmed.fastq.gz" && ! -e "$out.bam" ]] || { echo "Refusing to overwrite outputs" >&2; exit 2; }
for tool in cutadapt bowtie2 samtools; do command -v "$tool" >/dev/null; done
mkdir -p "$(dirname "$out")"
cutadapt -a "$adapter" -m 16 -M 100 -o "$out.trimmed.fastq.gz" "$raw" > "$out.cutadapt.log" 2>&1
bowtie2 -p "$threads" -x "$index" -U "$out.trimmed.fastq.gz" 2> "$out.bowtie2.log" \
  | samtools sort -@ "$threads" -o "$out.bam" -
samtools index "$out.bam"
