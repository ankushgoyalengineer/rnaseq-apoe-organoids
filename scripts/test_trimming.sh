#!/usr/bin/env bash
set -euo pipefail

if ! command -v salmon &> /dev/null; then
    echo "Error: Run 'conda activate salmon' first." >&2
    exit 1
fi

echo "Salmon found: $(salmon --version)"

if ! command -v fastp &> /dev/null; then
    echo "Error: fastp is not installed or not in the active environment." >&2
    exit 1
fi

echo "fastp found: $(fastp --version 2>&1)"

mkdir -p data/trimmed
mkdir -p results/fastp
mkdir -p results/salmon_trimmed


fastp \
  -i data/fastq/SRR7586682_1.fastq.gz \
  -I data/fastq/SRR7586682_2.fastq.gz \
  -o data/trimmed/SRR7586682_1.fastq.gz \
  -O data/trimmed/SRR7586682_2.fastq.gz \
  --detect_adapter_for_pe \
  -Q \
  -w 8 \
  -h results/fastp/SRR7586682.html \
  -j results/fastp/SRR7586682.json


salmon quant -i data/ref/salmon_index_ens92 -l A \
        -1 "data/trimmed/SRR7586682_1.fastq.gz" \
        -2 "data/trimmed/SRR7586682_2.fastq.gz" \
        -p 8 --gcBias --seqBias \
        -o "results/salmon_trimmed/SRR7586682"