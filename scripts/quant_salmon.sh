#!/usr/bin/env bash
set -euo pipefail
command -v salmon >/dev/null || { echo "Run 'conda activate salmon' first"; exit 1; }
mkdir -p results/salmon
runs="SRR7586681 SRR7586682 SRR7586683 SRR7586684 SRR7586685 SRR7586686"

for run in $runs; do
    echo "=== $run ==="
    salmon quant -i data/ref/salmon_index_ens92 -l A \
        -1 "data/fastq/${run}_1.fastq.gz" \
        -2 "data/fastq/${run}_2.fastq.gz" \
        -p 8 --gcBias --seqBias \
        -o "results/salmon/$run"
done
