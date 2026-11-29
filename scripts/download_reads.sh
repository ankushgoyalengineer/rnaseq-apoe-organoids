#!/usr/bin/env bash
set -euo pipefail

runs="SRR7586681 SRR7586682 SRR7586683 SRR7586684 SRR7586685 SRR7586686"

for run in $runs; do
    echo "=== $run ==="
    prefetch "$run" -O data/sra
    fasterq-dump "data/sra/$run/$run.sra" --split-3 --threads 8 -O data/fastq --temp data/tmp
    pigz -p 8 data/fastq/${run}_*.fastq
    rm -r "data/sra/$run"
done