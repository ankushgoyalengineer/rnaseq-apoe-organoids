#!/usr/bin/env bash
set -euo pipefail

mkdir -p results/fastqc results/multiqc
fastqc -t 8 --outdir results/fastqc data/fastq/*.fastq.gz
multiqc results/fastqc -o results/multiqc