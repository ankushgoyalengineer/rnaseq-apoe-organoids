#!/usr/bin/env bash
# Lists of rRNA transcript IDs (no version suffix) from the Ensembl 92 annotation.
set -euo pipefail
gtf="data/ref/Homo_sapiens.GRCh38.92.gtf.gz"

# All rRNA: nuclear (rRNA) and mitochondrial (Mt_rRNA)
zcat "$gtf" | awk '$3 == "transcript"' \
    | grep -E 'transcript_biotype "(rRNA|Mt_rRNA)"' \
    | grep -o 'transcript_id "[^"]*"' | cut -d'"' -f2 \
    > data/ref/rrna_transcript_ids.txt

# Mitochondrial rRNA only
zcat "$gtf" | awk '$3 == "transcript"' \
    | grep 'transcript_biotype "Mt_rRNA"' \
    | grep -o 'transcript_id "[^"]*"' | cut -d'"' -f2 \
    > data/ref/mt_rrna_transcript_ids.txt

wc -l data/ref/rrna_transcript_ids.txt data/ref/mt_rrna_transcript_ids.txt   # expect 551 and 2