#!/usr/bin/env bash
set -euo pipefail
# Built from the index FASTA headers, not the GTF: the FASTA includes 20,720 transcripts
# on alternative loci that the GTF does not describe, and every index transcript needs a gene.

tsv="data/ref/tx2gene_ens92.tsv"

zcat data/ref/transcriptome_ens92.fa.gz | grep '^>' \
  | awk '{tx = substr($1, 2)
          for (i = 2; i <= NF; i++) if ($i ~ /^gene:/) { g = substr($i, 6); sub(/\.[0-9]+$/, "", g) }
          print tx "\t" g}' \
  > "$tsv"

[ "$(wc -l < "$tsv")" -eq 223367 ] || { echo "Expected 223,367 transcripts"; exit 1; }
[ "$(cut -f1 "$tsv" | sort -u | wc -l)" -eq 223367 ] || { echo "Duplicate transcript IDs"; exit 1; }
[ "$(awk -F'\t' '$2 == ""' "$tsv" | wc -l)" -eq 0 ] || { echo "Transcripts without a gene"; exit 1; }
echo "tx2gene OK: $(cut -f2 "$tsv" | sort -u | wc -l) genes"