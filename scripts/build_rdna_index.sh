#!/usr/bin/env bash
# Human rDNA complete repeating unit (GenBank U13369.1: 18S, 5.8S, 28S and spacer)
# and a Salmon index of it, to measure 18S/28S rRNA missing from the Ensembl index.
set -euo pipefail
command -v salmon >/dev/null || { echo "Run 'conda activate salmon' first"; exit 1; }

fa="data/ref/rdna_U13369.fa"
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=U13369.1&rettype=fasta&retmode=text" -o "$fa"

# Check: one sequence of 42,999 bases
[ "$(grep -c '>' "$fa")" -eq 1 ] || { echo "Expected one sequence in $fa"; exit 1; }
[ "$(grep -v '>' "$fa" | tr -d '\n' | wc -c)" -eq 42999 ] || { echo "Unexpected length for $fa"; exit 1; }

salmon index -t "$fa" -i data/ref/salmon_index_rdna -k 31