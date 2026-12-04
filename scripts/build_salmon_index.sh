#!/usr/bin/env bash
set -euo pipefail

ENSEMBL="https://ftp.ensembl.org/pub/release-92"
mkdir -p data/ref
cd data/ref

wget -nc "$ENSEMBL/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"
wget -nc "$ENSEMBL/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz"
wget -nc "$ENSEMBL/gtf/homo_sapiens/Homo_sapiens.GRCh38.92.gtf.gz"

cat Homo_sapiens.GRCh38.cdna.all.fa.gz Homo_sapiens.GRCh38.ncrna.fa.gz > transcriptome_ens92.fa.gz

salmon index -t transcriptome_ens92.fa.gz -i salmon_index_ens92 -k 31 -p 8