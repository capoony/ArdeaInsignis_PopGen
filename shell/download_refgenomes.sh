#!/bin/bash
###############################################################################
# Download chromosome-scale reference genomes for scaffolding + BUSCO
#
# Downloads:
#   Gorsachius magnificus  (GCA_034008185.1)
#   Egretta eulophotes     (GCA_056459225.1)
#
# Output: data/Gorsachius_magnificus/  data/Egretta_eulophotes/
#
# Submit: qsub shell/download_refgenomes.sh
###############################################################################

#PBS -N download_refgenomes
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/download_refgenomes.log
#PBS -j oe
#PBS -l select=1:ncpus=2:mem=8gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"

mkdir -p "${DATA}/Gorsachius_magnificus"
wget -q --show-progress \
    -O "${DATA}/Gorsachius_magnificus/Gorsachius_magnificus.fna.gz" \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/034/008/185/GCA_034008185.1_SYSU_GOM/GCA_034008185.1_SYSU_GOM_genomic.fna.gz"
echo "Downloaded: Gorsachius_magnificus"

mkdir -p "${DATA}/Egretta_eulophotes"
wget -q --show-progress \
    -O "${DATA}/Egretta_eulophotes/Egretta_eulophotes.fna.gz" \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/056/459/225/GCA_056459225.1_EgrEul1.0/GCA_056459225.1_EgrEul1.0_genomic.fna.gz"
echo "Downloaded: Egretta_eulophotes"

echo "All reference genomes downloaded to ${DATA}/"
