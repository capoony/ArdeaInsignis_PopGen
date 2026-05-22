#!/bin/bash
###############################################################################
# De novo assembly — Ardea insignis ONT reads via AutDeNovo
#
# Documentation: https://github.com/nhmvienna/AutDeNovo
#
# Input : ${SEQDATA}/ardeainsignis.fastq.gz
# Output: results/denovo/
#
# Submit: qsub shell/autdenovo.sh
###############################################################################

#PBS -N autdenovo
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/autdenovo.log
#PBS -j oe
#PBS -l select=1:ncpus=220:mem=1200gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
OUT="${WD}/results/denovo"
FASTQ="/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado/ardeainsignis.fastq.gz"

/media/inter/pipelines/AutDeNovo/AutDeNovo_exp.sh \
    Name=ArdeaInsignis \
    OutputFolder="${OUT}" \
    ONT="${FASTQ}" \
    threads=220 \
    RAM=200 \
    RAMAssembly=1200 \
    decont=no \
    SmudgePlot=no \
    BLASTdb=/media/scratch/NCBI_nt_DB_210714/nt \
    BuscoDB=vertebrata_odb10 \
    Taxdump=/media/scratch/NCBI_taxdump/ \
    Racon=4

echo "AutDeNovo done. Output: ${OUT}"
