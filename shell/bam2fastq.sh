#!/bin/bash
###############################################################################
# BAM → FASTQ conversion — Ardea insignis ONT basecalled data
#
# Converts Dorado BAM (heron_called.bam) to gzipped FASTQ for downstream
# assembly with AutDeNovo.
#
# Input : ${SEQDATA}/heron_called.bam
# Output: ${SEQDATA}/ardeainsignis.fastq.gz
#
# Submit: qsub shell/bam2fastq.sh
###############################################################################

#PBS -N bam2fastq
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/bam2fastq.log
#PBS -j oe
#PBS -l select=1:ncpus=20:mem=50gb

set -euo pipefail

SEQDATA="/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado"
BAM="${SEQDATA}/heron_called.bam"
FASTQ="${SEQDATA}/ardeainsignis.fastq.gz"

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate busco_6.0.0

echo "Converting BAM → FASTQ..."
samtools fastq -@ 20 "${BAM}" \
    | pigz -p 20 > "${FASTQ}"

conda deactivate

echo "Done: ${FASTQ}"
