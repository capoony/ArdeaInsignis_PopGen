#!/bin/bash
###############################################################################
# NanoPlot QC — Ardea insignis ONT data
#
# Input : heron_called.tsv  (Dorado summary; basecalling done on Node02)
# Output: ${SEQDATA}/Nanoplot/
#
# Submit: qsub shell/nanoplot.sh
###############################################################################

#PBS -N nanoplot
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/nanoplot.log
#PBS -j oe
#PBS -l select=1:ncpus=20:mem=50gb

set -euo pipefail

SEQDATA="/media/inter/SeqData/raw/MinION/20260505_WhiteBelliedHeron/dorado"
TSV="${SEQDATA}/heron_called.tsv"

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate nanoplot_1.39.0

NanoPlot \
    -t 20 \
    --summary "${TSV}" \
    --plots dot \
    -o "${SEQDATA}/Nanoplot/"

conda deactivate

echo "NanoPlot done. Output: ${SEQDATA}/Nanoplot/"
