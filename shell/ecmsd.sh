#!/bin/bash
###############################################################################
# ECMSD taxonomic screen — Ardea insignis ONT reads (contamination check)
#
# Documentation: https://github.com/nhmvienna/ECMSD
#
# Input : data/ONT/ArdeaInsignis_ont.fq.gz
# Output: results/ECMSD/
#
# Submit: qsub shell/ecmsd.sh
###############################################################################

#PBS -N ecmsd
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/ecmsd.log
#PBS -j oe
#PBS -l select=1:ncpus=20:mem=100gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"

bash "/media/inter/pipelines/ECMSD/shell/ECMSD.sh" \
    --fwd "${WD}/data/ONT/ArdeaInsignis_ont.fq.gz" \
    --out "${WD}/results/ECMSD" \
    --threads 20 \
    --cov-threshold 10 \
    --score-ratio 0.9 \
    --min-score 20 \
    --max-secondary 10 \
    --top-n 25 \
    --mapping_quality 20 \
    --taxonomic-hierarchy genus \
    --force

echo "ECMSD done. Results: ${WD}/results/ECMSD/"
