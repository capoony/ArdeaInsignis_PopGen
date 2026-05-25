#!/bin/bash
###############################################################################
# ECMSD taxonomic screen — outgroup Illumina/DNBSEQ reads (contamination check)
#
# Samples:
#   Aher_1  — Ardea herodias
#   Aher_2  — Ardea herodias
#   Acin_1  — Ardea cinerea
#   Acin_2  — Ardea cinerea
#
# Input : data/Illumina/<SAMPLE>/<SAMPLE>_{1,2}_trimmed.fastq.gz
# Output: results/ECMSD/<SAMPLE>/
#
# Submit: qsub shell/qsub_ecmsd_outgroups.sh
###############################################################################

#PBS -N ECMSD_outgroups
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/ECMSD_outgroups.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=100gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data/Illumina"
RESULTS="${WD}/results/ECMSD"
ECMSD_SH="/media/inter/pipelines/ECMSD/shell/ECMSD.sh"
THREADS=100

for SAMPLE in Aher_1 Aher_2 Acin_1 Acin_2; do

    IN1="${DATA}/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz"
    IN2="${DATA}/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz"
    OUTDIR="${RESULTS}/${SAMPLE}"

    if [ ! -f "${IN1}" ] || [ ! -f "${IN2}" ]; then
        echo "ERROR: Trimmed reads missing for ${SAMPLE}. Run fastp_trim_outgroups.sh first."
        exit 1
    fi

    if [ -f "${OUTDIR}/mapping/Mito_summary.ref_summary.txt" ]; then
        echo ">>> ECMSD already completed for ${SAMPLE} — skipping"
        continue
    fi

    mkdir -p "${OUTDIR}"

    echo ">>> Running ECMSD for ${SAMPLE}..."
    bash "${ECMSD_SH}" \
        --fwd "${IN1}" \
        --rev "${IN2}" \
        --out "${OUTDIR}" \
        --threads "${THREADS}" \
        --cov-threshold 10 \
        --top-n 25 \
        --mapping_quality 20 \
        --taxonomic-hierarchy genus \
        --force

    echo ">>> Done: ${SAMPLE}"

done

echo ""
echo "==================================================================="
echo "ECMSD screening complete for outgroup samples."
echo "Results: ${RESULTS}/<SAMPLE>/"
echo "Next: qsub shell/popgen_map_outgroups.sh"
echo "==================================================================="
