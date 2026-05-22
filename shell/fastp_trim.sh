#!/bin/bash
###############################################################################
# fastp — Trim Illumina PE reads for both A. insignis specimens
#
#   Ains_04   — assembly specimen (same individual as ONT data)
#   Ains_1_2  — second unrelated specimen (population genomics only)
#
# Input : /media/inter/SeqData/raw/Macrogen/Illumina/260526/reads/EN00011796/
#             <SAMPLE>_{1,2}.fastq.gz
# Output: data/Illumina/<SAMPLE>/<SAMPLE>_{1,2}_trimmed.fastq.gz
#         data/Illumina/<SAMPLE>/<SAMPLE>_merged.fastq.gz
#         data/Illumina/<SAMPLE>/<SAMPLE>.{html,json}
#
# Submit: qsub shell/fastp_trim.sh
###############################################################################

#PBS -N fastp_trim
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/fastp_trim.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=100gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"
ILL_READS="/media/inter/SeqData/raw/Macrogen/Illumina/260526/reads/EN00011796"
THREADS=100

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate fastp_1.0.1

for SAMPLE in Ains_04 Ains_1_2; do
    mkdir -p "${DATA}/Illumina/${SAMPLE}"
    echo ">>> Trimming ${SAMPLE}..."
    fastp \
        -i "${ILL_READS}/${SAMPLE}_1.fastq.gz" \
        -I "${ILL_READS}/${SAMPLE}_2.fastq.gz" \
        -o "${DATA}/Illumina/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz" \
        -O "${DATA}/Illumina/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz" \
        --merge \
        --merged_out "${DATA}/Illumina/${SAMPLE}/${SAMPLE}_merged.fastq.gz" \
        --length_required 25 \
        --dedup \
        --trim_poly_g \
        --html "${DATA}/Illumina/${SAMPLE}/${SAMPLE}.html" \
        --json "${DATA}/Illumina/${SAMPLE}/${SAMPLE}.json" \
        --detect_adapter_for_pe \
        --thread "${THREADS}"
    echo ">>> Done: ${SAMPLE}"
done

conda deactivate

echo "fastp trimming complete."
echo "  Ains_04  → ${DATA}/Illumina/Ains_04/"
echo "  Ains_1_2 → ${DATA}/Illumina/Ains_1_2/"
