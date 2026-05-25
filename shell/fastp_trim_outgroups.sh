#!/bin/bash
###############################################################################
# fastp — Trim Illumina/DNBSEQ PE reads for outgroup PSMC samples
#
# Samples:
#   Aher_1  — Ardea herodias  SRR18034035  (Illumina NovaSeq)
#   Aher_2  — Ardea herodias  SRR18034036  (Illumina NovaSeq)
#   Acin_1  — Ardea cinerea   SRR18034047  (Illumina NovaSeq)
#   Acin_2  — Ardea cinerea   SRR31729374  (DNBSEQ-T7; adapter auto-detected)
#
# Input : data/Illumina/<SAMPLE>/<SAMPLE>_{1,2}.fastq.gz
# Output: data/Illumina/<SAMPLE>/<SAMPLE>_{1,2}_trimmed.fastq.gz
#         data/Illumina/<SAMPLE>/<SAMPLE>.{html,json}
#
# Next step: qsub shell/qsub_ecmsd_outgroups.sh, then qsub shell/popgen_map_outgroups.sh
#
# Submit: qsub shell/fastp_trim_outgroups.sh
###############################################################################

#PBS -N fastp_trim_outgroups
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/fastp_trim_outgroups.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=100gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data/Illumina"
THREADS=100

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate fastp_1.0.1

for SAMPLE in Aher_1 Aher_2 Acin_1 Acin_2; do

    R1="${DATA}/${SAMPLE}/${SAMPLE}_1.fastq.gz"
    R2="${DATA}/${SAMPLE}/${SAMPLE}_2.fastq.gz"
    T1="${DATA}/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz"
    T2="${DATA}/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz"

    if [ ! -f "${R1}" ] || [ ! -f "${R2}" ]; then
        echo "ERROR: Raw reads missing for ${SAMPLE}. Run download_outgroup_sra.sh first."
        exit 1
    fi

    if [ -f "${T1}" ] && [ -f "${T2}" ]; then
        echo "Trimmed reads already exist for ${SAMPLE} — skipping"
        continue
    fi

    echo ">>> Trimming ${SAMPLE}..."
    fastp \
        -i "${R1}" \
        -I "${R2}" \
        -o "${T1}" \
        -O "${T2}" \
        --length_required 25 \
        --dedup \
        --trim_poly_g \
        --html "${DATA}/${SAMPLE}/${SAMPLE}.html" \
        --json "${DATA}/${SAMPLE}/${SAMPLE}.json" \
        --detect_adapter_for_pe \
        --thread "${THREADS}"

    echo ">>> Done: ${SAMPLE}"

done

conda deactivate

echo ""
echo "==================================================================="
echo "fastp trimming complete for outgroup samples."
echo "Next: qsub shell/qsub_ecmsd_outgroups.sh"
echo "Then: qsub shell/popgen_map_outgroups.sh"
echo "==================================================================="
