#!/bin/bash
###############################################################################
# Illumina polishing of ONT assembly — 2 rounds of Racon
#
# Uses Ains_04 trimmed PE reads (same individual as ONT assembly).
# Logic follows AutDeNovo/FullPipeline_exp/racon.sh:
#   minimap2 -x sr → PAF → racon; repeat x RACON_ROUNDS
#
# Input : results/denovo/output/ArdeaInsignis_ONT.fa(.gz)
#         data/Illumina/Ains_04/Ains_04_{1,2}_trimmed.fastq.gz
#           (produced by fastp_trim.sh)
# Output: results/denovo/output/ArdeaInsignis_ONT_ILL.fa
#
# Submit: qsub shell/racon_ill_polish.sh
###############################################################################

#PBS -N racon_ill_polish
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/racon_ill_polish.log
#PBS -j oe
#PBS -l select=1:ncpus=150:mem=600gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"
OUT="${WD}/results/denovo"

RACON_ENV_DIR="/media/inter/pipelines/AutDeNovo/envs"
RACON_DIR="${OUT}/results/Racon"
ASSEMBLY_FA="${OUT}/output/ArdeaInsignis_ONT.fa"
POLISHED_FA="${OUT}/output/ArdeaInsignis_ONT_ILL.fa"
ILL_FQ="${RACON_DIR}/Ains_04_Ill.fq.gz"
RACON_ROUNDS=2
THREADS=150

mkdir -p "${RACON_DIR}"

source /opt/anaconda3/etc/profile.d/conda.sh

###############################################################################
# 1. Decompress ONT assembly if needed
###############################################################################

if [ ! -f "${ASSEMBLY_FA}" ]; then
    echo ">>> Decompressing ONT assembly..."
    zcat "${ASSEMBLY_FA}.gz" > "${ASSEMBLY_FA}"
fi

# POLISHED_FA starts as a copy of the ONT assembly (only if not already present
# from a previous run — avoids overwriting a partially polished assembly)
if [ ! -s "${POLISHED_FA}" ]; then
    cp "${ASSEMBLY_FA}" "${POLISHED_FA}"
fi

###############################################################################
# 2. Prepare reads — skip if combined FASTQ already exists from a prior run
###############################################################################

if [ ! -s "${ILL_FQ}" ]; then
    echo ">>> Preparing Ains_04 Illumina reads for Racon..."
    conda activate "${RACON_ENV_DIR}/pigz"

    pigz -p "${THREADS}" -dc "${DATA}/Illumina/Ains_04/Ains_04_1_trimmed.fastq.gz" \
        | sed 's/ 1:.*/\/1/g' \
        | pigz -p "${THREADS}" > "${ILL_FQ}"

    pigz -p "${THREADS}" -dc "${DATA}/Illumina/Ains_04/Ains_04_2_trimmed.fastq.gz" \
        | sed 's/ 2:.*/\/2/g' \
        | pigz -p "${THREADS}" >> "${ILL_FQ}"

    # Merged reads: fastp already stitched overlapping pairs — append as-is
    pigz -p "${THREADS}" -dc "${DATA}/Illumina/Ains_04/Ains_04_merged.fastq.gz" \
        | pigz -p "${THREADS}" >> "${ILL_FQ}"

    conda deactivate
    echo ">>> Reads ready: ${ILL_FQ}"
else
    echo ">>> Reads already exist — skipping preparation (${ILL_FQ})"
fi

###############################################################################
# 3. Round 1 — reuse existing PAF from the killed run; only run racon
###############################################################################

echo ">>> Racon Illumina polishing — round 1/${RACON_ROUNDS}..."

if [ -s "${RACON_DIR}/temp_reads_to_draft.paf" ]; then
    echo "    Existing PAF found — skipping minimap2 for round 1"
else
    echo "    No PAF found — running minimap2 for round 1..."
    conda activate "${RACON_ENV_DIR}/minimap"
    minimap2 \
        -x sr \
        -t "${THREADS}" \
        "${POLISHED_FA}" \
        "${ILL_FQ}" \
        > "${RACON_DIR}/temp_reads_to_draft.paf"
    conda deactivate
fi

conda activate "${RACON_ENV_DIR}/racon"
racon \
    -t "${THREADS}" \
    "${ILL_FQ}" \
    "${RACON_DIR}/temp_reads_to_draft.paf" \
    "${POLISHED_FA}" \
    > "${RACON_DIR}/temp_draft_new.fa"
conda deactivate

mv "${RACON_DIR}/temp_draft_new.fa" "${POLISHED_FA}"
rm -f "${RACON_DIR}/temp_reads_to_draft.paf"
echo "    Round 1 done."

###############################################################################
# 4. Rounds 2..N — full minimap2 + racon from scratch
###############################################################################

for (( i=2; i<=${RACON_ROUNDS}; i++ )); do
    echo ">>> Racon Illumina polishing — round ${i}/${RACON_ROUNDS}..."

    conda activate "${RACON_ENV_DIR}/minimap"
    minimap2 \
        -x sr \
        -t "${THREADS}" \
        "${POLISHED_FA}" \
        "${ILL_FQ}" \
        > "${RACON_DIR}/temp_reads_to_draft.paf"
    conda deactivate

    conda activate "${RACON_ENV_DIR}/racon"
    racon \
        -t "${THREADS}" \
        "${ILL_FQ}" \
        "${RACON_DIR}/temp_reads_to_draft.paf" \
        "${POLISHED_FA}" \
        > "${RACON_DIR}/temp_draft_new.fa"
    conda deactivate

    mv "${RACON_DIR}/temp_draft_new.fa" "${POLISHED_FA}"
    rm -f "${RACON_DIR}/temp_reads_to_draft.paf"
    echo "    Round ${i} done."
done

###############################################################################
# 4. Clean up
###############################################################################

rm -f "${ILL_FQ}" "${RACON_DIR}/temp_reads_to_draft.paf"

echo ""
echo "==================================================================="
echo "Illumina polishing complete."
echo "  Rounds   : ${RACON_ROUNDS}"
echo "  Output   : ${POLISHED_FA}"
echo "==================================================================="
