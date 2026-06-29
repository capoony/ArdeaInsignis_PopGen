#!/bin/bash
###############################################################################
# Map outgroup Illumina reads to the A. insignis ragtag scaffold reference
# for the stringent outgroup PSMC rerun.
#
# Samples:
#   Aher_1
#   Aher_2
#
# Reference:
#   results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta
#
# Output per sample:
#   results/PopGen/PSMC_outgroups/mapping/<SAMPLE>_ILL_Ains_ref.bam
#   results/PopGen/PSMC_outgroups/mapping/<SAMPLE>_ILL_Ains_ref_flagstat.txt
#
# Submit: qsub shell/popgen_map_outgroups_ains_ref.sh
###############################################################################

#PBS -N popgen_map_outgroups_ains
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_map_outgroups_ains_ref.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=200gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data/Illumina"
OUTDIR="${WD}/results/PopGen/PSMC_outgroups/mapping"
LOGS="${WD}/logs"
THREADS=100

REF_FA="${WD}/results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta"
REF_BGZ="${OUTDIR}/ragtag.scaffold.bgz.fa.gz"

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate busco_6.0.0
export PATH="/opt/bioinformatics/bcftools-1.16:${PATH}"

mkdir -p "${OUTDIR}" "${LOGS}"

if [ ! -f "${REF_BGZ}.fai" ]; then
    echo "Step 0: bgzip-recompressing A. insignis ragtag reference..."
    bgzip -@ "${THREADS}" -c "${REF_FA}" > "${REF_BGZ}"
    samtools faidx "${REF_BGZ}"
    echo "  Done: ${REF_BGZ}"
else
    echo "Step 0: A. insignis bgzip reference already exists — skipping"
fi

echo "==================================================================="
echo "Outgroup Illumina reads → A. insignis ragtag reference"
echo "Reference : ${REF_BGZ}"
echo "Threads   : ${THREADS}"
echo "Samples   : Aher_1  Aher_2"
echo "==================================================================="

for SAMPLE in Aher_1 Aher_2; do

    R1="${DATA}/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz"
    R2="${DATA}/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz"
    BAM_OUT="${OUTDIR}/${SAMPLE}_ILL_Ains_ref.bam"
    FLAGSTAT="${OUTDIR}/${SAMPLE}_ILL_Ains_ref_flagstat.txt"

    echo ""
    echo "-------------------------------------------------------------------"
    echo "Sample: ${SAMPLE}"
    echo "  R1 : ${R1}"
    echo "  R2 : ${R2}"
    echo "  Out: ${BAM_OUT}"
    echo "-------------------------------------------------------------------"

    if [ ! -f "${R1}" ] || [ ! -f "${R2}" ]; then
        echo "ERROR: trimmed reads missing for ${SAMPLE}."
        echo "  Expected: ${R1}"
        echo "            ${R2}"
        exit 1
    fi

    if [ -f "${BAM_OUT}.bai" ]; then
        echo "  BAM already exists and is indexed — skipping ${SAMPLE}"
        continue
    fi

    echo "  Step 1: Mapping with minimap2 -x sr (name-sorted)..."
    minimap2 \
        -ax sr \
        -t "${THREADS}" \
        --MD \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        "${REF_BGZ}" \
        "${R1}" "${R2}" \
        | samtools sort \
            -n \
            -@ "${THREADS}" \
            -m 2G \
            -o "${BAM_OUT}.namesort.bam" \
            -

    echo "  Step 2: Running fixmate..."
    samtools fixmate \
        -m \
        -@ "${THREADS}" \
        "${BAM_OUT}.namesort.bam" \
        "${BAM_OUT}.fixmate.bam"

    rm -f "${BAM_OUT}.namesort.bam"

    echo "  Step 3: Coordinate-sorting after fixmate..."
    samtools sort \
        -@ "${THREADS}" \
        -m 2G \
        -o "${BAM_OUT}.coordsort.bam" \
        "${BAM_OUT}.fixmate.bam"

    rm -f "${BAM_OUT}.fixmate.bam"

    echo "  Step 4: Marking duplicates..."
    samtools markdup \
        -@ "${THREADS}" \
        "${BAM_OUT}.coordsort.bam" \
        "${BAM_OUT}"

    rm -f "${BAM_OUT}.coordsort.bam"

    echo "  Step 5: Indexing BAM..."
    samtools index -@ "${THREADS}" "${BAM_OUT}"

    echo "  Step 6: Flagstat summary..."
    samtools flagstat -@ "${THREADS}" "${BAM_OUT}" > "${FLAGSTAT}"
    cat "${FLAGSTAT}"

    echo ""
    echo "  Done: ${SAMPLE}"

done

conda deactivate

echo ""
echo "==================================================================="
echo "Outgroup mapping complete (A. insignis ragtag reference)."
echo "  Reference : ${REF_BGZ}"
echo "  Outputs in: ${OUTDIR}/"
echo "  BAMs ready for: popgen_psmc_outgroups_stringent_ains_ref.sh"
echo "==================================================================="
