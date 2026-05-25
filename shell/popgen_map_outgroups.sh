#!/bin/bash
###############################################################################
# Map outgroup Illumina/DNBSEQ reads to the Ardea cinerea reference genome
# (GCA_982553185.1) — used for BOTH A. herodias and A. cinerea samples.
#
# Using a congeneric reference avoids the reference bias that occurs when
# divergent reads are mapped to the A. insignis assembly: mismatches relative
# to a heterologous reference suppress heterozygosity calls and produce
# artefactual PSMC patterns (apparent recent bottlenecks / crashes).
# A. cinerea is the closest available chromosome-level Ardea assembly.
#
# Samples:
#   Aher_1  — Ardea herodias  SRR18034035
#   Aher_2  — Ardea herodias  SRR18034036
#   Acin_1  — Ardea cinerea   SRR18034047
#   Acin_2  — Ardea cinerea   SRR31729374  (DNBSEQ-T7; -x sr works for both)
#
# Reference: data/reference_genomes/Ardea_cinerea_GCA_982553185.1/
#              Ardea_cinerea_GCA_982553185.1.fna.gz  (bgzip-recompressed here)
#
# Output per sample:
#   results/PopGen/PSMC_outgroups/mapping/<SAMPLE>_ILL_Acin_ref.bam
#   results/PopGen/PSMC_outgroups/mapping/<SAMPLE>_ILL_Acin_ref_flagstat.txt
#
# Workflow mirrors popgen_map_illumina.sh exactly:
#   minimap2 -x sr → name-sort → fixmate → coord-sort → markdup → index
#
# Used by: popgen_psmc_outgroups.sh
#
# Submit: qsub shell/popgen_map_outgroups.sh
###############################################################################

#PBS -N popgen_map_outgroups
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_map_outgroups.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=200gb

set -euo pipefail

###############################################################################
# Paths
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data/Illumina"
OUTDIR="${WD}/results/PopGen/PSMC_outgroups/mapping"
LOGS="${WD}/logs"
THREADS=100

# Ardea cinerea reference (GCA_982553185.1) — used for all outgroup samples
# to avoid reference bias from mapping to the heterologous A. insignis assembly.
REF_GZ="${WD}/data/reference_genomes/Ardea_cinerea_GCA_982553185.1/Ardea_cinerea_GCA_982553185.1.fna.gz"
REF_BGZ="${OUTDIR}/Ardea_cinerea_GCA_982553185.1.bgz.fa.gz"

###############################################################################
# Environment
###############################################################################

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate busco_6.0.0

mkdir -p "${OUTDIR}" "${LOGS}"

###############################################################################
# Step 0: bgzip-recompress + index the A. cinerea reference (once only)
###############################################################################

if [ ! -f "${REF_BGZ}.fai" ]; then
    echo "Step 0: bgzip-recompressing A. cinerea reference..."
    zcat "${REF_GZ}" | bgzip -@ "${THREADS}" > "${REF_BGZ}"
    samtools faidx "${REF_BGZ}"
    echo "  Done: ${REF_BGZ}"
else
    echo "Step 0: A. cinerea bgzip reference already exists — skipping"
fi

echo "==================================================================="
echo "Outgroup Illumina reads → Ardea cinerea reference (GCA_982553185.1)"
echo "Reference : ${REF_BGZ}"
echo "Threads   : ${THREADS}"
echo "Samples   : Aher_1  Aher_2  Acin_1  Acin_2"
echo "==================================================================="

###############################################################################
# Map each sample
###############################################################################

for SAMPLE in Aher_1 Aher_2 Acin_1 Acin_2; do

    R1="${DATA}/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz"
    R2="${DATA}/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz"
    BAM_OUT="${OUTDIR}/${SAMPLE}_ILL_Acin_ref.bam"
    FLAGSTAT="${OUTDIR}/${SAMPLE}_ILL_Acin_ref_flagstat.txt"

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

done  # for SAMPLE

conda deactivate

echo ""
echo "==================================================================="
echo "Outgroup mapping complete (A. cinerea reference)."
echo "  Reference : ${REF_BGZ}"
echo "  Outputs in: ${OUTDIR}/"
echo "  BAMs ready for: popgen_psmc_outgroups.sh"
echo "==================================================================="
