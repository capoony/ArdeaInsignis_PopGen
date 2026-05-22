#!/bin/bash
###############################################################################
# Prepare bgzip reference + map trimmed Illumina PE reads to scaffolded genome
# (RagTag pseudochromosomes)
#
# Consolidates former popgen_map_scaffold.sh (reference prep only) and
# popgen_map_illumina.sh. ONT mapping is no longer performed.
#
# Samples:
#   Ains_04   — same individual as the ONT de novo assembly
#   Ains_1_2  — second A. insignis specimen (population genomics)
#
# Trimmed reads:  data/Illumina/<SAMPLE>/<SAMPLE>_{1,2}_trimmed.fastq.gz
#                 (produced by Step 7b in main.sh using fastp)
#
# Reference in:   results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta.gz
# Reference out:  results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz  (bgzip + .fai)
#
# Output per sample:
#   results/PopGen/mapping/<SAMPLE>_ILL_scaffold.bam  (sorted, markdup, indexed)
#   results/PopGen/mapping/<SAMPLE>_ILL_scaffold_flagstat.txt
#
# Used by: popgen_roh.sh, popgen_psmc.sh
#
# Submit: qsub shell/popgen_map_illumina.sh
###############################################################################

#PBS -N popgen_map_illumina
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_map_illumina.log
#PBS -j oe
#PBS -l select=1:ncpus=200:mem=200gb

set -euo pipefail

###############################################################################
# Paths
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"
OUTDIR="${WD}/results/PopGen/mapping"
LOGS="${WD}/logs"
THREADS=200

# Raw gzip-compressed reference (input for bgzip re-compression)
REF_GZ="${WD}/results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta.gz"
# bgzip-compressed reference (output; required by bcftools / samtools faidx)
REF_BGZ="${OUTDIR}/ragtag.scaffold.bgz.fa.gz"
REF_GZ="${WD}/results/denovo/results/scaffolding/ragtag/ragtag.scaffold.fasta.gz"

###############################################################################
# Environment  (minimap2 + samtools in busco_6.0.0)
###############################################################################

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate busco_6.0.0
export PATH="/opt/bioinformatics/bcftools-1.16:${PATH}"

mkdir -p "${OUTDIR}" "${LOGS}"

###############################################################################
# Sanity check: reference must already be bgzip-indexed
# (run popgen_map_scaffold.sh first if the ref is missing)
###############################################################################

if [ ! -f "${REF_BGZ}.fai" ]; then
    echo ""
    echo "Step 1: Re-compressing reference with bgzip..."
    zcat "${REF_GZ}" | bgzip -@ "${THREADS}" > "${REF_BGZ}"
    samtools faidx "${REF_BGZ}"
    echo "  Done: ${REF_BGZ}"
    echo "  Index: ${REF_BGZ}.fai"
else
    echo "Step 1: bgzip reference already exists — skipping"
fi

echo "==================================================================="
echo "Illumina reads → scaffolded genome mapping"
echo "Reference : ${REF_BGZ}"
echo "Threads   : ${THREADS}"
echo "Samples   : Ains_04  Ains_1_2"
echo "==================================================================="

###############################################################################
# Map each sample
###############################################################################

for SAMPLE in Ains_04 Ains_1_2; do

    R1="${DATA}/Illumina/${SAMPLE}/${SAMPLE}_1_trimmed.fastq.gz"
    R2="${DATA}/Illumina/${SAMPLE}/${SAMPLE}_2_trimmed.fastq.gz"
    BAM_OUT="${OUTDIR}/${SAMPLE}_ILL_scaffold.bam"
    FLAGSTAT="${OUTDIR}/${SAMPLE}_ILL_scaffold_flagstat.txt"

    echo ""
    echo "-------------------------------------------------------------------"
    echo "Sample: ${SAMPLE}"
    echo "  R1: ${R1}"
    echo "  R2: ${R2}"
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

    ###########################################################################
    # Map with minimap2 (short-read mode: sr), sort, fixmate, markdup, index
    # samtools markdup requires the MC tag added by samtools fixmate;
    # fixmate requires reads in query-name order, so the pipeline is:
    #   minimap2 → name-sort → fixmate → coordinate-sort → markdup
    ###########################################################################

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

    echo "  Step 2: Running fixmate (adds MC + ms tags required by markdup)..."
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

    ###########################################################################
    # Mapping statistics
    ###########################################################################

    echo "  Step 6: Flagstat summary..."
    samtools flagstat -@ "${THREADS}" "${BAM_OUT}" > "${FLAGSTAT}"
    cat "${FLAGSTAT}"

    echo ""
    echo "  Done: ${SAMPLE}"
    echo "    BAM   : ${BAM_OUT}"
    echo "    Stats : ${FLAGSTAT}"

done  # for SAMPLE in Ains_04 Ains_1_2

conda deactivate

echo ""
echo "==================================================================="
echo "Illumina mapping complete."
echo "  Outputs in: ${OUTDIR}/"
echo "  BAMs ready for: popgen_roh.sh  popgen_psmc.sh"
echo "==================================================================="
