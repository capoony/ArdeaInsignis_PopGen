#!/bin/bash
###############################################################################
# Download Illumina WGS reads for outgroup species used in PSMC comparison
#
# Samples:
#   Aher_1  — Ardea herodias  SRX14186714 / SRR18034035  (Illumina NovaSeq; 6.5 Gb)
#   Aher_2  — Ardea herodias  SRX14186713 / SRR18034036  (Illumina NovaSeq; 6.8 Gb)
#   Acin_1  — Ardea cinerea   SRX14186702 / SRR18034047  (Illumina NovaSeq; 2.5 Gb)
#   Acin_2  — Ardea cinerea   SRX27091701 / SRR31729374  (DNBSEQ-T7; 77.3 Gb)
#
# NOTE: Acin_2 (SRR31729374) was sequenced on DNBSEQ-T7 (BGI/MGI platform), not
# Illumina.  Minimap2 -x sr (short-read mode) works for both; fastp adapter
# trimming is set to auto-detect.  The raw download is ~77 Gb; be sure to have
# sufficient disk space before submitting.
#
# Output:
#   data/Illumina/<SAMPLE>/<SAMPLE>_1.fastq.gz
#   data/Illumina/<SAMPLE>/<SAMPLE>_2.fastq.gz
#
# Next step: qsub shell/fastp_trim_outgroups.sh
#
# Submit: qsub shell/download_outgroup_sra.sh
###############################################################################

#PBS -N download_outgroup_sra
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/download_outgroup_sra.log
#PBS -j oe
#PBS -l select=1:ncpus=8:mem=32gb

set -euo pipefail

###############################################################################
# Paths
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data/Illumina"
PREFETCH="/opt/bioinformatics/sratoolkit.2.11.2/bin/prefetch"
FASTERQ="/opt/bioinformatics/sratoolkit.2.11.2/bin/fasterq-dump"
THREADS=8

# Sample → SRR mapping
declare -A SRR=(
    ["Aher_1"]="SRR18034035"   # A. herodias SRX14186714  (6.5 Gb compressed)
    ["Aher_2"]="SRR18034036"   # A. herodias SRX14186713  (6.8 Gb compressed)
    ["Acin_1"]="SRR18034047"   # A. cinerea  SRX14186702  (2.5 Gb compressed)
    ["Acin_2"]="SRR31729374"   # A. cinerea  SRX27091701  (77.3 Gb — DNBSEQ-T7; SUBSAMPLED)
)

# Acin_2 (SRR31729374) has 978.9M spots / 225.1G bases — far too large for PSMC.
# We subsample to MAX_SPOTS_ACIN2 spots during fasterq-dump (streaming, no full
# prefetch).  108M spots × ~462 bp/spot ≈ 50G bases → ~25 Gb bgzip output,
# giving roughly 20–30× genome coverage on the A. insignis reference (~1.2 Gb).
MAX_SPOTS_ACIN2=108000000

###############################################################################
# Download + convert each sample
###############################################################################

for SAMPLE in Aher_1 Aher_2 Acin_1 Acin_2; do

    RUN="${SRR[$SAMPLE]}"
    OUTDIR="${DATA}/${SAMPLE}"
    R1="${OUTDIR}/${SAMPLE}_1.fastq.gz"
    R2="${OUTDIR}/${SAMPLE}_2.fastq.gz"

    mkdir -p "${OUTDIR}"

    echo "==================================================================="
    echo "Sample : ${SAMPLE}  (${RUN})"
    echo "Output : ${OUTDIR}"
    echo "==================================================================="

    if [ -f "${R1}" ] && [ -f "${R2}" ]; then
        echo "  Reads already present — skipping ${SAMPLE}"
        continue
    fi

    if [ "${SAMPLE}" = "Acin_2" ]; then
        # ── Large DNBSEQ dataset: cap at MAX_SPOTS_ACIN2 spots ───────────────
        # fasterq-dump does not support --maxSpotId (v2.11.2).
        # fastq-dump (older tool, same toolkit) does support --maxSpotId and
        # streams directly from NCBI without downloading the full SRA first.
        # Output is plain FASTQ; we bgzip below.
        FASTQDUMP="$(dirname "${FASTERQ}")/fastq-dump"
        echo "  Acin_2: downloading first ${MAX_SPOTS_ACIN2} spots via fastq-dump..."
        "${FASTQDUMP}" \
            --split-files \
            --maxSpotId "${MAX_SPOTS_ACIN2}" \
            --outdir "${OUTDIR}" \
            "${RUN}"
    else
        # ── Standard samples: prefetch SRA → fasterq-dump ────────────────────
        echo "  Step 1: prefetch ${RUN}..."
        "${PREFETCH}" \
            --max-size 50G \
            --output-directory "${OUTDIR}" \
            "${RUN}"

        echo "  Step 2: fasterq-dump → paired FASTQ..."
        "${FASTERQ}" \
            --split-files \
            --threads "${THREADS}" \
            --temp "${OUTDIR}" \
            --outdir "${OUTDIR}" \
            "${OUTDIR}/${RUN}/${RUN}.sra"

        rm -rf "${OUTDIR}/${RUN}"   # remove prefetch SRA cache
    fi

    echo "  Compressing paired reads with bgzip..."
    bgzip -@ "${THREADS}" -c "${OUTDIR}/${RUN}_1.fastq" > "${R1}"
    bgzip -@ "${THREADS}" -c "${OUTDIR}/${RUN}_2.fastq" > "${R2}"

    rm -f "${OUTDIR}/${RUN}_1.fastq" "${OUTDIR}/${RUN}_2.fastq"

    echo "  Done: ${SAMPLE}"
    echo "    R1: ${R1}"
    echo "    R2: ${R2}"

done

echo ""
echo "==================================================================="
echo "All outgroup SRA downloads complete."
echo "Next: qsub shell/fastp_trim_outgroups.sh"
echo "==================================================================="
