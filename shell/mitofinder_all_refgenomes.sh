#!/usr/bin/env bash
###############################################################################
# MitoFinder — all reference genome assemblies (Ardeidae + outgroups)
#
# Iterates over every directory in data/reference_genomes/ and submits a
# qsub MitoFinder job (32 cores) for each assembly not yet completed.
#
# Excludes: Ardea_insignis (handled by mitofinder_ArdeaInsignis.sh)
# "Already done" = results/mitofinder/${LABEL}/ contains *mtDNA_contig*.fasta
#
# Output: results/mitofinder/${LABEL}/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
GENOME_DIR="${WD}/data/reference_genomes"
RESULTS="${WD}/results/mitofinder"
LOGS="${WD}/logs"
THREADS=32

MITOFINDER="/opt/bioinformatics/containers/mitofinder_v1.4.1.sif"
COMBINED_REF="${WD}/data/mito/refseq_genbank/all_references_combined.gb"

###############################################################################
# Sanity checks
###############################################################################

[ -f "${COMBINED_REF}" ] || {
    echo "ERROR: Combined reference GB not found: ${COMBINED_REF}"
    echo "       Run mitofinder_ArdeaAlba.sh (or mitofinder_ArdeaInsignis.sh)"
    echo "       first so the reference GenBank file is downloaded."
    exit 1
}

mkdir -p "${RESULTS}" "${LOGS}"

###############################################################################
# Loop over all assembly directories
###############################################################################

echo "==================================================================="
echo "MitoFinder — all Ardeidae + outgroup reference assemblies"
echo "==================================================================="
echo ""

SUBMITTED=0
SKIPPED=0
MISSING=0

for genome_dir in "${GENOME_DIR}"/*/; do
    label=$(basename "${genome_dir}")

    [ -d "${genome_dir}" ] || continue

    # Already done?
    contig=$(find "${RESULTS}/${label}" \
                  -name "*mtDNA_contig*.fasta" 2>/dev/null | head -1 || true)
    if [ -n "${contig}" ]; then
        echo "  ✓ already done: ${label}"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    # Find compressed genome FASTA
    genome_gz=$(find "${genome_dir}" \
                     \( -name "*.fna.gz" -o -name "*.fa.gz" -o -name "*.fasta.gz" \) \
                     2>/dev/null | head -1 || true)
    if [ -z "${genome_gz}" ]; then
        echo "  ✗ no FASTA found for ${label} — skipping"
        MISSING=$((MISSING + 1))
        continue
    fi

    # Decompress genome (skip if already present)
    genome_fa="${RESULTS}/${label}_assembly.fa"
    if [ ! -f "${genome_fa}" ]; then
        echo "  Decompressing ${label}..."
        gunzip -c "${genome_gz}" > "${genome_fa}"
    else
        echo "  Assembly already decompressed: ${label}"
    fi

    # Write qsub script
    QSUB_SCRIPT="${LOGS}/qsub_mitofinder_${label}.sh"
    cat > "${QSUB_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N MF_${label}
#PBS -o ${LOGS}/MitoFinder_${label}.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

set -euo pipefail

echo ">>> MitoFinder: ${label}"
echo "    Assembly:  ${genome_fa}"
echo "    Reference: ${COMBINED_REF}"
echo "    Started:   \$(date)"

cd "${RESULTS}"

singularity exec --bind "${WD}:/work" "${MITOFINDER}" mitofinder \
    -a "/work/results/mitofinder/${label}_assembly.fa" \
    -j "${label}" \
    -o 2 \
    -r "/work/data/mito/refseq_genbank/all_references_combined.gb" \
    -p ${THREADS} \
    --override

echo "    Finished:  \$(date)"
QSUB

    JOBID=$(qsub "${QSUB_SCRIPT}")
    echo "  → submitted ${label}: ${JOBID}"
    SUBMITTED=$((SUBMITTED + 1))
done

echo ""
echo "==================================================================="
echo "Summary"
echo "==================================================================="
echo "  Submitted: ${SUBMITTED} jobs"
echo "  Skipped (already done): ${SKIPPED}"
echo "  Missing (no FASTA):     ${MISSING}"
echo ""
echo "Monitor with: qstat -u \$USER"
echo "Results:      ${RESULTS}/"
echo "==================================================================="
