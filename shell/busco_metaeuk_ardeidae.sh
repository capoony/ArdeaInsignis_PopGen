#!/usr/bin/env bash
###############################################################################
# Rerun BUSCO with MetaEuk gene predictor for nucleotide (.fna) output
#
# MetaEuk outputs both .faa AND .fna for every single-copy BUSCO gene.
# Results go to results/BUSCO_metaeuk/ (separate from miniprot runs).
#
# Skips any species whose run_aves_odb10/full_table.tsv already exists.
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
GENOME_DIR="${WD}/data/reference_genomes"
BUSCO_OUT="${WD}/results/BUSCO_metaeuk"
BUSCO_LINEAGE="aves_odb10"
BUSCO_DOWNLOADS="/media/inter/pipelines/busco_downloads"
LOGS="${WD}/logs"
THREADS=75

DENOVO_ASSEMBLY="${WD}/results/denovo/output/ArdeaInsignis_ONT.fa.gz"
DENOVO_LABEL="Ardea_insignis"

mkdir -p "${BUSCO_OUT}" "${LOGS}"

echo "==================================================================="
echo "BUSCO (MetaEuk) — Ardeidae + outgroups"
echo "Output: ${BUSCO_OUT}"
echo "==================================================================="
echo ""

eval "$(conda shell.bash hook)"
conda activate busco_6.0.0

###############################################################################
# Reference genome assemblies
###############################################################################

for SPECIES_DIR in "${GENOME_DIR}"/*/; do
    LABEL=$(basename "${SPECIES_DIR}")
    FASTA="${SPECIES_DIR}/${LABEL}.fna.gz"

    [[ "${LABEL}" == *_extracted ]] && continue
    [ -f "${FASTA}" ] || continue

    if [ -f "${BUSCO_OUT}/${LABEL}/run_${BUSCO_LINEAGE}/full_table.tsv" ]; then
        echo "  ✓ already done: ${LABEL}"
        continue
    fi

    BUSCO_SCRIPT="${WD}/shell/qsub_busco_metaeuk_${LABEL}.sh"
    cat > "${BUSCO_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N BUSCO_ME_${LABEL}
#PBS -o ${LOGS}/BUSCO_metaeuk_${LABEL}.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

eval "\$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Running BUSCO (MetaEuk) for ${LABEL}..."
busco \
    --in "${FASTA}" \
    --out "${LABEL}" \
    --out_path "${BUSCO_OUT}" \
    --lineage_dataset "${BUSCO_LINEAGE}" \
    --download_path "${BUSCO_DOWNLOADS}" \
    --mode genome \
    --metaeuk \
    --cpu ${THREADS} \
    --offline \
    -f

echo ">>> Done: ${LABEL}"
QSUB

    JOBID=$(qsub "${BUSCO_SCRIPT}")
    echo "  → submitted ${LABEL}: ${JOBID}"
done

###############################################################################
# De novo Ardea insignis assembly
###############################################################################

if [ -f "${DENOVO_ASSEMBLY}" ]; then
    if [ -f "${BUSCO_OUT}/${DENOVO_LABEL}/run_${BUSCO_LINEAGE}/full_table.tsv" ]; then
        echo "  ✓ already done: ${DENOVO_LABEL}"
    else
        BUSCO_SCRIPT="${WD}/shell/qsub_busco_metaeuk_${DENOVO_LABEL}.sh"
        cat > "${BUSCO_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N BUSCO_ME_${DENOVO_LABEL}
#PBS -o ${LOGS}/BUSCO_metaeuk_${DENOVO_LABEL}.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

eval "\$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Running BUSCO (MetaEuk) for ${DENOVO_LABEL}..."
busco \\
    --in "${DENOVO_ASSEMBLY}" \\
    --out "${DENOVO_LABEL}" \\
    --out_path "${BUSCO_OUT}" \\
    --lineage_dataset "${BUSCO_LINEAGE}" \\
    --download_path "${BUSCO_DOWNLOADS}" \\
    --mode genome \\
    --metaeuk \\
    --cpu ${THREADS} \\
    --offline \\
    -f

echo ">>> Done: ${DENOVO_LABEL}"
QSUB
        JOBID=$(qsub "${BUSCO_SCRIPT}")
        echo "  → submitted ${DENOVO_LABEL}: ${JOBID}"
    fi
else
    echo "  WARNING: de novo assembly not found: ${DENOVO_ASSEMBLY}"
fi

echo ""
echo "Monitor with: qstat -u \$USER"
echo "Results:      ${BUSCO_OUT}/"


## also do A. herodias

eval "\$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Running BUSCO (MetaEuk) for ${LABEL}..."
busco \
    --in /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/mitofinder/Ardea_herodias_Aher1/Ardea_herodias_Aher1/Ardea_herodias_Aher1_megahit/Ardea_herodias_Aher1_megahit.contigs.fa \
    --out Ardea_herodias \
    --out_path /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/BUSCO_metaeuk \
    --lineage_dataset "${BUSCO_LINEAGE}" \
    --download_path "${BUSCO_DOWNLOADS}" \
    --mode genome \
    --metaeuk \
    --cpu ${THREADS} \
    --offline \
    -f