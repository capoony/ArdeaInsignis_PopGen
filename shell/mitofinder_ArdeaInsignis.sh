#!/bin/bash

###############################################################################
# MitoFinder Pipeline for Ardea insignis
# Description: Annotate mitochondrial genome extracted from the de novo ONT
#              assembly using Ardeidae RefSeq mitogenomes as reference.
#
# Dependencies:
#   - MitoFinder singularity container
#   - NCBI Entrez Direct (repeatmodeler_2.0.7 conda env)
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
ASSEMBLY="${WD}/results/denovo/output/ArdeaInsignis_ONT.fa.gz"
MITO_DIR="${WD}/data/mito"
RESULTS="${WD}/results/mitofinder"
LOGS="${WD}/logs"
THREADS=32

MITOFINDER="/opt/bioinformatics/containers/mitofinder_v1.4.1.sif"

# Reference mitogenomes — Ardeidae RefSeq mitogenomes (accessions from mito_accessions.txt)
# NC_040004.1 (Ardea insignis) intentionally excluded — it is the target species
declare -A MITO_REFS=(
    ["Ardea_cinerea"]="NC_025900.1"
    ["Ardea_modesta"]="NC_025916.1"
    ["Ardea_intermedia"]="NC_025918.1"
    ["Ardea_purpurea"]="NC_025919.1"
    ["Ardea_novaehollandiae"]="NC_008551.1"
    ["Egretta_eulophotes"]="NC_009736.1"
    ["Egretta_garzetta"]="NC_023981.1"
    ["Egretta_sacra"]="NC_025920.1"
    ["Bubulcus_ibis"]="NC_025917.1"
    ["Ardeola_bacchus"]="NC_025921.1"
    ["Butorides_striata"]="NC_025922.1"
    ["Nycticorax_nycticorax"]="NC_015807.1"
    ["Botaurus_stellaris"]="NC_025923.1"
    ["Ixobrychus_cinnamomeus"]="NC_015077.1"
    ["Ixobrychus_eurhythmus"]="NC_025924.1"
    ["Ixobrychus_sinensis"]="NC_025925.1"
    ["Dupetor_flavicollis"]="NC_024575.1"
    ["Gorsachius_magnificus"]="NC_028193.1"
    ["Gorsachius_goisagi"]="NC_028194.1"
    ["Gorsachius_melanolophus"]="NC_028195.1"
    ["Ciconia_ciconia"]="NC_002197.1"       # outgroup
)

REFSEQ_GB_DIR="${MITO_DIR}/refseq_genbank"
COMBINED_REF="${REFSEQ_GB_DIR}/all_references_combined.gb"

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${REFSEQ_GB_DIR}" "${RESULTS}" "${LOGS}"

###############################################################################
# 2. Download reference mitogenomes in GenBank format
###############################################################################

echo ">>> Downloading reference mitogenomes in GenBank format..."

eval "$(conda shell.bash hook)"
conda activate repeatmodeler_2.0.7

for SPECIES in "${!MITO_REFS[@]}"; do
    ACC="${MITO_REFS[$SPECIES]}"
    GB_FILE="${REFSEQ_GB_DIR}/${SPECIES}.gb"
    if [ -f "${GB_FILE}" ]; then
        echo "  Already present: ${SPECIES} (${ACC})"
        continue
    fi
    echo "  Fetching ${SPECIES} (${ACC})..."
    efetch -db nucleotide -id "${ACC}" -format gb > "${GB_FILE}"
done

###############################################################################
# 3. Combine all reference GenBank files
###############################################################################

echo ">>> Combining reference GenBank files..."
rm -f "${COMBINED_REF}"
for SPECIES in "${!MITO_REFS[@]}"; do
    GB_FILE="${REFSEQ_GB_DIR}/${SPECIES}.gb"
    if [ -f "${GB_FILE}" ]; then
        cat "${GB_FILE}" >> "${COMBINED_REF}"
        echo "  Added: ${SPECIES}"
    else
        echo "  WARNING: missing ${GB_FILE} — skipping"
    fi
done
echo "  Combined reference: ${COMBINED_REF}"

###############################################################################
# 4. Decompress assembly for MitoFinder (requires uncompressed FASTA)
###############################################################################

echo ">>> Preparing assembly..."
ASSEMBLY_FA="${RESULTS}/ArdeaInsignis_ONT.fa"

if [ ! -f "${ASSEMBLY_FA}" ]; then
    echo "  Decompressing ${ASSEMBLY}..."
    gunzip -c "${ASSEMBLY}" > "${ASSEMBLY_FA}"
else
    echo "  Decompressed assembly already present."
fi

###############################################################################
# 5. Run MitoFinder via qsub
###############################################################################

MITO_SCRIPT="${WD}/shell/qsub_mitofinder_ArdeaInsignis.sh"
cat > "${MITO_SCRIPT}" << QSUB
#!/bin/bash
## name of Job
#PBS -N MitoFinder_ArdeaInsignis
## Redirect output stream to this file.
#PBS -o ${LOGS}/MitoFinder_ArdeaInsignis.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select ${THREADS} cores and 50gb of RAM
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

echo ">>> Running MitoFinder for Ardea insignis..."
echo "    Assembly:  ${ASSEMBLY_FA}"
echo "    Reference: ${COMBINED_REF}"
echo "    Started:   \$(date)"

cd "${RESULTS}"

singularity exec --bind "${WD}:/work" "${MITOFINDER}" mitofinder \
    -a "/work/results/mitofinder/ArdeaInsignis_ONT.fa" \
    -j "Ardea_insignis" \
    -o 2 \
    -r "/work/data/mito/refseq_genbank/all_references_combined.gb" \
    -p ${THREADS} \
    --override

echo "    Finished:  \$(date)"
QSUB

JOBID=$(qsub "${MITO_SCRIPT}")
echo ">>> Submitted MitoFinder job: ${JOBID}"
echo "    Monitor:  qstat -u \$USER"
echo "    Log:      ${LOGS}/MitoFinder_ArdeaInsignis.log"
echo "    Results:  ${RESULTS}/Ardea_insignis_MitoFinder_results/"
