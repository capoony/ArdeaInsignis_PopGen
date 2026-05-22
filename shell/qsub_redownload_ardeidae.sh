#!/bin/bash
## name of Job
#PBS -N BUSCO_redownload_ardeidae
## Redirect output stream to this file.
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_redownload_ardeidae.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select 4 cores and 16gb of RAM
#PBS -l select=1:ncpus=4:mem=16gb

GENOME_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes"
ARDEIDAE_TAXON=8899

eval "$(conda shell.bash hook)"
conda activate ncbi_datasets

echo ">>> Re-downloading Ardeidae genomes..."
rm -f "${GENOME_DIR}/ardeidae_genomes.zip"
datasets download genome taxon ${ARDEIDAE_TAXON} \
    --include genome \
    --filename "${GENOME_DIR}/ardeidae_genomes.zip"

echo ">>> Unpacking Ardeidae genomes..."
rm -rf "${GENOME_DIR}/ardeidae_genomes_extracted"
unzip -o "${GENOME_DIR}/ardeidae_genomes.zip" \
    -d "${GENOME_DIR}/ardeidae_genomes_extracted"

echo ">>> Organising into per-accession directories..."
for FASTA in "${GENOME_DIR}"/ardeidae_genomes_extracted/ncbi_dataset/data/*/*.fna; do
    [ -f "${FASTA}" ] || continue
    ACCESSION=$(basename "$(dirname "${FASTA}")")
    SPECIES_DIR="${GENOME_DIR}/${ACCESSION}"
    mkdir -p "${SPECIES_DIR}"
    cp "${FASTA}" "${SPECIES_DIR}/${ACCESSION}.fna"
    echo "  Prepared: ${ACCESSION}"
done

echo ">>> Done."
