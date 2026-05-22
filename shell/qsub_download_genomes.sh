#!/bin/bash
## name of Job
#PBS -N BUSCO_download_genomes
## Redirect output stream to this file.
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_download_genomes.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select 4 cores and 16gb of RAM (network-bound, no heavy compute needed)
#PBS -l select=1:ncpus=4:mem=16gb

eval "$(conda shell.bash hook)"
conda activate ncbi_datasets

echo ">>> Downloading Ardeidae genomes..."
datasets download genome taxon 8899     --include genome     --filename "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/ardeidae_genomes.zip"

echo ">>> Downloading outgroup genome (Ciconia ciconia)..."
datasets download genome taxon 33581     --assembly-level chromosome,complete,scaffold     --include genome     --filename "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/outgroup_genomes.zip"

echo ">>> Unpacking genomes..."
for ZIP in ardeidae_genomes.zip outgroup_genomes.zip; do
    unzip -o "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/${ZIP}" -d "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/${ZIP%.zip}_extracted"
done

# Organise each assembly FASTA into its own accession directory
for FASTA in "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes"/ardeidae_genomes_extracted/ncbi_dataset/data/*/*.fna              "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes"/outgroup_genomes_extracted/ncbi_dataset/data/*/*.fna; do
    [ -f "${FASTA}" ] || continue
    ACCESSION=$(basename "$(dirname "${FASTA}")")
    SPECIES_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/${ACCESSION}"
    mkdir -p "${SPECIES_DIR}"
    cp "${FASTA}" "${SPECIES_DIR}/${ACCESSION}.fna"
    echo "  Prepared: ${ACCESSION}"
done
