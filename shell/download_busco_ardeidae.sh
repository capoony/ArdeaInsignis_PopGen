###############################################################################
# Download all Ardeidae reference genomes from NCBI + one outgroup,
# then run BUSCO (aves_odb10) on each genome assembly via qsub.
#
# Usage:
#   bash download_busco_ardeidae.sh          # run steps 1-5 interactively,
#                                            # then submit one qsub job per
#                                            # genome for BUSCO (step 6)
#
# Taxon IDs:
#   8899  = Ardeidae (herons, egrets, bitterns)
#   8928  = Ciconia ciconia (white stork) — Ciconiiformes outgroup
#
# Tools required (conda envs):
#   ncbi_datasets  — NCBI datasets CLI
#   busco_6.0.0    — BUSCO v6
###############################################################################

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
GENOME_DIR="${WD}/data/reference_genomes"
BUSCO_OUT="${WD}/results/BUSCO"
LOGS="${WD}/logs"
BUSCO_LINEAGE="aves_odb10"
BUSCO_DOWNLOADS="/media/inter/pipelines/busco_downloads"
THREADS=75

ARDEIDAE_TAXON=8899
OUTGROUP_TAXON=8928

DENOVO_ASSEMBLY="${WD}/results/denovo/output/ArdeaInsignis_ONT.fa.gz"
DENOVO_LABEL="Ardea_insignis"

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${GENOME_DIR}"
mkdir -p "${BUSCO_OUT}"
mkdir -p "${LOGS}"

###############################################################################
# 2. Activate ncbi_datasets environment
###############################################################################

eval "$(conda shell.bash hook)"
conda activate ncbi_datasets

###############################################################################
# 3. Download genome summaries to identify available assemblies
###############################################################################

echo ">>> Fetching genome summary for Ardeidae (taxon ${ARDEIDAE_TAXON})..."
datasets summary genome taxon ${ARDEIDAE_TAXON} \
    --as-json-lines \
    | dataformat tsv genome \
        --fields accession,organism-name,assminfo-level,assmstats-contig-n50 \
    > "${GENOME_DIR}/ardeidae_assemblies.tsv"

echo ">>> Fetching genome summary for outgroup (taxon ${OUTGROUP_TAXON})..."
datasets summary genome taxon ${OUTGROUP_TAXON} \
    --assembly-level chromosome,complete,scaffold \
    --as-json-lines \
    | dataformat tsv genome \
        --fields accession,organism-name,assminfo-level,assmstats-contig-n50 \
    > "${GENOME_DIR}/outgroup_assemblies.tsv"

echo ">>> Available Ardeidae assemblies:"
cat "${GENOME_DIR}/ardeidae_assemblies.tsv"
echo ""
echo ">>> Available outgroup assemblies:"
cat "${GENOME_DIR}/outgroup_assemblies.tsv"

###############################################################################
# 4. Download all genomes directly (Ardeidae + outgroup)
###############################################################################

echo ">>> Downloading Ardeidae genomes..."
datasets download genome taxon ${ARDEIDAE_TAXON} \
    --include genome \
    --filename "${GENOME_DIR}/ardeidae_genomes.zip"

echo ">>> Downloading outgroup genome (Ciconia ciconia)..."
datasets download genome taxon ${OUTGROUP_TAXON} \
    --assembly-level chromosome,complete,scaffold \
    --include genome \
    --filename "${GENOME_DIR}/outgroup_genomes.zip"

echo ">>> Unpacking genomes..."
for ZIP in ardeidae_genomes.zip outgroup_genomes.zip; do
    unzip -o "${GENOME_DIR}/${ZIP}" -d "${GENOME_DIR}/${ZIP%.zip}_extracted"
done

# Organise each assembly FASTA into SpeciesName_Accession/ directory
for FASTA in "${GENOME_DIR}"/ardeidae_genomes_extracted/ncbi_dataset/data/*/*.fna \
             "${GENOME_DIR}"/outgroup_genomes_extracted/ncbi_dataset/data/*/*.fna; do
    [ -f "${FASTA}" ] || continue
    ACCESSION=$(basename "$(dirname "${FASTA}")")
    # Look up species name from TSV (strip parenthetical common name, replace spaces)
    SPECIES=$(awk -F'\t' -v acc="${ACCESSION}" \
        '$1==acc { gsub(/ \(.*\)/,"",$2); gsub(/ /,"_",$2); print $2; exit }' \
        "${GENOME_DIR}/ardeidae_assemblies.tsv" \
        "${GENOME_DIR}/outgroup_assemblies.tsv")
    LABEL="${SPECIES:-Unknown}_${ACCESSION}"
    SPECIES_DIR="${GENOME_DIR}/${LABEL}"
    mkdir -p "${SPECIES_DIR}"
    cp "${FASTA}" "${SPECIES_DIR}/${LABEL}.fna"
    echo "  Prepared: ${LABEL}"
done

echo ">>> Compressing FASTAs with pigz..."
find "${GENOME_DIR}" -maxdepth 2 -name "*.fna" | xargs -P 8 pigz -p 200

echo ">>> Removing zip archives and extracted directories..."
rm -f  "${GENOME_DIR}/ardeidae_genomes.zip" \
       "${GENOME_DIR}/outgroup_genomes.zip"
rm -rf "${GENOME_DIR}/ardeidae_genomes_extracted" \
       "${GENOME_DIR}/outgroup_genomes_extracted"

###############################################################################
# 5. Download aves_odb10 lineage directly (if not already present)
###############################################################################

conda activate busco_6.0.0

if [ ! -d "${BUSCO_DOWNLOADS}/lineages/${BUSCO_LINEAGE}" ]; then
    echo ">>> Downloading BUSCO lineage ${BUSCO_LINEAGE}..."
    busco --download ${BUSCO_LINEAGE} \
        --download_path "${BUSCO_DOWNLOADS}"
else
    echo ">>> BUSCO lineage ${BUSCO_LINEAGE} already present."
fi

conda activate ncbi_datasets   # restore env for any subsequent datasets calls

###############################################################################
# 6. Submit one qsub BUSCO job per genome
###############################################################################

echo ">>> Preparing per-genome BUSCO qsub jobs..."

for SPECIES_DIR in "${GENOME_DIR}"/*/; do
    LABEL=$(basename "${SPECIES_DIR}")
    FASTA="${SPECIES_DIR}/${LABEL}.fna.gz"

    # Skip non-genome directories (extracted zips etc.)
    [[ "${LABEL}" == *_extracted ]] && continue
    [ -f "${FASTA}" ] || continue

    # Skip if already completed
    if [ -f "${BUSCO_OUT}/${LABEL}/run_${BUSCO_LINEAGE}/full_table.tsv" ]; then
        echo "  Skipping ${LABEL} (already done)"
        continue
    fi

    BUSCO_SCRIPT="${WD}/shell/qsub_busco_${LABEL}.sh"
    cat > "${BUSCO_SCRIPT}" << QSUB
#!/bin/bash
## name of Job
#PBS -N BUSCO_${LABEL}
## Redirect output stream to this file.
#PBS -o ${LOGS}/BUSCO_${LABEL}.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select ${THREADS} cores and 50gb of RAM
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

eval "\$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Running BUSCO for ${LABEL}..."
busco \
    --in "${FASTA}" \
    --out "${LABEL}" \
    --out_path "${BUSCO_OUT}" \
    --lineage_dataset "${BUSCO_LINEAGE}" \
    --download_path "${BUSCO_DOWNLOADS}" \
    --mode genome \
    --cpu ${THREADS} \
    --offline \
    -f
QSUB

    BUSCO_JOBID=$(qsub "${BUSCO_SCRIPT}")
    echo "  Submitted BUSCO job for ${LABEL}: ${BUSCO_JOBID}"

done

##### manually get Ardea alba with curl from here https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/045/788/385/GCA_045788385.1_ASM4578838v1/GCA_045788385.1_ASM4578838v1_genomic.fna.gz
cd /media/inter/mkapun/projects/ArdeaInsignis_PopGen/data/reference_genomes/Ardea_alba_GCA_045788385.1
curl -O https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/045/788/385/GCA_045788385.1_ASM4578838v1/GCA_045788385.1_ASM4578838v1_genomic.fna.gz


###############################################################################
# 6b. Submit BUSCO job for the locally assembled Ardea insignis genome
###############################################################################

if [ -f "${DENOVO_ASSEMBLY}" ]; then

    if [ -f "${BUSCO_OUT}/${DENOVO_LABEL}/run_${BUSCO_LINEAGE}/full_table.tsv" ]; then
        echo "  Skipping ${DENOVO_LABEL} (already done)"
    else
        BUSCO_SCRIPT="${WD}/shell/qsub_busco_${DENOVO_LABEL}.sh"
        cat > "${BUSCO_SCRIPT}" << QSUB
#!/bin/bash
## name of Job
#PBS -N BUSCO_${DENOVO_LABEL}
## Redirect output stream to this file.
#PBS -o ${LOGS}/BUSCO_${DENOVO_LABEL}.log
## Stream Standard Output AND Standard Error to outputfile (see above)
#PBS -j oe
## Select ${THREADS} cores and 50gb of RAM
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

eval "\$(conda shell.bash hook)"
conda activate busco_6.0.0

echo ">>> Running BUSCO for ${DENOVO_LABEL}..."
busco \\
    --in "${DENOVO_ASSEMBLY}" \\
    --out "${DENOVO_LABEL}" \\
    --out_path "${BUSCO_OUT}" \\
    --lineage_dataset "${BUSCO_LINEAGE}" \\
    --download_path "${BUSCO_DOWNLOADS}" \\
    --mode genome \\
    --cpu ${THREADS} \\
    --offline \\
    -f
QSUB

        # Assembly already exists locally — submit immediately
        DENOVO_JOBID=$(qsub "${BUSCO_SCRIPT}")
        echo "  Submitted BUSCO job for ${DENOVO_LABEL}: ${DENOVO_JOBID}"
    fi

else
    echo "  WARNING: de novo assembly not found: ${DENOVO_ASSEMBLY}"
fi

#
#   mkdir -p ${BUSCO_OUT}/summary
#   find ${BUSCO_OUT} -name "short_summary.specific.${BUSCO_LINEAGE}.*.txt" \
#       -exec cp {} ${BUSCO_OUT}/summary/ \;
#   conda run -n busco_6.0.0 \
#       python3 $(find /opt/anaconda3/envs/busco_6.0.0 -name "generate_plot.py" | head -1) \
#       -wd ${BUSCO_OUT}/summary/ -o busco_figure
###############################################################################

echo ">>> All jobs submitted. Monitor with: qstat -u \$USER"
