###############################################################################
# Get all Ardeidae + outgroup mitochondrial RefSeq accessions via NCBI esearch,
# then download FASTA and GenBank format via efetch.
#
# Tools required: NCBI Entrez Direct (esearch, efetch)
#
# Output:
#   DATA/mito/mito_accessions.txt     — one NC_ accession per line
#   DATA/mito/mito.fasta.gz           — all sequences (FASTA)
#   DATA/mito/mito.gb.gz              — all sequences (GenBank)
###############################################################################

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
DATA="${WD}/data"
MITO_DIR="${DATA}/mito"
LOGS="${WD}/logs"

ARDEIDAE_TAXID=8899
# Ciconia ciconia (NC_002197.1) hardcoded as outgroup — not returned by esearch
OUTGROUP_ACC="NC_002197.1"

###############################################################################
# 1. Create output directory
###############################################################################

mkdir -p "${MITO_DIR}" "${LOGS}"

###############################################################################
# 2. Query NCBI for all Ardeidae mitochondrial RefSeq complete genomes
###############################################################################
eval "$(conda shell.bash hook)"
conda activate ncbi_datasets

echo ">>> Querying NCBI for Ardeidae mitogenomes (taxid ${ARDEIDAE_TAXID})..."

conda activate repeatmodeler_2.0.7

esearch -db nucleotide \
    -query "txid${ARDEIDAE_TAXID}[Organism:exp] AND mitochondrion[title] AND \"complete genome\"[title] AND refseq[filter]" \
    | efetch -format acc \
    > "${MITO_DIR}/mito_accessions.txt"

# Append hardcoded outgroup (Ciconia ciconia — not returned by the query above)
echo "${OUTGROUP_ACC}" >> "${MITO_DIR}/mito_accessions.txt"

TOTAL=$(wc -l < "${MITO_DIR}/mito_accessions.txt")
echo "  Total accessions: ${TOTAL} (including outgroup)"

###############################################################################
# 3. Download sequences via NCBI efetch (batches of 200) — FASTA + GenBank
###############################################################################

echo ">>> Downloading mitochondrial sequences via efetch..."

conda activate repeatmodeler_2.0.7

ACC_FILE="${MITO_DIR}/mito_accessions.txt"
FASTA_OUT="${MITO_DIR}/mito.fasta"
GB_OUT="${MITO_DIR}/mito.gb"

# Remove stale output
rm -f "${FASTA_OUT}" "${GB_OUT}"

# Read accessions into array and fetch in batches
mapfile -t ACCS < "${ACC_FILE}"
TOTAL=${#ACCS[@]}
BATCH=200

for (( i=0; i<TOTAL; i+=BATCH )); do
    CHUNK=("${ACCS[@]:${i}:${BATCH}}")
    IDS=$(IFS=','; echo "${CHUNK[*]}")
    echo "  Fetching accessions $((i+1))–$((i+${#CHUNK[@]})) of ${TOTAL}..."
    efetch -db nucleotide -id "${IDS}" -format fasta >> "${FASTA_OUT}"
    efetch -db nucleotide -id "${IDS}" -format gb    >> "${GB_OUT}"
done

###############################################################################
# 4. Compress
###############################################################################

echo ">>> Compressing with pigz..."
pigz -f "${FASTA_OUT}"
pigz -f "${GB_OUT}"

echo ">>> Done."
echo "    FASTA:   ${FASTA_OUT}.gz  (sequences: $(zcat "${FASTA_OUT}.gz" | grep -c '^>'))"
echo "    GenBank: ${GB_OUT}.gz"

echo ">>> Done: ${FASTA_OUT}.gz"
echo "    Sequences: $(zcat "${FASTA_OUT}.gz" | grep -c '^>')"
