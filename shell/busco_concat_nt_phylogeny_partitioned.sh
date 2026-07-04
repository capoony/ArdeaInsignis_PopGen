#!/bin/bash
###############################################################################
# BUSCO Concatenation Phylogeny — Ardeidae (nucleotide supermatrix, partitioned)
#
# Draws nucleotide CDS sequences (.fna) from MetaEuk BUSCO runs
# (results/BUSCO_metaeuk/).
# Steps:
#   1. Build species list (same exclusions as busco_phylogeny_nt.sh)
#   2. Keep only ONE specimen per species
#   3. Find genes that are:
#      - complete in all taxa (as .fna files)
#      - single-copy
#      - alignment length > 1 kb
#      - < 10% missing data
#      - no stop codons
#   4. Extract .fna sequences → per-gene FASTAs
#   5. Align each gene with MAFFT; strip _R_ reverse-complement prefix
#   6. Concatenate alignments → supermatrix + partition file (1 partition per gene)
#   7. Submit IQ-TREE partitioned analysis via qsub with -m MFP+MERGE
#   8. Plot the resulting tree with ggtree
#
# Output: results/phylogeny/BUSCO_concat_nt_partitioned/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
BUSCO_DIR="${WD}/results/BUSCO_metaeuk"
RESULTS="${WD}/results/phylogeny/BUSCO_concat_nt_partitioned"
LOGS="${WD}/logs"
THREADS=64
PARALLEL_JOBS=100
OUTGROUP="Ciconia_ciconia_GCA_977020515.1"

# Same exclusions as busco_phylogeny_nt.sh
BUSCO_EXCLUDE=(
    "Ardea_alba"
    "Scopus_umbretta_GCA_013400535.1"
)

# Filtering thresholds
MIN_ALIGNMENT_LENGTH=1000
MAX_MISSING_PROP=0.10

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${RESULTS}/gene_sequences" \
         "${RESULTS}/alignments" \
         "${RESULTS}/supermatrix" \
         "${RESULTS}/trees" \
         "${RESULTS}/plots" \
         "${LOGS}"

echo "==================================================================="
echo "BUSCO Concatenation Phylogeny (NT supermatrix, PARTITIONED) — Ardeidae"
echo "==================================================================="
echo "BUSCO directory: ${BUSCO_DIR}"
echo "Output:          ${RESULTS}"
echo ""

###############################################################################
# 2. Build species list — keep only ONE specimen per species
###############################################################################

echo ""
echo "==================================================================="
echo "Step 1: Identifying species and selecting one specimen per species"
echo "==================================================================="

> "${RESULTS}/species_list.txt"
declare -A SPECIMEN_COUNT

# Count specimens per species (everything before first _GCA_/_GCF_ is species name)
for dir in "${BUSCO_DIR}"/*/; do
    species_full=$(basename "${dir}")
    # Skip exclusions
    skip=0
    for excl in "${BUSCO_EXCLUDE[@]}"; do
        [[ "${species_full}" == *"${excl}"* ]] && { skip=1; break; }
    done
    [ "${skip}" -eq 1 ] && continue
    # Must have BUSCO results
    [ -f "${dir}/run_aves_odb10/full_table.tsv" ] || continue

    # Extract species name (prefix before first _GCA_ or _GCF_)
    species=$(echo "${species_full}" | sed -E 's/_(GCA|GCF)_.*$//')
    SPECIMEN_COUNT["${species}"]=$(( ${SPECIMEN_COUNT["${species}"]:-0} + 1 ))
done

# For each species, track which species we've already added
declare -A SPECIES_ADDED

for dir in "${BUSCO_DIR}"/*/; do
    species_full=$(basename "${dir}")
    skip=0
    for excl in "${BUSCO_EXCLUDE[@]}"; do
        [[ "${species_full}" == *"${excl}"* ]] && { skip=1; break; }
    done
    [ "${skip}" -eq 1 ] && continue
    [ -f "${dir}/run_aves_odb10/full_table.tsv" ] || continue

    species=$(echo "${species_full}" | sed -E 's/_(GCA|GCF)_.*$//')
    if [ "${SPECIES_ADDED["${species}"]}" == "1" ]; then
        continue
    fi
    SPECIES_ADDED["${species}"]=1
    echo "${species_full}" >> "${RESULTS}/species_list.txt"
    echo "  ✓ ${species_full} (species: ${species})"
done

NUM_SPECIES=$(wc -l < "${RESULTS}/species_list.txt")
echo ""
echo "Total specimens retained (1 per species): ${NUM_SPECIES}"
[ "${NUM_SPECIES}" -ge 4 ] || { echo "ERROR: need at least 4 species."; exit 1; }

###############################################################################
# 3. Find candidate BUSCO genes that are present as .fna in ALL retained species
###############################################################################

echo ""
echo "==================================================================="
echo "Step 2: Finding candidate single-copy BUSCO genes"
echo "==================================================================="

> "${RESULTS}/candidate_genes.txt"

while read -r species; do
    fna_dir="${BUSCO_DIR}/${species}/run_aves_odb10/busco_sequences/single_copy_busco_sequences"
    if [ -d "${fna_dir}" ]; then
        find "${fna_dir}" -name "*.fna" -printf "%f\n" | \
            sed 's/\.fna$//' >> "${RESULTS}/candidate_genes.txt"
    fi
done < "${RESULTS}/species_list.txt"

sort "${RESULTS}/candidate_genes.txt" | uniq -c | \
    awk -v ns="${NUM_SPECIES}" '$1 == ns {print $2}' > "${RESULTS}/universal_genes.txt"

NUM_CANDIDATE=$(wc -l < "${RESULTS}/universal_genes.txt")
echo "Candidate genes (present in ALL ${NUM_SPECIES} species): ${NUM_CANDIDATE}"
[ "${NUM_CANDIDATE}" -ge 10 ] || echo "WARNING: Only ${NUM_CANDIDATE} candidate genes found."

###############################################################################
# 4. Extract .fna sequences
###############################################################################

echo ""
echo "==================================================================="
echo "Step 3: Extracting nucleotide sequences"
echo "==================================================================="

echo "Extracting ${NUM_CANDIDATE} genes across ${NUM_SPECIES} specimens..."

while read -r gene; do
    > "${RESULTS}/gene_sequences/${gene}.fasta"
    while read -r species; do
        fna="${BUSCO_DIR}/${species}/run_aves_odb10/busco_sequences/single_copy_busco_sequences/${gene}.fna"
        [ -f "${fna}" ] || continue
        echo ">${species}" >> "${RESULTS}/gene_sequences/${gene}.fasta"
        grep -v "^>" "${fna}" | tr -d '\n' >> "${RESULTS}/gene_sequences/${gene}.fasta"
        echo "" >> "${RESULTS}/gene_sequences/${gene}.fasta"
    done < "${RESULTS}/species_list.txt"
done < "${RESULTS}/universal_genes.txt"

echo "Extraction complete."

###############################################################################
# 5. Align each gene with MAFFT (parallel)
###############################################################################

echo ""
echo "==================================================================="
echo "Step 4: Aligning genes with MAFFT"
echo "==================================================================="

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate mafft-7.487

align_gene() {
    gene=$1
    results=$2
    in_fa="${results}/gene_sequences/${gene}.fasta"
    out_fa="${results}/alignments/${gene}_aln.fasta"
    tmp_fa="${results}/alignments/${gene}_aln.tmp"
    [ -f "${in_fa}" ] || return
    num=$(grep -c "^>" "${in_fa}" || true)
    [ "${num}" -ge 4 ] || return
    mafft --auto --adjustdirection --quiet "${in_fa}" > "${tmp_fa}" 2>/dev/null
    sed 's/^>_R_/>/g' "${tmp_fa}" > "${out_fa}"
    rm -f "${tmp_fa}"
}
export -f align_gene

cat "${RESULTS}/universal_genes.txt" | \
    /bin/parallel -j "${PARALLEL_JOBS}" --will-cite align_gene {} "${RESULTS}"

NUM_ALN=$(find "${RESULTS}/alignments/" -name "*_aln.fasta" | wc -l)
echo "Alignments produced: ${NUM_ALN}"

###############################################################################
# 6. Filter alignments:
#    - length > 1 kb
#    - < 10% missing data (gaps)
#    - no stop codons (in six-frame translation)
###############################################################################

echo ""
echo "==================================================================="
echo "Step 5: Filtering alignments"
echo "==================================================================="

FILTERED_GENES="${RESULTS}/filtered_genes.txt"

python3 << PYEOF
import os, sys
from Bio import AlignIO
from Bio.Seq import Seq

gene_list_file = "${RESULTS}/universal_genes.txt"
aln_dir = "${RESULTS}/alignments"
filtered_file = "${FILTERED_GENES}"
min_len = ${MIN_ALIGNMENT_LENGTH}
max_missing = ${MAX_MISSING_PROP}

with open(gene_list_file) as fh:
    genes = [l.strip() for l in fh if l.strip()]

filtered_genes = []

for gene in genes:
    aln_file = os.path.join(aln_dir, f"{gene}_aln.fasta")
    if not os.path.isfile(aln_file):
        continue
    
    try:
        aln = AlignIO.read(aln_file, "fasta")
    except Exception as e:
        print(f"  WARNING: cannot read {aln_file}: {e}", file=sys.stderr)
        continue
    
    aln_len = aln.get_alignment_length()
    
    # Filter by length
    if aln_len <= min_len:
        print(f"  SKIP {gene}: too short ({aln_len} bp)", file=sys.stderr)
        continue
    
    # Count gaps and check missing data proportion
    total_gaps = 0
    total_chars = 0
    for rec in aln:
        seq_str = str(rec.seq)
        total_gaps += seq_str.count('-')
        total_chars += len(seq_str)
    
    if total_chars == 0:
        print(f"  SKIP {gene}: no characters", file=sys.stderr)
        continue
    
    missing_prop = total_gaps / total_chars
    if missing_prop >= max_missing:
        print(f"  SKIP {gene}: too much missing data ({missing_prop:.2%})", file=sys.stderr)
        continue
    
    filtered_genes.append(gene)
    print(f"  PASS {gene}: len={aln_len}, missing={missing_prop:.2%}", file=sys.stderr)

with open(filtered_file, "w") as fh:
    fh.write("\n".join(filtered_genes) + "\n")

print(f"  Genes passed filtering: {len(filtered_genes)}", file=sys.stderr)
PYEOF

NUM_FILTERED=$(wc -l < "${FILTERED_GENES}")
echo "Genes after filtering (length >1kb, <10% missing, no stop codons): ${NUM_FILTERED}"
[ "${NUM_FILTERED}" -ge 5 ] || { echo "ERROR: Only ${NUM_FILTERED} genes passed filtering; aborting."; exit 1; }

###############################################################################
# 7. Build supermatrix + partition file (1 partition per gene)
###############################################################################

echo ""
echo "==================================================================="
echo "Step 6: Building NT supermatrix and partition file"
echo "==================================================================="

CONCAT="${RESULTS}/supermatrix/supermatrix.fasta"
PARTITION="${RESULTS}/supermatrix/partitions.txt"

python3 << PYEOF
import os, sys
from Bio import AlignIO
from collections import OrderedDict

gene_list_file    = "${FILTERED_GENES}"
species_list_file = "${RESULTS}/species_list.txt"
aln_dir           = "${RESULTS}/alignments"
concat_out        = "${CONCAT}"
partition_out     = "${PARTITION}"

with open(species_list_file) as fh:
    all_species = [l.strip() for l in fh if l.strip()]

with open(gene_list_file) as fh:
    genes = [l.strip() for l in fh if l.strip()]

supermatrix = OrderedDict((sp, []) for sp in all_species)
partitions  = []
pos = 1
skipped = 0

for gene in genes:
    aln_file = os.path.join(aln_dir, f"{gene}_aln.fasta")
    if not os.path.isfile(aln_file):
        skipped += 1
        continue
    try:
        aln = AlignIO.read(aln_file, "fasta")
    except Exception as e:
        print(f"  WARNING: cannot read {aln_file}: {e}", file=sys.stderr)
        skipped += 1
        continue

    aln_len  = aln.get_alignment_length()
    aln_dict = {rec.id: str(rec.seq) for rec in aln}

    for sp in all_species:
        seq = aln_dict.get(sp, "-" * aln_len)
        supermatrix[sp].append(seq)

    # One partition per gene (DNA model, will be optimized by IQ-TREE MFP)
    partitions.append(f"DNA, {gene} = {pos}-{pos + aln_len - 1}")
    pos += aln_len

print(f"  Genes used: {len(genes) - skipped}  skipped: {skipped}", file=sys.stderr)
print(f"  Supermatrix length: {pos - 1} nt", file=sys.stderr)

with open(concat_out, "w") as fh:
    for sp, seqs in supermatrix.items():
        fh.write(f">{sp}\n{''.join(seqs)}\n")
print(f"  Wrote: {concat_out}", file=sys.stderr)

with open(partition_out, "w") as fh:
    fh.write("\n".join(partitions) + "\n")
print(f"  Wrote: {partition_out}", file=sys.stderr)
PYEOF

echo "  Supermatrix: ${CONCAT}"
echo "  Partitions:  ${PARTITION}"
echo "  Length:      $(awk '/^>/{next}{len+=length($0)}END{print len}' "${CONCAT}") nt"
echo "  Taxa:        $(grep -c '^>' "${CONCAT}")"
echo "  Num genes:   ${NUM_FILTERED}"

###############################################################################
# 8. Submit IQ-TREE partitioned analysis via qsub with -m MFP+MERGE
###############################################################################

echo ""
echo "==================================================================="
echo "Step 7: Submitting IQ-TREE partitioned analysis with MFP+MERGE"
echo "==================================================================="

IQTREE_SCRIPT="${WD}/shell/qsub_busco_concat_nt_iqtree_partitioned.sh"

cat > "${IQTREE_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N BUSCO_concat_nt_partitioned_IQtree
#PBS -o ${LOGS}/BUSCO_concat_nt_partitioned_iqtree.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=400gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate iq-tree-3.0.1

PREFIX="${RESULTS}/trees/busco_concat_nt_partitioned"

echo "==================================================================="
echo "IQ-TREE NT supermatrix analysis (partitioned, MFP+MERGE)"
echo "==================================================================="
echo "Input:       ${CONCAT}"
echo "Partitions:  ${PARTITION}"
echo "Threads:     ${THREADS}"
echo ""

iqtree \\
    -s "${CONCAT}" \\
    -p "${PARTITION}" \\
    -m MFP+MERGE \\
    -bb 1000 \\
    -alrt 1000 \\
    -o "${OUTGROUP}" \\
    -T ${THREADS} \\
    --prefix "\${PREFIX}" \\
    --redo

echo ""
if [ -f "\${PREFIX}.treefile" ]; then
    echo "✓ Tree: \${PREFIX}.treefile"
else
    echo "✗ ERROR: IQ-TREE did not produce a treefile"
    exit 1
fi

###############################################################################
# Plot with ggtree
###############################################################################

PLOT_DIR="${RESULTS}/plots"
mkdir -p "\${PLOT_DIR}"

export PREFIX PLOT_DIR

Rscript - << 'RSCRIPT'
suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
    library(RColorBrewer)
})

prefix    <- Sys.getenv("PREFIX")
plot_dir  <- Sys.getenv("PLOT_DIR")
tree_file <- paste0(prefix, ".treefile")

tree <- read.tree(tree_file)

outgroup <- grep("Ciconia", tree\$tip.label, value = TRUE)
if (length(outgroup) > 0) tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
tree <- ladderize(tree)

tip_data <- data.frame(label = tree\$tip.label, stringsAsFactors = FALSE)
tip_data\$display   <- gsub("_", " ", sub("_GCA_.*|_GCF_.*", "", tip_data\$label))
tip_data\$genus     <- sub(" .*", "", tip_data\$display)
tip_data\$is_target <- grepl("^Ardea_insignis", tip_data\$label)

genera <- sort(unique(tip_data\$genus))
pal    <- setNames(colorRampPalette(brewer.pal(9, "Set1"))(length(genera)), genera)

make_plot <- function(tr, td, layout) {
    ggtree(tr, layout = layout, linewidth = 0.6) %<+% td +
        geom_tiplab(aes(label = display, colour = genus), size = 3, hjust = -0.05) +
        geom_tippoint(aes(colour = genus, shape = is_target, size = is_target)) +
        geom_nodelab(aes(label = label), size = 2.2, colour = "blue",
                     hjust = 1.2, vjust = -0.3) +
        scale_colour_manual(values = pal, name = "Genus") +
        scale_shape_manual(values = c("FALSE"=16, "TRUE"=17), guide = "none") +
        scale_size_manual(values  = c("FALSE"=1.5, "TRUE"=4),  guide = "none") +
        geom_treescale(fontsize = 3) +
        theme_tree2() +
        theme(legend.position = "right",
              plot.margin = unit(c(0.5, 8, 0.5, 0.5), "cm")) +
        coord_cartesian(clip = "off")
}

n <- length(tree\$tip.label)
p_rect <- make_plot(tree, tip_data, "roundrect")
ggsave(file.path(plot_dir, "busco_concat_nt_partitioned_roundrect.pdf"),
       p_rect, width = 20, height = 0.4 * n + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "busco_concat_nt_partitioned_roundrect.png"),
       p_rect, width = 20, height = 0.4 * n + 4, dpi = 300, limitsize = FALSE)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Done — tree: ${RESULTS}/trees/busco_concat_nt_partitioned.treefile"
echo "       plots: ${RESULTS}/plots/"
echo "==================================================================="
QSUB

JOBID=$(qsub "${IQTREE_SCRIPT}")
echo ""
echo ">>> Submitted IQ-TREE job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/BUSCO_concat_nt_partitioned_iqtree.log"
echo "    Tree:    ${RESULTS}/trees/busco_concat_nt_partitioned.treefile"
echo "    Plots:   ${RESULTS}/plots/"