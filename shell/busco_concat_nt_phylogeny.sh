#!/bin/bash
###############################################################################
# BUSCO Concatenation Phylogeny — Ardeidae (nucleotide supermatrix)
#
# Draws nucleotide CDS sequences (.fna) from MetaEuk BUSCO runs
# (results/BUSCO_metaeuk/), exactly the same source used by
# busco_phylogeny_nt.sh (ASTRAL pipeline).
# Steps:
#   1. Build species list (same exclusions as busco_phylogeny_nt.sh)
#   2. Find genes present in all species (actual .fna files, not table only)
#   3. Extract .fna sequences → per-gene FASTAs
#   4. Align each gene with MAFFT; strip _R_ reverse-complement prefix
#   5. Concatenate alignments → supermatrix + partition file
#   6. Submit IQ-TREE partitioned analysis via qsub
#   7. Plot the resulting tree with ggtree
#
# Output: results/phylogeny/BUSCO_concat_nt/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
BUSCO_DIR="${WD}/results/BUSCO_metaeuk"
RESULTS="${WD}/results/phylogeny/BUSCO_concat_nt"
LOGS="${WD}/logs"
THREADS=200
PARALLEL_JOBS=100
OUTGROUP="Ciconia_ciconia_GCA_977020515.1"

# Same exclusions as busco_phylogeny_nt.sh
BUSCO_EXCLUDE=(
    "Ardea_alba"
    "Scopus_umbretta_GCA_013400535.1"
)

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
echo "BUSCO Concatenation Phylogeny (NT supermatrix) — Ardeidae"
echo "==================================================================="
echo "BUSCO directory: ${BUSCO_DIR}"
echo "Output:          ${RESULTS}"
echo ""

###############################################################################
# 2. Build species list
###############################################################################

echo "Step 1: Identifying species with BUSCO MetaEuk data..."
> "${RESULTS}/species_list.txt"

for dir in "${BUSCO_DIR}"/*/; do
    species=$(basename "${dir}")
    skip=0
    for excl in "${BUSCO_EXCLUDE[@]}"; do
        [[ "${species}" == *"${excl}"* ]] && { skip=1; break; }
    done
    if [ "${skip}" -eq 1 ]; then
        echo "  — excluded: ${species}"
        continue
    fi
    if [ -f "${dir}/run_aves_odb10/full_table.tsv" ]; then
        echo "${species}" >> "${RESULTS}/species_list.txt"
        echo "  ✓ ${species}"
    else
        echo "  ✗ skipping ${species} (no full_table.tsv)"
    fi
done

NUM_SPECIES=$(wc -l < "${RESULTS}/species_list.txt")
echo ""
echo "Total species: ${NUM_SPECIES}"

[ "${NUM_SPECIES}" -ge 4 ] || { echo "ERROR: need at least 4 species."; exit 1; }

###############################################################################
# 3. Find universal single-copy BUSCO genes (present as .fna in ALL species)
#    Count actual .fna files rather than relying solely on full_table.tsv,
#    because MetaEuk sometimes marks genes Complete without writing a .fna.
###############################################################################

echo ""
echo "==================================================================="
echo "Step 2: Finding universal single-copy BUSCO genes"
echo "==================================================================="

> "${RESULTS}/all_busco_genes.txt"

while read -r species; do
    fna_dir="${BUSCO_DIR}/${species}/run_aves_odb10/busco_sequences/single_copy_busco_sequences"
    if [ -d "${fna_dir}" ]; then
        find "${fna_dir}" -name "*.fna" -printf "%f\n" | \
            sed 's/\.fna$//' >> "${RESULTS}/all_busco_genes.txt"
    fi
done < "${RESULTS}/species_list.txt"

sort "${RESULTS}/all_busco_genes.txt" | uniq -c | \
    awk -v ns="${NUM_SPECIES}" '$1 == ns {print $2}' > "${RESULTS}/universal_genes.txt"

NUM_GENES=$(wc -l < "${RESULTS}/universal_genes.txt")
echo "Universal genes (all ${NUM_SPECIES} species): ${NUM_GENES}"
[ "${NUM_GENES}" -ge 10 ] || echo "WARNING: Only ${NUM_GENES} genes found."

###############################################################################
# 4. Extract .fna sequences
###############################################################################

echo ""
echo "==================================================================="
echo "Step 3: Extracting nucleotide sequences"
echo "==================================================================="

echo "Extracting ${NUM_GENES} genes across ${NUM_SPECIES} species..."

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
# 5. Align each gene with MAFFT (parallel); strip _R_ reverse-complement prefix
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
    # Remove MAFFT's _R_ reverse-complement prefix from sequence headers
    sed 's/^>_R_/>/g' "${tmp_fa}" > "${out_fa}"
    rm -f "${tmp_fa}"
}
export -f align_gene

cat "${RESULTS}/universal_genes.txt" | \
    /bin/parallel -j "${PARALLEL_JOBS}" --will-cite align_gene {} "${RESULTS}"

NUM_ALN=$(find "${RESULTS}/alignments/" -name "*_aln.fasta" | wc -l)
echo "Alignments produced: ${NUM_ALN}"

###############################################################################
# 6. Build supermatrix + partition file (Python/Biopython)
###############################################################################

echo ""
echo "==================================================================="
echo "Step 5: Building NT supermatrix and partition file"
echo "==================================================================="

CONCAT="${RESULTS}/supermatrix/supermatrix.fasta"
PARTITION="${RESULTS}/supermatrix/partitions.txt"

python3 << PYEOF
import os, sys
from Bio import AlignIO
from collections import OrderedDict

gene_list_file    = "${RESULTS}/universal_genes.txt"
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

    partitions.append(f"GTR+G, {gene} = {pos}-{pos + aln_len - 1}")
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

###############################################################################
# 7. Submit IQ-TREE + plot job via qsub
###############################################################################

IQTREE_SCRIPT="${WD}/shell/qsub_busco_concat_nt_iqtree.sh"

cat > "${IQTREE_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N BUSCO_concat_nt_IQtree
#PBS -o ${LOGS}/BUSCO_concat_nt_iqtree.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=100gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate iq-tree-3.0.1

PREFIX="${RESULTS}/trees/busco_concat_nt"

echo "==================================================================="
echo "IQ-TREE NT supermatrix analysis (GTR+G, no per-gene partitions)"
echo "==================================================================="
echo "Input:   ${CONCAT}"
echo "Model:   GTR+G"
echo "Threads: ${THREADS}"
echo ""

iqtree \\
    -s "${CONCAT}" \\
    -m GTR+G \\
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
ggsave(file.path(plot_dir, "busco_concat_nt_roundrect.pdf"),
       p_rect, width = 20, height = 0.4 * n + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "busco_concat_nt_roundrect.png"),
       p_rect, width = 20, height = 0.4 * n + 4, dpi = 300, limitsize = FALSE)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Done — tree: ${RESULTS}/trees/busco_concat_nt.treefile"
echo "       plots: ${RESULTS}/plots/"
echo "==================================================================="
QSUB

JOBID=$(qsub "${IQTREE_SCRIPT}")
echo ""
echo ">>> Submitted IQ-TREE job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/BUSCO_concat_nt_iqtree.log"
echo "    Tree:    ${RESULTS}/trees/busco_concat_nt.treefile"
echo "    Plots:   ${RESULTS}/plots/"
