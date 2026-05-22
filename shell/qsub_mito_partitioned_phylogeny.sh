#!/bin/bash
#PBS -N MitoPartPhylogeny
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/mito_partitioned_phylogeny.log
#PBS -j oe
#PBS -l select=1:ncpus=32:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh

GENES="ND1 ND2 ND3 ND4 ND4L ND5 ND6 COX1 COX2 COX3 ATP6 ATP8 CYTB"

###############################################################################
# Step A: Align each gene with MAFFT
###############################################################################

echo "=== Aligning genes with MAFFT ==="
conda activate mafft-7.487

for GENE in ${GENES}; do
    IN="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/genes/${GENE}.fasta"
    OUT="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/${GENE}_aln.fasta"
    [ -f "${IN}" ] || { echo "  SKIP ${GENE} (no sequences)"; continue; }
    mafft --auto --thread 32 --adjustdirection --quiet "${IN}" > "${OUT}"
    echo "  Aligned: ${GENE} ($(grep -c '^>' "${OUT}") seqs)"
done

###############################################################################
# Step B: Concatenate alignments + build partition file
###############################################################################

echo "=== Building concatenated alignment and partition file ==="

CONCAT="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/concat_mito_aln.fasta"
PARTITION="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/partitions.txt"

python3 << 'PYEOF2'
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import defaultdict

genes   = "ND1 ND2 ND3 ND4 ND4L ND5 ND6 COX1 COX2 COX3 ATP6 ATP8 CYTB".split()
aln_dir = "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments"
concat  = "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/concat_mito_aln.fasta"
partf   = "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/partitions.txt"


# Collect all tip labels across all alignments
all_labels = set()
alns = {}
for gene in genes:
    path = os.path.join(aln_dir, f"{gene}_aln.fasta")
    if not os.path.exists(path):
        continue
    aln = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
    alns[gene] = aln
    all_labels.update(aln.keys())

# Build concatenated sequences, filling missing genes with gaps
concat_seqs = defaultdict(str)
positions = []
pos = 1

for gene in genes:
    if gene not in alns:
        continue
    aln = alns[gene]
    length = len(next(iter(aln.values())))
    positions.append((gene, pos, pos + length - 1))
    pos += length
    for label in all_labels:
        concat_seqs[label] += aln.get(label, "-" * length)

# Write concatenated FASTA
records = [SeqRecord(Seq(seq), id=label, description="")
           for label, seq in sorted(concat_seqs.items())]
SeqIO.write(records, concat, "fasta")

# Write RAxML-style partition file (DNA, for IQ-TREE -p)
with open(partf, "w") as fh:
    for gene, start, end in positions:
        fh.write(f"DNA, {gene} = {start}-{end}\n")

print(f"  Concatenated: {len(records)} taxa, {pos-1} bp")
print(f"  Partitions:   {len(positions)} genes")
for gene, start, end in positions:
    print(f"    {gene}: {start}-{end} ({end-start+1} bp)")
PYEOF2

###############################################################################
# Step C: IQ-TREE with partition model
###############################################################################

echo "=== Building partitioned tree with IQ-TREE ==="
conda activate iq-tree-3.0.1

cd "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/trees"
rm -f mito_partitioned.ckp.gz mito_partitioned.model.gz

iqtree     -s "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/concat_mito_aln.fasta"     -p "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/partitions.txt"     -m MFP+MERGE     -bb 1000     -T 32     --prefix mito_partitioned

if [ ! -f "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/trees/mito_partitioned.treefile" ]; then
    echo "ERROR: IQ-TREE did not produce a treefile." >&2
    exit 1
fi

echo "  Tree: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/trees/mito_partitioned.treefile"

###############################################################################
# Step D: Plot with ggtree in R
###############################################################################

echo "=== Plotting with ggtree ==="

export TREE_FILE="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/trees/mito_partitioned.treefile"
export PLOT_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/plots"
export OUTGROUP="Ciconia_ciconia"

Rscript - << 'RSCRIPT'

suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
})

tree_file <- Sys.getenv("TREE_FILE")
plot_dir  <- Sys.getenv("PLOT_DIR")
outgroup  <- Sys.getenv("OUTGROUP")

tree <- read.tree(tree_file)
cat("Tips loaded:", length(tree$tip.label), "\n")
cat(paste(" ", tree$tip.label), sep="\n")

if (outgroup %in% tree$tip.label) {
    tree <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
    tree <- ladderize(tree)
    cat("Rooted with:", outgroup, "\n")
} else {
    warning("Outgroup not found: ", outgroup)
}

tip_data <- data.frame(
    label       = tree$tip.label,
    genus       = sub("_.*", "", tree$tip.label),
    is_target   = grepl("^Ardea_insignis", tree$tip.label),
    is_alba     = grepl("^Ardea_alba_MitoFinder", tree$tip.label),
    is_outgroup = grepl("^Ciconia", tree$tip.label),
    stringsAsFactors = FALSE
)
tip_data$display <- gsub("_MitoFinder", " (MitoFinder)",
                    gsub("_ONT", " (ONT assembly)",
                    gsub("_", " ",
                    sub("^_R_", "", tip_data$label))))

# ── Rectangular ──────────────────────────────────────────────────────────────
p_rect <- ggtree(tree, layout = "roundrect") %<+% tip_data +
    geom_tiplab(aes(label    = display,
                    color    = genus,
                    fontface = ifelse(is_target, "bold.italic", "italic")),
                size = 3.5, offset = 0.0001) +
    geom_tippoint(aes(subset = is_target),   color = "red",       size = 3, shape = 17) +
    geom_tippoint(aes(subset = is_alba),     color = "orange",    size = 3, shape = 17) +
    geom_tippoint(aes(subset = is_outgroup), color = "darkgreen", size = 3, shape = 15) +
    geom_nodelab(aes(label = label), size = 2.2, hjust = 1.2, vjust = -0.3, color = "blue") +
    theme_tree2() +
    theme(legend.position = "right",
          plot.title = element_text(size = 13, face = "bold"),
          plot.margin = unit(c(0.5, 6, 0.5, 0.5), "cm")) +
    coord_cartesian(clip = "off") +
    ggtitle("Ardeidae mitogenome phylogeny — gene-partitioned (MAFFT + IQ-TREE MFP+MERGE, 1000 UFboot)") +
    scale_color_discrete(name = "Genus")

ggsave(file.path(plot_dir, "mito_partitioned_rectangular.pdf"), p_rect,
       width = 18, height = 0.35 * length(tree$tip.label) + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "mito_partitioned_rectangular.png"), p_rect,
       width = 18, height = 0.35 * length(tree$tip.label) + 4, dpi = 300, limitsize = FALSE)
cat("Saved rectangular plot\n")

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Gene-partitioned mito phylogeny complete."
echo "  Gene alignments: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/"
echo "  Concat + parts:  /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/concat_mito_aln.fasta"
echo "                   /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/alignments/partitions.txt"
echo "  Tree:            /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/trees/mito_partitioned.treefile"
echo "  Plots:           /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned/plots/"
echo "==================================================================="
