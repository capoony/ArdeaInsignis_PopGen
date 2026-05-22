#!/bin/bash
#PBS -N MitoPhylogeny_Ardeidae
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/mito_phylogeny.log
#PBS -j oe
#PBS -l select=1:ncpus=32:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh

###############################################################################
# Step A: Align with MAFFT
###############################################################################

echo "=== Aligning with MAFFT ==="
conda activate mafft-7.487

mafft --auto       --adjustdirection       --thread 32       "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito.fasta"     > "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta"

echo "  Alignment done: $(grep -c '^>' "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta") sequences"

###############################################################################
# Step A.5: Trim poorly aligned regions with Gblocks
###############################################################################

echo "=== Trimming alignment with Gblocks ==="
conda activate phyluce-1.7.1

# -t=d : DNA sequences
# -b4=5 : minimum block length of 5 (more permissive than default 10)
# -b5=h : allow positions with gaps in up to half the sequences
# Output: all_mito_aln.fasta-gb  (Gblocks appends -gb)
Gblocks "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta"     -t=d     -b4=5     -b5=h     || true   # Gblocks exits non-zero even on success when blocks are trimmed

TRIMMED="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta-gb"

if [ ! -f "${TRIMMED}" ]; then
    echo "ERROR: Gblocks did not produce output. Check alignment." >&2
    exit 1
fi

ORIG_LEN=$(awk '/^>/{next} {len+=length($0)} END{print len}' "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta")
TRIM_LEN=$(awk '/^>/{next} {len+=length($0)} END{print len}' "${TRIMMED}")
echo "  Original alignment length: ${ORIG_LEN} bp"
echo "  Trimmed alignment length:  ${TRIM_LEN} bp"
echo "  Retained: $(echo "scale=1; ${TRIM_LEN}*100/${ORIG_LEN}" | bc)%"

###############################################################################
# Step B: Build ML tree with IQ-TREE (on Gblocks-trimmed alignment)
###############################################################################

echo "=== Building tree with IQ-TREE ==="
conda activate iq-tree-3.0.1

cd "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/trees"

# Remove stale checkpoints
rm -f mito_ardeidae.ckp.gz mito_ardeidae.model.gz

iqtree     -s "${TRIMMED}"     -m MFP     -bb 1000     -T 32     --prefix mito_ardeidae

if [ ! -f "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/trees/mito_ardeidae.treefile" ]; then
    echo "ERROR: IQ-TREE did not produce a treefile." >&2
    exit 1
fi

echo "  Tree: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/trees/mito_ardeidae.treefile"

###############################################################################
# Step C: Plot with ggtree in R
###############################################################################

echo "=== Plotting with ggtree ==="

export TREE_FILE="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/trees/mito_ardeidae.treefile"
export PLOT_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/plots"
export OUTGROUP="Ciconia_ciconia"

Rscript - << 'RSCRIPT'

suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
})

tree_file <- Sys.getenv("TREE_FILE")
plot_dir  <- Sys.getenv("PLOT_DIR")
outgroup  <- Sys.getenv("OUTGROUP")   # "Ciconia_ciconia"

tree <- read.tree(tree_file)
cat("Tips loaded:", length(tree$tip.label), "\n")
cat(paste(" ", tree$tip.label), sep="\n")

# Root with Ciconia ciconia
if (outgroup %in% tree$tip.label) {
    tree <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
    tree <- ladderize(tree)
    cat("Rooted with:", outgroup, "\n")
} else {
    warning("Outgroup not found: ", outgroup)
}

# Tip metadata
tip_data <- data.frame(
    label   = tree$tip.label,
    genus   = sub("_.*", "", tree$tip.label),
    is_target   = grepl("^Ardea_insignis", tree$tip.label),
    is_alba     = grepl("^Ardea_alba_MitoFinder", tree$tip.label),
    is_outgroup = grepl("^Ciconia", tree$tip.label),
    stringsAsFactors = FALSE
)
# Pretty labels: Genus_species → Genus species, _ONT/_MitoFinder stays
tip_data$display <- gsub("_MitoFinder", " (MitoFinder)",
                    gsub("_ONT", " (ONT assembly)",
                    gsub("_", " ",
                    sub("^_R_", "", tip_data$label))))

# ── Rectangular tree ────────────────────────────────────────────────────────
p_rect <- ggtree(tree, layout = "roundrect") %<+% tip_data +
    geom_tiplab(aes(label   = display,
                    color   = genus,
                    fontface = ifelse(is_target, "bold.italic", "italic")),
                size = 3.5, offset = 0.0001) +
    geom_tippoint(aes(subset = is_target),  color = "red",       size = 3, shape = 17) +
    geom_tippoint(aes(subset = is_alba),     color = "orange",    size = 3, shape = 17) +
    geom_tippoint(aes(subset = is_outgroup), color = "darkgreen", size = 3, shape = 15) +
    geom_nodelab(aes(label = label), size = 2.2, hjust = 1.2, vjust = -0.3, color = "blue") +
    theme_tree2() +
    theme(legend.position = "right",
          plot.title = element_text(size = 13, face = "bold"),
          plot.margin = unit(c(0.5, 6, 0.5, 0.5), "cm")) +
    coord_cartesian(clip = "off") +
    ggtitle("Ardeidae mitogenome phylogeny (MAFFT + IQ-TREE, MFP, 1000 UFboot)") +
    scale_color_discrete(name = "Genus")

ggsave(file.path(plot_dir, "mito_phylogeny_rectangular.pdf"), p_rect, width = 18, height = 12)
ggsave(file.path(plot_dir, "mito_phylogeny_rectangular.png"), p_rect, width = 18, height = 12, dpi = 300)
cat("Saved rectangular plot\n")

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Mito phylogeny complete."
echo "  Raw alignment:     /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta"
echo "  Trimmed alignment: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/alignment/all_mito_aln.fasta-gb"
echo "  Tree:              /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/trees/mito_ardeidae.treefile"
echo "  Plots:             /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito/plots/"
echo "==================================================================="
