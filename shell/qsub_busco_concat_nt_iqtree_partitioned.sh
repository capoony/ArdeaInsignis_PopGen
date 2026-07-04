#!/bin/bash
#PBS -N BUSCO_concat_nt_partitioned_IQtree
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_concat_nt_partitioned_iqtree.log
#PBS -j oe
#PBS -l select=1:ncpus=64:mem=400gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate iq-tree-3.0.1

PREFIX="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/trees/busco_concat_nt_partitioned"

echo "==================================================================="
echo "IQ-TREE NT supermatrix analysis (partitioned, MFP+MERGE)"
echo "==================================================================="
echo "Input:       /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/supermatrix/supermatrix.fasta"
echo "Partitions:  /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/supermatrix/partitions.txt"
echo "Threads:     64"
echo ""

iqtree \
    -s "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/supermatrix/supermatrix.fasta" \
    -p "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/supermatrix/partitions.txt" \
    -m MFP+MERGE \
    -bb 1000 \
    -alrt 1000 \
    -o "Ciconia_ciconia_GCA_977020515.1" \
    -T 64 \
    --prefix "${PREFIX}" \
    --redo

echo ""
if [ -f "${PREFIX}.treefile" ]; then
    echo "✓ Tree: ${PREFIX}.treefile"
else
    echo "✗ ERROR: IQ-TREE did not produce a treefile"
    exit 1
fi

###############################################################################
# Plot with ggtree
###############################################################################

PLOT_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/plots"
mkdir -p "${PLOT_DIR}"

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

outgroup <- grep("Ciconia", tree$tip.label, value = TRUE)
if (length(outgroup) > 0) tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
tree <- ladderize(tree)

tip_data <- data.frame(label = tree$tip.label, stringsAsFactors = FALSE)
tip_data$display   <- gsub("_", " ", sub("_GCA_.*|_GCF_.*", "", tip_data$label))
tip_data$genus     <- sub(" .*", "", tip_data$display)
tip_data$is_target <- grepl("^Ardea_insignis", tip_data$label)

genera <- sort(unique(tip_data$genus))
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

n <- length(tree$tip.label)
p_rect <- make_plot(tree, tip_data, "roundrect")
ggsave(file.path(plot_dir, "busco_concat_nt_partitioned_roundrect.pdf"),
       p_rect, width = 20, height = 0.4 * n + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "busco_concat_nt_partitioned_roundrect.png"),
       p_rect, width = 20, height = 0.4 * n + 4, dpi = 300, limitsize = FALSE)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Done — tree: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/trees/busco_concat_nt_partitioned.treefile"
echo "       plots: /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO_concat_nt_partitioned/plots/"
echo "==================================================================="
