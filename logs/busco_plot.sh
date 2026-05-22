#!/bin/bash
#PBS -N BUSCO_plot
#PBS -l select=1:ncpus=4:mem=16gb
#PBS -j oe
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_plot.log

set -euo pipefail

TREE_FILE="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/species_tree.tre"
PLOT_DIR="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/plots"

mkdir -p "${PLOT_DIR}"

# Wait for the tree file (ASTRAL job dependency not guaranteed, poll briefly)
WAIT=0
until [ -f "${TREE_FILE}" ] || [ "${WAIT}" -ge 600 ]; do
    echo "Waiting for species tree... (${WAIT}s)"
    sleep 30
    WAIT=$(( WAIT + 30 ))
done

if [ ! -f "${TREE_FILE}" ]; then
    echo "ERROR: Species tree not found after waiting: ${TREE_FILE}"
    exit 1
fi

echo "=== Plotting BUSCO species tree with ggtree ==="

export TREE_FILE
export PLOT_DIR

Rscript - << 'RSCRIPT'
suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
})

tree_file <- Sys.getenv("TREE_FILE")
plot_dir  <- Sys.getenv("PLOT_DIR")

tree <- read.tree(tree_file)

# Root on Scopus + Ciconia outgroup clade
outgroup <- grep("^Scopus|^Ciconia", tree$tip.label, value = TRUE)
if (length(outgroup) == 0) stop("No outgroup tips (Scopus/Ciconia) found in tree")
tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
tree <- ladderize(tree)

# Build tip annotation table
tip_data <- data.frame(
    label     = tree$tip.label,
    stringsAsFactors = FALSE
)
tip_data$display   <- gsub("_", " ", sub("_GCA_.*", "", tip_data$label))
tip_data$genus     <- sub(" .*", "", tip_data$display)
tip_data$is_target <- grepl("^Ardea_insignis", tip_data$label)

# Colour palette per genus
genera   <- sort(unique(tip_data$genus))
n_genera <- length(genera)
pal      <- setNames(
    c(RColorBrewer::brewer.pal(min(n_genera, 9), "Set1"),
      rep("grey50", max(0, n_genera - 9)))[seq_len(n_genera)],
    genera
)

make_plot <- function(tree, tip_data, layout) {
    p <- ggtree(tree, layout = layout, linewidth = 0.6) %<+% tip_data +
        geom_tiplab(
            aes(label = display, colour = genus),
            size = 3, hjust = -0.05
        ) +
        geom_tippoint(
            aes(colour = genus, shape = is_target, size = is_target)
        ) +
        geom_nodelab(
            aes(label = label),
            size = 2.2, colour = "blue", hjust = 1.2, vjust = -0.3
        ) +
        scale_colour_manual(values = pal, name = "Genus") +
        scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
        scale_size_manual(values  = c(`FALSE` = 1.5, `TRUE` = 4), guide = "none") +
        geom_treescale(fontsize = 3) +
        theme_tree2() +
        theme(legend.position = "right",
              plot.margin = unit(c(0.5, 8, 0.5, 0.5), "cm")) +
        coord_cartesian(clip = "off")
    p
}

# Rectangular
p_rect <- make_plot(tree, tip_data, "rectangular")
ggsave(
    file.path(plot_dir, "busco_phylogeny_rectangular.pdf"),
    plot = p_rect,
    width = 20, height = 0.4 * length(tree$tip.label) + 4,
    limitsize = FALSE
)

# Circular
p_circ <- make_plot(tree, tip_data, "circular")
ggsave(
    file.path(plot_dir, "busco_phylogeny_circular.pdf"),
    plot = p_circ,
    width = 12, height = 12
)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "=== Done ==="
