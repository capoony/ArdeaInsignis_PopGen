#!/usr/bin/env Rscript
###############################################################################
# Plotting script for mito_partitioned_phylogeny_subset
# Run this separately after the tree is generated
###############################################################################

suppressPackageStartupMessages({
    library(ape)
    library(ggtree)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
tree_file <- if (length(args) >= 1) args[1] else 
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned_subset/trees/mito_partitioned_subset.treefile"
plot_dir <- if (length(args) >= 2) args[2] else 
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/mito_partitioned_subset/plots"

tree <- read.tree(tree_file)
cat("Tips loaded:", length(tree$tip.label), "\n")
cat(paste(" ", tree$tip.label), sep="\n")

# Root on Cochlearius outgroup (match by genus)
outgroup_tips <- grep("^Cochlearius", tree$tip.label, value = TRUE)
if (length(outgroup_tips) > 0) {
    tree <- root(tree, outgroup = outgroup_tips, resolve.root = TRUE, edgelabel = TRUE)
    tree <- ladderize(tree)
    cat("Rooted with:", paste(outgroup_tips, collapse = ", "), "\n")
} else {
    warning("No Cochlearius outgroup found in tree")
}

tip_data <- data.frame(
    label       = tree$tip.label,
    genus       = sub("_.*", "", tree$tip.label),
    is_target   = grepl("^Ardea_insignis", tree$tip.label),
    is_outgroup = grepl("^Cochlearius", tree$tip.label),
    stringsAsFactors = FALSE
)
tip_data$display <- gsub("_MitoFinder", " (MitoFinder)",
                    gsub("_ONT", " (ONT assembly)",
                    gsub("_", " ",
                    sub("^_R_", "", tip_data$label))))

# Create plot directory if needed
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# Rectangular plot
p_rect <- ggtree(tree, layout = "roundrect") %<+% tip_data +
    geom_tiplab(aes(label    = display,
                    color    = genus,
                    fontface = ifelse(is_target, "bold.italic", "italic")),
                size = 3.5, offset = 0.0001) +
    geom_tippoint(aes(subset = is_target),   color = "red",       size = 3, shape = 17) +
    geom_tippoint(aes(subset = is_outgroup), color = "darkgreen", size = 3, shape = 15) +
    geom_nodelab(aes(label = label), size = 2.2, hjust = 1.2, vjust = -0.3, color = "blue") +
    theme_tree2() +
    theme(legend.position = "right",
          plot.title = element_text(size = 13, face = "bold"),
          plot.margin = unit(c(0.5, 6, 0.5, 0.5), "cm")) +
    coord_cartesian(clip = "off") +
    ggtitle("Ardea subset mitogenome phylogeny — gene-partitioned (MAFFT + IQ-TREE MFP+MERGE, 1000 UFboot)") +
    scale_color_discrete(name = "Genus")

ggsave(file.path(plot_dir, "mito_partitioned_subset_rectangular.pdf"), p_rect,
       width = 18, height = 0.35 * length(tree$tip.label) + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "mito_partitioned_subset_rectangular.png"), p_rect,
       width = 18, height = 0.35 * length(tree$tip.label) + 4, dpi = 300, limitsize = FALSE)
cat("Saved rectangular plot\n")

cat("Plots written to:", plot_dir, "\n")