#!/usr/bin/env bash
###############################################################################
# BUSCO-based Multi-Species Phylogeny — Ardea + close relatives subset (NUCLEOTIDE)
# Uses MetaEuk BUSCO output (.fna) from busco_metaeuk_ardeidae.sh,
# then aligns with MAFFT, builds gene trees with IQ-TREE, and species
# tree with ASTRAL.
# Prerequisite: run busco_metaeuk_ardeidae.sh first.
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
BUSCO_DIR="${WD}/results/BUSCO_metaeuk"
RESULTS="${WD}/results/phylogeny/BUSCO_nt_subset"
LOGS="${WD}/logs"
ASTRAL="/opt/bioinformatics/Astral-5.7.7/Astral/astral.5.7.7.jar"
PARALLEL_JOBS=100

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${RESULTS}/gene_sequences" \
         "${RESULTS}/alignments" \
         "${RESULTS}/gene_trees" \
         "${RESULTS}/astral" \
         "${RESULTS}/plots" \
         "${LOGS}"

echo "==================================================================="
echo "BUSCO-based Nucleotide Phylogenomic Analysis — Ardea subset"
echo "==================================================================="
echo "BUSCO directory (MetaEuk): ${BUSCO_DIR}"
echo "Results:                   ${RESULTS}"
echo ""

###############################################################################
# 2. Identify all species with completed BUSCO runs (subset only)
###############################################################################

echo "Step 1: Identifying species with BUSCO data (subset)... "
> "${RESULTS}/species_list.txt"

# Target genera: Ardea, Bubulcus, Butorides, Ardeola
# Include Cochlearius as outgroup
# Exclude: Ardea_alba, Ardea_novaehollandiae, and all other non-target genera
TARGET_PREFIXES=(
    "Ardea_"
    "Bubulcus_"
    "Butorides_"
    "Ardeola_"
    "Cochlearius_"
)

for dir in "${BUSCO_DIR}"/*/; do
    species=$(basename "${dir}")
    # Skip Ardea_novaehollandiae specifically
    [[ "${species}" == *"Ardea_novaehollandiae"* ]] && { echo "  — excluded: ${species}"; continue; }
    [[ "${species}" == *"Ardea_alba"* ]] && { echo "  — excluded: ${species}"; continue; }
    # Keep only target genera
    skip=0
    for prefix in "${TARGET_PREFIXES[@]}"; do
        [[ "${species}" == "${prefix}"* ]] && { skip=1; break; }
    done
    if [ "${skip}" -eq 0 ]; then
        echo "  — excluded (non-target genus): ${species}"
        continue
    fi
    # For single specimen per species (except Ardea_insignis)
    # Extract base species name (removes _GCA suffix) - e.g., Ardea_cinerea_GCA_xxx -> Ardea_cinerea
    base_species=$(echo "${species}" | sed 's/_GCA.*//; s/_ONT//')
    # Ardea_insignis can have multiple specimens - check genus and species name
    if [[ "${species}" != *"insignis"* ]]; then
        # Check if we already have this base species in the list (prefix match)
        if [ -s "${RESULTS}/species_list.txt" ] && grep -q "^${base_species}" "${RESULTS}/species_list.txt"; then
            echo "  — skipped duplicate (single specimen per species): ${species}"
            continue
        fi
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
echo "Total species with completed BUSCO (subset): ${NUM_SPECIES}"

if [ "${NUM_SPECIES}" -lt 4 ]; then
    echo "ERROR: Need at least 4 species for phylogeny. Aborting."
    exit 1
fi

###############################################################################
# 3. Find BUSCO genes with .fna files present in at least (N-2) species
#    Count is based on actual .fna file presence, not full_table.tsv, to
#    avoid discrepancies where MetaEuk marks a gene Complete in the table
#    but does not write the corresponding .fna file.
###############################################################################

echo ""
echo "==================================================================="
echo "Step 2: Finding single-copy BUSCO genes with .fna in >= N-2 species"
echo "==================================================================="

MIN_SPECIES=$(( NUM_SPECIES - 2 ))
echo "Minimum species required: ${MIN_SPECIES} / ${NUM_SPECIES}"

> "${RESULTS}/all_busco_genes.txt"

while read -r species; do
    fna_dir="${BUSCO_DIR}/${species}/run_aves_odb10/busco_sequences/single_copy_busco_sequences"
    [ -d "${fna_dir}" ] || continue
    find "${fna_dir}" -maxdepth 1 -name "*.fna" -printf "%f\n" 2>/dev/null \
        | sed 's/\.fna$//' >> "${RESULTS}/all_busco_genes.txt" || true
done < "${RESULTS}/species_list.txt"

sort "${RESULTS}/all_busco_genes.txt" | uniq -c | \
    awk -v min="${MIN_SPECIES}" '$1 >= min {print $2}' > "${RESULTS}/universal_genes.txt"

NUM_GENES=$(wc -l < "${RESULTS}/universal_genes.txt")
echo "Genes with .fna in >= ${MIN_SPECIES} species: ${NUM_GENES}"

if [ "${NUM_GENES}" -lt 10 ]; then
    echo "WARNING: Only ${NUM_GENES} genes found. Results may be unreliable."
fi

###############################################################################
# 4. Collect .fna sequences directly from MetaEuk BUSCO output
###############################################################################

echo ""
echo "==================================================================="
echo "Step 3: Collecting nucleotide sequences from MetaEuk BUSCO output"
echo "==================================================================="

echo "Collecting ${NUM_GENES} genes across ${NUM_SPECIES} species..."
while read -r gene; do
    > "${RESULTS}/gene_sequences/${gene}.fasta"
    while read -r species; do
        fna="${BUSCO_DIR}/${species}/run_aves_odb10/busco_sequences/single_copy_busco_sequences/${gene}.fna"
        [ -f "${fna}" ] || continue
        # Replace the internal BUSCO header with the species label
        echo ">${species}" >> "${RESULTS}/gene_sequences/${gene}.fasta"
        grep -v "^>" "${fna}" >> "${RESULTS}/gene_sequences/${gene}.fasta"
    done < "${RESULTS}/species_list.txt"
done < "${RESULTS}/universal_genes.txt"

# Remove genes missing in more than 2 species (verify against actual FASTA counts)
echo "Filtering genes missing in more than 2 species..."
> "${RESULTS}/universal_genes_clean.txt"
while read -r gene; do
    count=$(grep -c "^>" "${RESULTS}/gene_sequences/${gene}.fasta" 2>/dev/null || echo 0)
    if [ "${count}" -ge "${MIN_SPECIES}" ]; then
        echo "${gene}" >> "${RESULTS}/universal_genes_clean.txt"
    fi
done < "${RESULTS}/universal_genes.txt"

NUM_GENES_CLEAN=$(wc -l < "${RESULTS}/universal_genes_clean.txt")
echo "Genes after completeness filter: ${NUM_GENES_CLEAN} / ${NUM_GENES}"
cp "${RESULTS}/universal_genes_clean.txt" "${RESULTS}/universal_genes.txt"

echo "Sequence collection complete."

###############################################################################
# 5. Align each gene + build gene trees + ASTRAL via qsub
###############################################################################

ALIGN_SCRIPT="${WD}/shell/qsub_busco_nt_subset_align.sh"
cat > "${ALIGN_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N BUSCO_nt_subset_align
#PBS -o ${LOGS}/BUSCO_nt_subset_align.log
#PBS -j oe
#PBS -l select=1:ncpus=${PARALLEL_JOBS}:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate mafft-7.487

align_gene() {
    gene=\$1
    gene_fasta="${RESULTS}/gene_sequences/\${gene}.fasta"
    alignment="${RESULTS}/alignments/\${gene}_aln.fasta"

    [ -f "\${gene_fasta}" ] || return
    num_seqs=\$(grep -c "^>" "\${gene_fasta}" || true)
    [ "\${num_seqs}" -ge 4 ] || return

    mafft --auto --adjustdirection --quiet "\${gene_fasta}" > "\${alignment}.tmp" 2>/dev/null
    # Strip MAFFT's _R_ reverse-complement prefix from sequence headers
    sed 's/^>_R_/>/g' "\${alignment}.tmp" > "\${alignment}"
    rm -f "\${alignment}.tmp"
    echo "  aligned: \${gene} (\${num_seqs} seqs)"
}
export -f align_gene
export RESULTS

echo "=== Aligning genes with MAFFT ==="
cat "${RESULTS}/universal_genes.txt" | \
    /bin/parallel -j ${PARALLEL_JOBS} --will-cite align_gene {}

NUM_ALIGNMENTS=\$(ls "${RESULTS}/alignments/"*.fasta 2>/dev/null | wc -l)
echo "Generated \${NUM_ALIGNMENTS} alignments."

###############################################################################
# Build individual gene trees with IQ-TREE
###############################################################################

conda activate iq-tree-3.0.1

build_tree() {
    gene=\$1
    alignment="${RESULTS}/alignments/\${gene}_aln.fasta"
    [ -f "\${alignment}" ] || return

    gene_dir="${RESULTS}/gene_trees/\${gene}"
    mkdir -p "\${gene_dir}"
    cd "\${gene_dir}"

    iqtree -s "\${alignment}" -m GTR+G -bb 1000 -T 1 \
        --prefix "\${gene}" > /dev/null 2>&1

    treefile="\${gene_dir}/\${gene}.treefile"
    if [ -f "\${treefile}" ]; then
        cp "\${treefile}" "${RESULTS}/astral/\${gene}.tree"
        echo "  tree built: \${gene}"
    fi
}
export -f build_tree
export RESULTS

echo "=== Building gene trees with IQ-TREE (GTR+G) ==="
cat "${RESULTS}/universal_genes.txt" | \
    /bin/parallel -j ${PARALLEL_JOBS} --will-cite build_tree {}

NUM_TREES=\$(ls "${RESULTS}/astral/"*.tree 2>/dev/null | wc -l)
echo "Generated \${NUM_TREES} gene trees."

###############################################################################
# Build species tree with ASTRAL
###############################################################################

echo "=== Building species tree with ASTRAL ==="
cat "${RESULTS}/astral/"*.tree > "${RESULTS}/astral/all_gene_trees.trees"

module load Phylogeny/Astral-5.7.7

java -jar "${ASTRAL}" \
    -i "${RESULTS}/astral/all_gene_trees.trees" \
    -o "${RESULTS}/astral/species_tree.tre" \
    2> "${RESULTS}/astral/astral.log"

if [ -f "${RESULTS}/astral/species_tree.tre" ]; then
    echo "✓ Species tree built successfully"
    cat "${RESULTS}/astral/species_tree.tre"
else
    echo "✗ ERROR: ASTRAL failed — see ${RESULTS}/astral/astral.log"
    exit 1
fi

echo "==================================================================="
echo "Summary"
echo "==================================================================="
echo "Species:        \${NUM_SPECIES:-?}"
echo "Universal genes (clean): \${NUM_GENES_CLEAN:-?}"
echo "Alignments:     \${NUM_ALIGNMENTS:-?}"
echo "Gene trees:     \${NUM_TREES:-?}"
echo "Species tree:   ${RESULTS}/astral/species_tree.tre"
echo "==================================================================="
QSUB

JOBID=$(qsub "${ALIGN_SCRIPT}")
echo ""
echo ">>> Submitted alignment + phylogeny job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/BUSCO_nt_subset_align.log"
echo "    Results: ${RESULTS}/astral/species_tree.tre"

###############################################################################
# 6. Plot species tree (submitted after ASTRAL finishes)
###############################################################################

PLOT_SCRIPT="${LOGS}/busco_nt_subset_plot.sh"
TREE_FILE="${RESULTS}/astral/species_tree.tre"
PLOT_DIR="${RESULTS}/plots"

cat > "${PLOT_SCRIPT}" << 'PLOTJOB'
#!/bin/bash
#PBS -N BUSCO_nt_subset_plot
#PBS -l select=1:ncpus=4:mem=16gb
#PBS -j oe
#PBS -o LOGFILE_PLACEHOLDER

set -euo pipefail

TREE_FILE="TREEFILE_PLACEHOLDER"
PLOT_DIR="PLOTDIR_PLACEHOLDER"

mkdir -p "${PLOT_DIR}"

WAIT=0
until [ -f "${TREE_FILE}" ] || [ "${WAIT}" -ge 600 ]; do
    echo "Waiting for species tree... (${WAIT}s)"
    sleep 30
    WAIT=$(( WAIT + 30 ))
done

[ -f "${TREE_FILE}" ] || { echo "ERROR: species tree not found"; exit 1; }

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

# Root on Cochlearius outgroup
outgroup <- grep("^Cochlearius", tree$tip.label, value = TRUE)
if (length(outgroup) == 0) stop("No outgroup Cochlearius found in tree")
tree <- root(tree, outgroup = outgroup, resolve.root = TRUE)
tree <- ladderize(tree)

tip_data <- data.frame(
    label     = tree$tip.label,
    stringsAsFactors = FALSE
)
tip_data$display   <- gsub("_", " ", sub("_GCA_.*", "", sub("^_R_", "", tip_data$label)))
tip_data$genus     <- sub(" .*", "", tip_data$display)
tip_data$is_target <- grepl("^Ardea_insignis", tip_data$label)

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

p_rect <- make_plot(tree, tip_data, "roundrect")
ggsave(
    file.path(plot_dir, "busco_nt_subset_phylogeny_roundrect.pdf"),
    plot = p_rect,
    width = 20, height = 0.4 * length(tree$tip.label) + 4,
    limitsize = FALSE
)
ggsave(
    file.path(plot_dir, "busco_nt_subset_phylogeny_roundrect.png"),
    plot = p_rect,
    width = 20, height = 0.4 * length(tree$tip.label) + 4,
    dpi = 300, limitsize = FALSE
)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "=== Done ==="
PLOTJOB

sed -i "s|LOGFILE_PLACEHOLDER|${LOGS}/BUSCO_nt_subset_plot.log|g" "${PLOT_SCRIPT}"
sed -i "s|TREEFILE_PLACEHOLDER|${TREE_FILE}|g"              "${PLOT_SCRIPT}"
sed -i "s|PLOTDIR_PLACEHOLDER|${PLOT_DIR}|g"                "${PLOT_SCRIPT}"

chmod +x "${PLOT_SCRIPT}"

PLOT_JOBID=$(qsub -W depend=afterok:${JOBID} "${PLOT_SCRIPT}")
echo ">>> Submitted plot job: ${PLOT_JOBID} (depends on ${JOBID})"
echo "    Log:    ${LOGS}/BUSCO_nt_subset_plot.log"
echo "    Plots:  ${PLOT_DIR}/"