#!/bin/bash
###############################################################################
# Mitogenome-based Phylogeny — Ardeidae + Ardea insignis
# Input:  data/mito/mito.fasta.gz  (21 RefSeq mitogenomes incl. NC_040004.1)
#         results/mitofinder/      (MitoFinder ONT assembly, appended if ready)
# Steps:  rename FASTA headers → MAFFT → IQ-TREE → ggtree R plots
# Output: results/phylogeny/mito/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
MITO_FASTA="${WD}/data/mito/mito.fasta.gz"
MITOFINDER_DIR="${WD}/results/mitofinder"
RESULTS="${WD}/results/phylogeny/mito"
LOGS="${WD}/logs"
THREADS=32
OUTGROUP="Ciconia_ciconia"

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${RESULTS}/alignment" \
         "${RESULTS}/trees" \
         "${RESULTS}/plots" \
         "${LOGS}"

echo "==================================================================="
echo "Mitogenome Phylogenomic Analysis — Ardeidae"
echo "==================================================================="

###############################################################################
# 2. Prepare combined FASTA — rename headers to Genus_species
#    Input headers: >NC_002197.1 Ciconia ciconia mitochondrion, complete genome
#    Output headers: >Ciconia_ciconia
#    Note: "voucher" entries (Gorsachius) → just fields 2+3 = correct genus/sp
###############################################################################

echo ">>> Preparing sequences..."

COMBINED="${RESULTS}/alignment/all_mito.fasta"

zcat "${MITO_FASTA}" | \
    awk '/^>/ { split($0, a, " "); print ">" a[2] "_" a[3]; next } { print }' \
    > "${COMBINED}"

echo "  Renamed headers from mito.fasta.gz"
echo "  Sequences from RefSeq: $(grep -c '^>' "${COMBINED}")"

# ── Ardea insignis ONT assembly (REQUIRED) ───────────────────────────────────
MITOFINDER_FA="${MITOFINDER_DIR}/Ardea_insignis/Ardea_insignis_MitoFinder_mitfi_Final_Results/Ardea_insignis_mtDNA_contig.fasta"

if [ ! -f "${MITOFINDER_FA}" ]; then
    echo ""
    echo "ERROR: Ardea insignis MitoFinder output not found."
    echo "       Run mitofinder_ArdeaInsignis.sh first."
    exit 1
fi

echo ">Ardea_insignis_ONT" >> "${COMBINED}"
grep -v "^>" "${MITOFINDER_FA}" >> "${COMBINED}"
echo "  Appended: Ardea_insignis_ONT"

# ── Selected MitoFinder results (reference genomes) ──────────────────────────
# Only the five assemblies below provide reliable mito sequences.
# All others are excluded (contamination, fragmentation, or redundancy).
echo "  Appending selected MitoFinder results..."

MITO_WHITELIST=(
    "Nyctanassa_violacea_GCA_977969405.1"
    "Botaurus_lentiginosus_GCA_982554215.1"
    "Ixobrychus_minutus_GCA_982553165.1"
    "Cochlearius_cochlearius_GCA_013396365.1"
)

for species in "${MITO_WHITELIST[@]}"; do
    species_dir="${MITOFINDER_DIR}/${species}/"

    # MitoFinder puts results in: ${species}/${species}_MitoFinder_mitfi_Final_Results/
    # Accept any *mtDNA_contig*.fasta (handles _1, _2, etc.)
    contig=$(find "${species_dir}" -name "*mtDNA_contig*.fasta" 2>/dev/null \
             | sort | head -1 || true)
    if [ -z "${contig}" ]; then
        echo "  WARNING: no mtDNA contig FASTA found for ${species} — skipping"
        continue
    fi

    label="${species}_MitoFinder"
    echo ">${label}" >> "${COMBINED}"
    # Remove header line(s) from contig file before appending
    grep -v "^>" "${contig}" >> "${COMBINED}"
    echo "  Appended: ${label}  (${contig##*/})"
done

NUM_SEQS=$(grep -c '^>' "${COMBINED}")
echo "  Final input: ${NUM_SEQS} sequences"

###############################################################################
# 3. Alignment + IQ-TREE + plots via qsub
###############################################################################

MITO_SCRIPT="${WD}/shell/qsub_mito_phylogeny.sh"
cat > "${MITO_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N MitoPhylogeny_Ardeidae
#PBS -o ${LOGS}/mito_phylogeny.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh

###############################################################################
# Step A: Align with MAFFT
###############################################################################

echo "=== Aligning with MAFFT ==="
conda activate mafft-7.487

mafft --auto \
      --adjustdirection \
      --thread ${THREADS} \
      "${COMBINED}" \
    > "${RESULTS}/alignment/all_mito_aln.fasta"

echo "  Alignment done: \$(grep -c '^>' "${RESULTS}/alignment/all_mito_aln.fasta") sequences"

###############################################################################
# Step A.5: Trim poorly aligned regions with Gblocks
###############################################################################

echo "=== Trimming alignment with Gblocks ==="
conda activate phyluce-1.7.1

# -t=d : DNA sequences
# -b4=5 : minimum block length of 5 (more permissive than default 10)
# -b5=h : allow positions with gaps in up to half the sequences
# Output: all_mito_aln.fasta-gb  (Gblocks appends -gb)
Gblocks "${RESULTS}/alignment/all_mito_aln.fasta" \
    -t=d \
    -b4=5 \
    -b5=h \
    || true   # Gblocks exits non-zero even on success when blocks are trimmed

TRIMMED="${RESULTS}/alignment/all_mito_aln.fasta-gb"

if [ ! -f "\${TRIMMED}" ]; then
    echo "ERROR: Gblocks did not produce output. Check alignment." >&2
    exit 1
fi

ORIG_LEN=\$(awk '/^>/{next} {len+=length(\$0)} END{print len}' "${RESULTS}/alignment/all_mito_aln.fasta")
TRIM_LEN=\$(awk '/^>/{next} {len+=length(\$0)} END{print len}' "\${TRIMMED}")
echo "  Original alignment length: \${ORIG_LEN} bp"
echo "  Trimmed alignment length:  \${TRIM_LEN} bp"
echo "  Retained: \$(echo "scale=1; \${TRIM_LEN}*100/\${ORIG_LEN}" | bc)%"

###############################################################################
# Step B: Build ML tree with IQ-TREE (on Gblocks-trimmed alignment)
###############################################################################

echo "=== Building tree with IQ-TREE ==="
conda activate iq-tree-3.0.1

cd "${RESULTS}/trees"

# Remove stale checkpoints
rm -f mito_ardeidae.ckp.gz mito_ardeidae.model.gz

iqtree \
    -s "\${TRIMMED}" \
    -m MFP \
    -bb 1000 \
    -T ${THREADS} \
    --prefix mito_ardeidae

if [ ! -f "${RESULTS}/trees/mito_ardeidae.treefile" ]; then
    echo "ERROR: IQ-TREE did not produce a treefile." >&2
    exit 1
fi

echo "  Tree: ${RESULTS}/trees/mito_ardeidae.treefile"

###############################################################################
# Step C: Plot with ggtree in R
###############################################################################

echo "=== Plotting with ggtree ==="

export TREE_FILE="${RESULTS}/trees/mito_ardeidae.treefile"
export PLOT_DIR="${RESULTS}/plots"
export OUTGROUP="${OUTGROUP}"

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
cat("Tips loaded:", length(tree\$tip.label), "\n")
cat(paste(" ", tree\$tip.label), sep="\n")

# Root with Ciconia ciconia
if (outgroup %in% tree\$tip.label) {
    tree <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
    tree <- ladderize(tree)
    cat("Rooted with:", outgroup, "\n")
} else {
    warning("Outgroup not found: ", outgroup)
}

# Tip metadata
tip_data <- data.frame(
    label   = tree\$tip.label,
    genus   = sub("_.*", "", tree\$tip.label),
    is_target   = grepl("^Ardea_insignis", tree\$tip.label),
    is_alba     = grepl("^Ardea_alba_MitoFinder", tree\$tip.label),
    is_outgroup = grepl("^Ciconia", tree\$tip.label),
    stringsAsFactors = FALSE
)
# Pretty labels: Genus_species → Genus species, _ONT/_MitoFinder stays
tip_data\$display <- gsub("_MitoFinder", " (MitoFinder)",
                    gsub("_ONT", " (ONT assembly)",
                    gsub("_", " ",
                    sub("^_R_", "", tip_data\$label))))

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
echo "  Raw alignment:     ${RESULTS}/alignment/all_mito_aln.fasta"
echo "  Trimmed alignment: ${RESULTS}/alignment/all_mito_aln.fasta-gb"
echo "  Tree:              ${RESULTS}/trees/mito_ardeidae.treefile"
echo "  Plots:             ${RESULTS}/plots/"
echo "==================================================================="
QSUB

JOBID=$(qsub "${MITO_SCRIPT}")
echo ">>> Submitted mito phylogeny job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/mito_phylogeny.log"
echo "    Results: ${RESULTS}/"
