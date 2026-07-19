#!/bin/bash
###############################################################################
# Mitogenome Gene-Partitioned Phylogeny — Ardeidae + Ardea insignis
# Input:  data/mito/mito.gb.gz            (21 RefSeq annotated mitogenomes)
#         results/mitofinder/*/...gb      (MitoFinder annotations — all species)
# Steps:  extract 13 CDS per species → per-gene MAFFT alignments →
#         IQ-TREE with partition model → ggtree plots
# Output: results/phylogeny/mito_partitioned/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
MITO_GB="${WD}/data/mito/mito.gb.gz"
MITOFINDER_DIR="${WD}/results/mitofinder"
RESULTS="${WD}/results/phylogeny/mito_partitioned"
LOGS="${WD}/logs"
THREADS=32
OUTGROUP="Ciconia_ciconia"

# 13 protein-coding genes present in all records
GENES="ND1 ND2 ND3 ND4 ND4L ND5 ND6 COX1 COX2 COX3 ATP6 ATP8 CYTB"

###############################################################################
# 1. Create directories
###############################################################################

mkdir -p "${RESULTS}/genes" \
         "${RESULTS}/alignments" \
         "${RESULTS}/trees" \
         "${RESULTS}/plots" \
         "${LOGS}"

###############################################################################
# 2. Check Ardea insignis MitoFinder GB is present (required)
###############################################################################

MITOFINDER_INSIGNIS_GB="${MITOFINDER_DIR}/Ardea_insignis/Ardea_insignis_MitoFinder_mitfi_Final_Results/Ardea_insignis_mtDNA_contig.gb"

if [ ! -f "${MITOFINDER_INSIGNIS_GB}" ]; then
    echo ""
    echo "ERROR: MitoFinder GenBank not found: ${MITOFINDER_INSIGNIS_GB}"
    echo "       Run mitofinder_ArdeaInsignis.sh first."
    exit 1
fi

echo "==================================================================="
echo "Gene-partitioned Mitogenome Phylogeny — Ardeidae"
echo "==================================================================="

###############################################################################
# 3. Extract CDS sequences per gene from all GB records (Python/Biopython)
###############################################################################

echo ">>> Extracting CDS sequences from GenBank files..."

python3 << PYEOF
import gzip, sys, os, glob
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

GENES = "${GENES}".split()
results_dir    = "${RESULTS}/genes"
mito_gb        = "${MITO_GB}"
mitofinder_dir = "${MITOFINDER_DIR}"

# {gene: {label: SeqRecord}}  — dict keeps one record per label per gene
gene_seqs = {g: {} for g in GENES}

def product_to_gene(product):
    """Convert product name to gene symbol."""
    product = product.lower()
    mapping = {
        'nadh dehydrogenase subunit 1': 'ND1',
        'nadh dehydrogenase subunit 2': 'ND2',
        'nadh dehydrogenase subunit 3': 'ND3',
        'nadh dehydrogenase subunit 4': 'ND4',
        'nadh dehydrogenase subunit 4l': 'ND4L',
        'nadh dehydrogenase subunit 5': 'ND5',
        'nadh dehydrogenase subunit 6': 'ND6',
        'cytochrome c oxidase subunit i': 'COX1',
        'cytochrome c oxidase subunit ii': 'COX2',
        'cytochrome c oxidase subunit iii': 'COX3',
        'atp synthase f0 subunit 6': 'ATP6',
        'atp synthase f0 subunit 8': 'ATP8',
        'cytochrome b': 'CYTB',
    }
    return mapping.get(product, None)

def add_cds(record, label):
    """Extract all 13 CDS genes from a GenBank record and add to gene_seqs."""
    tip_label = label
    for feat in record.features:
        if feat.type != "CDS":
            continue
        gene = feat.qualifiers.get("gene", [None])[0]
        if not gene or gene not in GENES:
            # Try to extract gene from product if gene qualifier missing
            product = feat.qualifiers.get("product", [None])[0]
            gene = product_to_gene(product) if product else None
        if gene not in GENES:
            continue
        if tip_label in gene_seqs[gene]:   # keep first occurrence
            continue
        seq = feat.extract(record.seq)
        gene_seqs[gene][tip_label] = SeqRecord(seq, id=tip_label, description="")

# ── Parse RefSeq records ─────────────────────────────────────────────────────
with gzip.open(mito_gb, "rt") as fh:
    for rec in SeqIO.parse(fh, "genbank"):
        words = rec.description.split()
        species = words[0] + "_" + words[1]
        add_cds(rec, species)

print(f"  RefSeq records processed.", file=sys.stderr)

# ── Parse MitoFinder GenBank files (selected species only) ───────────────────
# Only the five assemblies below provide reliable mito sequences.
# All others are excluded (contamination, fragmentation, or redundancy).
# Ardea_insignis ONT assembly is handled separately with _ONT suffix.
MITO_WHITELIST = [
    "Nyctanassa_violacea_GCA_977969405.1",
    "Botaurus_lentiginosus_GCA_982554215.1",
    "Ixobrychus_minutus_GCA_982553165.1",
    "Cochlearius_cochlearius_GCA_013396365.1",
    
    "Ardea_insignis",
    "Ardea_herodias_Aher1",
]

for species_dir in sorted(glob.glob(os.path.join(mitofinder_dir, "*/"))):
    species = os.path.basename(species_dir.rstrip("/"))
    print(species)
    if species.rstrip() not in MITO_WHITELIST:
        continue
    # Find all .gb files under Final_Results (handle multiple path patterns)
    gb_files = glob.glob(
        os.path.join(species_dir, "*_MitoFinder_mitfi_Final_Results", "*.gb")
    )
    if not gb_files:
        # Try alternate pattern for Ardea_herodias_Aher1 (megahit variant)
        gb_files = glob.glob(
            os.path.join(species_dir, "*_MitoFinder_*_mitfi_Final_Results", "*.gb")
        )
    if not gb_files:
        # Try nested directory pattern (e.g., species/species/MitoFinder_*/Final_Results/)
        gb_files = glob.glob(
            os.path.join(species_dir, "*", "*_MitoFinder_*_mitfi_Final_Results", "*.gb")
        )
    if not gb_files:
        continue
    gb_file = sorted(gb_files)[0]   # take first if multiple contigs
    suffix = "_ONT" if species == "Ardea_insignis" else "_MitoFinder"
    tip_label = species + suffix
    try:
        for rec in SeqIO.parse(gb_file, "genbank"):
            add_cds(rec, tip_label)
        print(f"  Parsed MitoFinder GB: {tip_label}  ({os.path.basename(gb_file)})",
              file=sys.stderr)
    except Exception as e:
        print(f"  WARNING: could not parse {gb_file}: {e}", file=sys.stderr)

# ── Write per-gene FASTA ──────────────────────────────────────────────────────
for gene, recs_dict in gene_seqs.items():
    recs = list(recs_dict.values())
    if not recs:
        print(f"  WARNING: no sequences for {gene}", file=sys.stderr)
        continue
    out_path = f"{results_dir}/{gene}.fasta"
    SeqIO.write(recs, out_path, "fasta")
    print(f"  {gene}: {len(recs)} sequences → {out_path}")

PYEOF

echo "  Extraction complete."
echo "  Genes with sequences: $(ls "${RESULTS}/genes/"*.fasta 2>/dev/null | wc -l)"

###############################################################################
# 4. Alignment + partitioned IQ-TREE + plots via qsub
###############################################################################

# Paths resolved here so they expand correctly inside the heredoc
CONCAT="${RESULTS}/alignments/concat_mito_aln.fasta"
PARTITION="${RESULTS}/alignments/partitions.txt"

MITO_SCRIPT="${WD}/shell/qsub_mito_partitioned_phylogeny.sh"
cat > "${MITO_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N MitoPartPhylogeny
#PBS -o ${LOGS}/mito_partitioned_phylogeny.log
#PBS -j oe
#PBS -l select=1:ncpus=${THREADS}:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh

GENES="${GENES}"

###############################################################################
# Step A: Align each gene with MAFFT
###############################################################################

echo "=== Aligning genes with MAFFT ==="
conda activate mafft-7.487

for GENE in \${GENES}; do
    IN="${RESULTS}/genes/\${GENE}.fasta"
    OUT="${RESULTS}/alignments/\${GENE}_aln.fasta"
    [ -f "\${IN}" ] || { echo "  SKIP \${GENE} (no sequences)"; continue; }
    mafft --auto --thread ${THREADS} --adjustdirection --quiet "\${IN}" > "\${OUT}"
    echo "  Aligned: \${GENE} (\$(grep -c '^>' "\${OUT}") seqs)"
done

###############################################################################
# Step B: Concatenate alignments + build partition file
###############################################################################

echo "=== Building concatenated alignment and partition file ==="

CONCAT="${RESULTS}/alignments/concat_mito_aln.fasta"
PARTITION="${RESULTS}/alignments/partitions.txt"

python3 << 'PYEOF2'
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from collections import defaultdict

genes   = "${GENES}".split()
aln_dir = "${RESULTS}/alignments"
concat  = "${CONCAT}"
partf   = "${PARTITION}"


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

cd "${RESULTS}/trees"
rm -f mito_partitioned.ckp.gz mito_partitioned.model.gz

iqtree \
    -s "${CONCAT}" \
    -p "${PARTITION}" \
    -m MFP+MERGE \
    -bb 1000 \
    -T ${THREADS} \
    --prefix mito_partitioned

if [ ! -f "${RESULTS}/trees/mito_partitioned.treefile" ]; then
    echo "ERROR: IQ-TREE did not produce a treefile." >&2
    exit 1
fi

echo "  Tree: ${RESULTS}/trees/mito_partitioned.treefile"

###############################################################################
# Step D: Plot with ggtree in R
###############################################################################

echo "=== Plotting with ggtree ==="

export TREE_FILE="${RESULTS}/trees/mito_partitioned.treefile"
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
outgroup  <- Sys.getenv("OUTGROUP")

tree <- read.tree(tree_file)
cat("Tips loaded:", length(tree\$tip.label), "\n")
cat(paste(" ", tree\$tip.label), sep="\n")

if (outgroup %in% tree\$tip.label) {
    tree <- root(tree, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
    tree <- ladderize(tree)
    cat("Rooted with:", outgroup, "\n")
} else {
    warning("Outgroup not found: ", outgroup)
}

tip_data <- data.frame(
    label       = tree\$tip.label,
    genus       = sub("_.*", "", tree\$tip.label),
    is_target   = grepl("^Ardea_insignis", tree\$tip.label),
    is_alba     = grepl("^Ardea_alba_MitoFinder", tree\$tip.label),
    is_outgroup = grepl("^Ciconia", tree\$tip.label),
    stringsAsFactors = FALSE
)
tip_data\$display <- gsub("_MitoFinder", " (MitoFinder)",
                    gsub("_ONT", " (ONT assembly)",
                    gsub("_", " ",
                    sub("^_R_", "", tip_data\$label))))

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
       width = 18, height = 0.35 * length(tree\$tip.label) + 4, limitsize = FALSE)
ggsave(file.path(plot_dir, "mito_partitioned_rectangular.png"), p_rect,
       width = 18, height = 0.35 * length(tree\$tip.label) + 4, dpi = 300, limitsize = FALSE)
cat("Saved rectangular plot\n")

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo "==================================================================="
echo "Gene-partitioned mito phylogeny complete."
echo "  Gene alignments: ${RESULTS}/alignments/"
echo "  Concat + parts:  ${RESULTS}/alignments/concat_mito_aln.fasta"
echo "                   ${RESULTS}/alignments/partitions.txt"
echo "  Tree:            ${RESULTS}/trees/mito_partitioned.treefile"
echo "  Plots:           ${RESULTS}/plots/"
echo "==================================================================="
QSUB

JOBID=$(qsub "${MITO_SCRIPT}")
echo ">>> Submitted gene-partitioned mito phylogeny job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/mito_partitioned_phylogeny.log"
echo "    Results: ${RESULTS}/"
