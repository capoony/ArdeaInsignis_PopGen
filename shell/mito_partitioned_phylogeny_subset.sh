#!/bin/bash
###############################################################################
# Mitogenome Gene-Partitioned Phylogeny — Ardea + close relatives subset
# Input:  data/mito/mito.gb.gz            (22 RefSeq annotated mitogenomes)
#         results/mitofinder/*/...gb      (MitoFinder annotations — subset species)
# Steps:  extract 13 CDS per species → per-gene MAFFT alignments →
#         IQ-TREE with partition model → ggtree plots
# Output: results/phylogeny/mito_partitioned_subset/
###############################################################################

set -euo pipefail

###############################################################################
# Variables
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
MITO_GB="${WD}/data/mito/mito.gb.gz"
MITOFINDER_DIR="${WD}/results/mitofinder"
RESULTS="${WD}/results/phylogeny/mito_partitioned_subset"
LOGS="${WD}/logs"
THREADS=32
OUTGROUP="Cochlearius_cochlearius_MitoFinder"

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
echo "Gene-partitioned Mitogenome Phylogeny — Ardea subset + outgroup"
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

def add_cds(record, label, is_ont=False):
    """Extract all 13 CDS genes from a GenBank record and add to gene_seqs."""
    tip_label = label
    for feat in record.features:
        if feat.type != "CDS":
            continue
        gene = feat.qualifiers.get("gene", [None])[0]
        if gene not in GENES:
            continue
        if tip_label in gene_seqs[gene]:   # keep first occurrence
            continue
        seq = feat.extract(record.seq)
        gene_seqs[gene][tip_label] = SeqRecord(seq, id=tip_label, description="")

# ── Parse RefSeq records — filter for target genera only ─────────────────────────
# Exclude Ardea_novaehollandiae (Great Egret - too divergent/specific)
TARGET_GENERA = ["Ardea", "Bubulcus", "Butorides", "Ardeola"]
EXCLUDED_SPECIES = ["Ardea_novaehollandiae"]

# Track seen species to ensure only one specimen per species (Ardea_insignis is exception)
seen_species = set()

def get_base_species(name):
    """Extract base species name (e.g., Bubulcus_ibis_GCA_xxx -> Bubulcus_ibis)"""
    if "_" not in name:
        return name
    genus = name.split("_")[0]
    for genus_prefix in TARGET_GENERA:
        if name.startswith(genus_prefix + "_"):
            return name.split("_GCA")[0].split("_ONT")[0]
    return name

with gzip.open(mito_gb, "rt") as fh:
    for rec in SeqIO.parse(fh, "genbank"):
        words = rec.description.split()
        if len(words) < 2:
            continue
        genus = words[0]
        # Keep only Ardea, Bubulcus, Butorides, Ardeola
        if genus not in TARGET_GENERA:
            continue
        species = genus + "_" + words[1]
        # Skip explicitly excluded species
        if species in EXCLUDED_SPECIES:
            continue
        # Track species for deduplication (Ardea_insignis is exception)
        base = species  # For RefSeq, species is already the base name
        if base not in ["Ardea_insignis"]:
            if base in seen_species:
                continue
            seen_species.add(base)
        add_cds(rec, species)

print(f"  RefSeq records processed (filtered to target genera).", file=sys.stderr)

# ── Parse MitoFinder GenBank files (selected species only) ───────────────────
# Include: all Ardea species, Bubulcus, Butorides, Ardeola, and Cochlearius (outgroup)
# Use first available specimen per species (except Ardea_insignis which can have both RefSeq and ONT)
# seen_species already populated from RefSeq - will skip duplicates

MITO_WHITELIST_PATTERNS = [
    "Bubulcus_ibis",
    "Butorides_virescens",
    "Ardea_herodias",
    "Ardea_insignis",  # This is the exception - can have multiple specimens
    "Cochlearius_cochlearius",
]

for species_dir in sorted(glob.glob(os.path.join(mitofinder_dir, "*/"))):
    species = os.path.basename(species_dir.rstrip("/"))
    print(species)
    # Filter by whitelist - check if species starts with any whitelist pattern
    if not any(species.startswith(pattern) for pattern in MITO_WHITELIST_PATTERNS):
        continue
    # For non-Ardea_insignis species, skip if we've already seen this base species
    base_species = species.split("_GCA")[0].split("_ONT")[0]
    if base_species not in ["Ardea_insignis"]:
        if base_species in seen_species:
            continue
        seen_species.add(base_species)
    # Find all .gb files under Final_Results (handle multiple path patterns)
    gb_files = glob.glob(
        os.path.join(species_dir, "*_MitoFinder_mitfi_Final_Results", "*.gb")
    )
    if not gb_files:
        # Try alternate pattern for Ardea_herodias_Aher1 (double nested)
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

MITO_SCRIPT="${WD}/shell/qsub_mito_partitioned_phylogeny_subset.sh"
cat > "${MITO_SCRIPT}" << QSUB
#!/bin/bash
#PBS -N MitoPartPhylogenySubset
#PBS -o ${LOGS}/mito_partitioned_phylogeny_subset.log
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
rm -f mito_partitioned_subset.ckp.gz mito_partitioned_subset.model.gz

iqtree \
    -s "${CONCAT}" \
    -p "${PARTITION}" \
    -m MFP+MERGE \
    -bb 1000 \
    -T ${THREADS} \
    --prefix mito_partitioned_subset

if [ ! -f "${RESULTS}/trees/mito_partitioned_subset.treefile" ]; then
    echo "ERROR: IQ-TREE did not produce a treefile." >&2
    exit 1
fi

echo "  Tree: ${RESULTS}/trees/mito_partitioned_subset.treefile"

###############################################################################
# Step D: Plot with ggtree in R
###############################################################################

echo "=== Plotting with ggtree ==="

PLOT_SCRIPT="${WD}/shell/plot_mito_subset.R"
Rscript "${PLOT_SCRIPT}" "${RESULTS}/trees/mito_partitioned_subset.treefile" "${RESULTS}/plots"

echo "==================================================================="
echo "Gene-partitioned mito phylogeny (subset) complete."
echo "  Gene alignments: ${RESULTS}/alignments/"
echo "  Concat + parts:  ${RESULTS}/alignments/concat_mito_aln.fasta"
echo "                   ${RESULTS}/alignments/partitions.txt"
echo "  Tree:            ${RESULTS}/trees/mito_partitioned_subset.treefile"
echo "  Plots:           ${RESULTS}/plots/"
echo "==================================================================="
QSUB

JOBID=$(qsub "${MITO_SCRIPT}")
echo ">>> Submitted gene-partitioned mito phylogeny (subset) job: ${JOBID}"
echo "    Monitor: qstat -u \$USER"
echo "    Log:     ${LOGS}/mito_partitioned_phylogeny_subset.log"
echo "    Results: ${RESULTS}/"