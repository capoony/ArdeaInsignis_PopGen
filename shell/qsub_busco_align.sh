#!/bin/bash
#PBS -N BUSCO_align_Ardeidae
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/BUSCO_align.log
#PBS -j oe
#PBS -l select=1:ncpus=200:mem=50gb

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate mafft-7.487

align_gene() {
    gene=$1
    gene_fasta="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/gene_sequences/${gene}.fasta"
    alignment="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/alignments/${gene}_aln.fasta"

    [ -f "${gene_fasta}" ] || return
    num_seqs=$(grep -c "^>" "${gene_fasta}" || true)
    [ "${num_seqs}" -ge 4 ] || return

    mafft --auto --quiet "${gene_fasta}" > "${alignment}" 2>/dev/null
    echo "  aligned: ${gene} (${num_seqs} seqs)"
}
export -f align_gene
export RESULTS

echo "=== Aligning genes with MAFFT ==="
cat "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/universal_genes.txt" |     /bin/parallel -j 200 --will-cite align_gene {}

NUM_ALIGNMENTS=$(ls "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/alignments/"*.fasta 2>/dev/null | wc -l)
echo "Generated ${NUM_ALIGNMENTS} alignments."

###############################################################################
# Build individual gene trees with IQ-TREE
###############################################################################

conda activate iq-tree-3.0.1

build_tree() {
    gene=$1
    alignment="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/alignments/${gene}_aln.fasta"
    [ -f "${alignment}" ] || return

    gene_dir="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/gene_trees/${gene}"
    mkdir -p "${gene_dir}"
    cd "${gene_dir}"

    iqtree -s "${alignment}" -m MFP -bb 1000 -T 1         --prefix "${gene}" > /dev/null 2>&1

    treefile="${gene_dir}/${gene}.treefile"
    if [ -f "${treefile}" ]; then
        cp "${treefile}" "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/${gene}.tree"
        echo "  tree built: ${gene}"
    fi
}
export -f build_tree
export RESULTS

echo "=== Building gene trees with IQ-TREE ==="
cat "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/universal_genes.txt" |     /bin/parallel -j 200 --will-cite build_tree {}

NUM_TREES=$(ls "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/"*.tree 2>/dev/null | wc -l)
echo "Generated ${NUM_TREES} gene trees."

###############################################################################
# Build species tree with ASTRAL
###############################################################################

echo "=== Building species tree with ASTRAL ==="
cat "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/"*.tree > "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/all_gene_trees.trees"

module load Phylogeny/Astral-5.7.7

java -jar "/opt/bioinformatics/Astral-5.7.7/Astral/astral.5.7.7.jar"     -i "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/all_gene_trees.trees"     -o "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/species_tree.tre"     2> "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/astral.log"

if [ -f "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/species_tree.tre" ]; then
    echo "✓ Species tree built successfully"
    cat "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/species_tree.tre"
else
    echo "✗ ERROR: ASTRAL failed — see /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/astral.log"
    exit 1
fi

echo "==================================================================="
echo "Summary"
echo "==================================================================="
echo "Species:           ${NUM_SPECIES:-?}"
echo "Universal genes:   ${NUM_GENES:-?}"
echo "Alignments:        ${NUM_ALIGNMENTS:-?}"
echo "Gene trees:        ${NUM_TREES:-?}"
echo "Species tree:      /media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/phylogeny/BUSCO/astral/species_tree.tre"
echo "==================================================================="
