#!/bin/bash
###############################################################################
# Scaffolding & synteny pipeline for Ardea insignis
#
# Steps:
#   1. RagTag scaffold against Egretta eulophotes
#   2. minimap2 alignment → samtools sort/index
#   3. SyRI synteny & rearrangement calling
#   4. plotsr visualisation
#   5. PAF dotplot (R / ggplot2)
#
# Submit: qsub shell/scaffolding.sh
###############################################################################

#PBS -N scaffolding
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/scaffolding.log
#PBS -j oe
#PBS -l select=1:ncpus=200:mem=200gb

set -euo pipefail

# ── Variables ─────────────────────────────────────────────────────────────────

OUT="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/denovo"
DATA="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/data"
SCRIPTS="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/scripts"
ECMSD_R="/media/inter/pipelines/ECMSD/scripts/conda_env/bin/Rscript"

ASSEMBLY_GZ="${OUT}/output/ArdeaInsignis_ONT_ILL.fa.gz"
ASSEMBLY="${OUT}/output/ArdeaInsignis_ONT_ILL.fa"

SCAFF_REF="${DATA}/Egretta_eulophotes/Egretta_eulophotes.fna.gz"

SCAFF_OUT="${OUT}/results/scaffolding/ragtag"
SYRI_OUT="${OUT}/results/scaffolding/syri"
PLOT_OUT="${OUT}/results/scaffolding/plotsr"

ENV="/media/inter/mkapun/projects/ArdeaInsignis_PopGen/scripts/envs/scaffolding"
THREADS=200

# ragtag.py calls sub-scripts by name → env bin must be in PATH
export PATH="${ENV}/bin:${PATH}"

# ── Section 7: RagTag scaffolding ─────────────────────────────────────────────

echo "[7] RagTag: scaffolding against Egretta eulophotes"
mkdir -p "${SCAFF_OUT}"

# Decompress assembly — ragtag/pysam cannot read gzip, only bgzip or plain FASTA
echo "[7] Decompressing assembly..."
pigz -dkc "${ASSEMBLY_GZ}" > "${ASSEMBLY}"

# Remove stale PAF to force fresh minimap2 alignment
rm -f "${SCAFF_OUT}/ragtag.scaffold.asm.paf"

ragtag.py scaffold \
    "${SCAFF_REF}" \
    "${ASSEMBLY}" \
    -o "${SCAFF_OUT}" \
    -t ${THREADS} \
    -u                  # append unplaced contigs to output

SCAFFOLDED="${SCAFF_OUT}/ragtag.scaffold.fasta"

# Clean up temporary uncompressed assembly
rm -f "${ASSEMBLY}"

echo "[7] Done. Stats:"
cat "${SCAFF_OUT}/ragtag.scaffold.stats"

# ── Section 8: PAF dotplot (RagTag alignment) ──────────────────────────────────

echo "[8] Generating PAF synteny dotplot"

${ECMSD_R} \
    "${SCRIPTS}/plot_paf_synteny.R" \
    "${SCAFF_OUT}/ragtag.scaffold.asm.paf" \
    "${SCAFF_OUT}/ragtag_synteny_dotplot.pdf" \
    2>&1 | grep -v "Fontconfig error"

echo "[8] Done. PDF: ${SCAFF_OUT}/ragtag_synteny_dotplot.pdf"

# ── Section 8b: Dotplot of scaffolded assembly vs reference ───────────────────
# Aligns chromosome-scale scaffolds (not raw contigs) against Egretta reference
# Uses a dedicated PAF output from minimap2 (cleaner than the ragtag contig PAF)

echo "[8b] Generating scaffolded-assembly dotplot (scaffold-level vs reference)"

SCAFF_PAF="${SCAFF_OUT}/ragtag.scaffold.vs.ref.paf"
SCAFF_DOT="${SCAFF_OUT}/ragtag_scaffold_dotplot.pdf"
SCAFF_REF="${DATA}/Egretta_eulophotes/Egretta_eulophotes.fna.gz"

minimap2 \
    -x asm5 \
    --secondary=no \
    -t ${THREADS} \
    "${SCAFF_REF}" \
    "${SCAFFOLDED}" \
    > "${SCAFF_PAF}"

${ECMSD_R} \
    "${SCRIPTS}/plot_paf_synteny.R" \
    "${SCAFF_PAF}" \
    "${SCAFF_DOT}" \
    2>&1 | grep -v "Fontconfig error"

echo "[8b] Done. PDF: ${SCAFF_DOT}"
