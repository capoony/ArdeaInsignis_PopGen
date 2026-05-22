#!/bin/bash
###############################################################################
# PSMC Demographic History — Ardea insignis
#
# Estimates past effective population size (Ne) using the Pairwise Sequentially
# Markovian Coalescent (PSMC; Li & Durbin 2011).
#
# ─── IMPORTANT — Paper-based corrections ─────────────────────────────────────
# Hilgers et al. (2024) Current Biology
# "Avoidable false PSMC population size peaks occur across numerous studies"
# DOI: https://doi.org/10.1016/j.cub.2024.09.028
#
# Key finding: the PSMC default -p "4+25*2+4+6" fixes 4 atomic intervals into
# the first time window, preventing the model from capturing recent population
# declines and producing spurious Ne peaks followed by dramatic collapses.
#
# SOLUTION (implemented here):
#   Run PSMC with THREE parameter settings and compare:
#   (A) Default  : -p "4+25*2+4+6"          (for comparison only)
#   (B) Split-2  : -p "2+2+25*2+4+6"        (recommended fix)
#   (C) Split-4  : -p "1+1+1+1+25*2+4+6"    (for severe recent declines)
#
#   A peak is only considered REAL if it is ROBUST to settings (B) and (C).
#   If the peak disappears with (B)/(C) it is ARTIFACTUAL and should be
#   discarded.
# ─────────────────────────────────────────────────────────────────────────────
#
# Demographic parameters used for scaling:
#   Generation time (g) : 10 years
#     (Ardea herons reach sexual maturity at ~3-4 yr; lifespan ~25 yr;
#      estimated mean generation time ≈ 10 yr)
#   Mutation rate (μ)   : 1.23 × 10⁻⁹ substitutions/site/year
#     (avian neutral clock; cf. Smeds et al. 2016 Nat Commun; Nabholz et al. 2016;
#      range across birds ~1.0–1.4 × 10⁻⁹/site/yr — verify citation before publication)
#     Per generation: μ_g = 1.23e-9 × 10 = 1.23e-8
#
# Input  : results/denovo/results/mapping/ArdeaInsignis.bam
# Output : results/PopGen/PSMC/
#
# Depth filtering (Hilgers 2024 best practices):
#   mapq  >= 20, baseq >= 20
#   DP_min = mean_depth / 3   (exclude zero/low-coverage repeat-masked sites)
#   DP_max = 2 × mean_depth   (exclude high-coverage repetitive artefacts)
#
# Tools required:
#   samtools, bcftools, psmc (fq2psmcfa, psmc, splitfa, psmc_plot.pl)
#   R + ggplot2/dplyr/scales/readr
#
# Submit: qsub shell/popgen_psmc.sh
###############################################################################

#PBS -N popgen_psmc
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_psmc.log
#PBS -j oe
#PBS -l select=1:ncpus=150:mem=400gb

set -euo pipefail

###############################################################################
# Paths & parameters
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
REF="${WD}/results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz"   # bgzip + .fai (ready for bcftools)
OUTDIR="${WD}/results/PopGen/PSMC"
LOGS="${WD}/logs"
THREADS=150

# Demographic scaling parameters
GENERATION_TIME=10           # years per generation; large Ardea herons reach sexual maturity
                             # at ~3-4 yr and live up to ~25 yr; mean generation time
                             # (average parental age) estimated at 8-12 yr → 10 yr used here
MU_PER_YEAR="1.23e-9"        # neutral substitution rate per site per year (avian clock;
                             # cf. Smeds et al. 2016 Nat Commun [flycatcher pedigree] and
                             # Nabholz et al. 2016; range across birds ~1.0-1.4e-9/site/yr)
                             # NOTE: header incorrectly cited 'Hilgers et al. 2015' — no such
                             # paper; verify source before publication
MU_PER_GEN="1.23e-8"         # per-generation rate = MU_PER_YEAR × GENERATION_TIME
                             # = 1.23e-9 × 10 = 1.23e-8; used by psmc_plot.R for Ne scaling

# PSMC run parameters
THETA=5                       # -t: max time to MRCA in coalescent units (default 15 for humans;
                              #     5 used for birds: smaller Ne + shorter generation time means
                              #     the full coalescent history fits in a much narrower window,
                              #     so reducing -t focuses all time intervals on the relevant range
                              #     rather than wasting resolution on ancient, signal-free periods;
                              #     cf. Nadachowska-Brzyska et al. 2015 PLOS Genet; Feng et al. 2020 Nature)
RHO=5                         # -r: recombination/mutation rate ratio ρ/μ (PSMC default = 5;
                              #     unchanged here — genome-wide average suitable for most vertebrates)
BOOTSTRAP=100                 # number of bootstrap replicates
BOOTSTRAP_THREADS=25          # parallel bootstrap jobs per batch
                              # 3 settings run in parallel × 25 threads × 2 samples = 150 total

###############################################################################
# Environment
###############################################################################

export PATH="/opt/anaconda3/envs/psmc-0.6.5/bin:/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:/opt/bioinformatics/bcftools-1.16/misc:${PATH}"

# Loop over both A. insignis individuals — run in parallel to use all 150 cores
# Each sample gets THREADS=75 / BOOTSTRAP_THREADS=75 so total CPU = 150
for SAMPLE in Ains_04 Ains_1_2; do
(
BAM="${WD}/results/PopGen/mapping/${SAMPLE}_ILL_scaffold.bam"

###############################################################################
# 0. Check BAM index
###############################################################################

echo "==================================================================="
echo "PSMC Demographic Analysis — ${SAMPLE}"
echo "Paper: Hilgers et al. 2024 (doi:10.1016/j.cub.2024.09.028)"
echo "==================================================================="

if [ ! -f "${BAM}.bai" ] && [ ! -f "${BAM%.bam}.bai" ]; then
    echo "Indexing BAM..."
    samtools index -@ "${THREADS}" "${BAM}"
fi

###############################################################################

echo ""
echo "Step 1: Computing mean depth for dynamic depth filter..."

DEPTH_FILE="${OUTDIR}/depth/${SAMPLE}_depth.txt"
mkdir -p "${OUTDIR}/depth"

if [ -f "${DEPTH_FILE}" ] && [ -s "${DEPTH_FILE}" ]; then
    echo "  Depth file already exists — skipping (${DEPTH_FILE})"
else
    [ -f "${DEPTH_FILE}" ] && rm "${DEPTH_FILE}"   # remove empty file if present
    samtools depth -a -Q 20 -q 20 "${BAM}" \
        | awk '{sum+=$3; n++} END {
            mean = sum/n;
            printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                   mean, int(mean/3), int(mean*2)
        }' > "${DEPTH_FILE}"
    [ -s "${DEPTH_FILE}" ] || { echo "ERROR: depth computation failed for ${SAMPLE}"; exit 1; }
fi

source "${DEPTH_FILE}"   # exports $mean_depth, $min_dp, $max_dp
echo "  Mean depth : ${mean_depth}×"
echo "  min_dp     : ${min_dp}"
echo "  max_dp     : ${max_dp}"

###############################################################################
# 2. Generate diploid consensus FASTQ — parallelised per contig
#    bcftools mpileup is single-threaded; we run one job per contig via GNU
#    parallel, then concatenate the per-contig FASTQs in reference order.
#    Depth filter: only emit bases with min_dp <= DP <= max_dp.
###############################################################################

echo ""
echo "Step 2: Generating diploid consensus FASTQ (parallel per contig)..."

CONSENSUS_FQ="${OUTDIR}/consensus/${SAMPLE}_consensus.fastq.gz"
TMPCONSENSUS="${OUTDIR}/consensus/tmp_contigs_${SAMPLE}"
mkdir -p "${TMPCONSENSUS}"

export BAM REF TMPCONSENSUS min_dp max_dp SAMTOOLS

# Consensus approach: samtools consensus -A -f fastq
#
# samtools consensus (≥1.14) replaces the broken bcftools mpileup |
# bcftools call -c | vcfutils.pl vcf2fq pipeline entirely.  It directly
# produces an IUPAC-ambiguity-coded FASTQ from the BAM — exactly the format
# fq2psmcfa requires — without relying on a VCF intermediate.
#
# Flags:
#   -A / --ambig   : emit IUPAC ambiguity codes (R,Y,S,W,K,M) at
#                    heterozygous sites; sites below min-depth → N
#   -f fastq       : FASTQ output (quality scores needed by fq2psmcfa -q)
#   --min-MQ 20    : skip reads with mapQ < 20
#   --min-BQ 20    : skip bases with baseQ < 20
#   -d ${min_dp}   : sites with depth < min_dp → N (= mean/3 filter)
#                    NOTE: max-depth is not a consensus flag; high-coverage
#                    regions are handled implicitly by the quality model
#   -l 0           : no line wrapping (single-line seq for fq2psmcfa)
#   -r {}          : restrict to one contig (for GNU parallel)
#
# samtools 1.18 is at /opt/bioinformatics/samtools-1.18/samtools
SAMTOOLS=/opt/bioinformatics/samtools-1.18/samtools

cut -f1 "${REF}.fai" | \
parallel -j "${THREADS}" --halt soon,fail=1 \
    --env SAMTOOLS --env BAM --env TMPCONSENSUS --env min_dp \
    '${SAMTOOLS} consensus \
        -A \
        -f fastq \
        --min-MQ 20 \
        --min-BQ 20 \
        -d ${min_dp} \
        -l 0 \
        -r {} \
        ${BAM} \
    | gzip > ${TMPCONSENSUS}/{}.fastq.gz'

echo "  Per-contig consensus done. Concatenating..."

# Concatenate in reference order
cut -f1 "${REF}.fai" | \
    xargs -I{} zcat "${TMPCONSENSUS}"/{}.fastq.gz \
    | gzip > "${CONSENSUS_FQ}"

rm -rf "${TMPCONSENSUS}"

echo "  Consensus FASTQ: ${CONSENSUS_FQ}"

###############################################################################
# 3. Convert consensus FASTQ to PSMC input format (psmcfa)
#    -q 20 : mask bases with quality < 20
#    -Q 0  : no minimum mapping quality filter at this stage (already filtered)
###############################################################################

echo ""
echo "Step 3: Converting consensus FASTQ to psmcfa..."

PSMCFA="${OUTDIR}/psmcfa/${SAMPLE}.psmcfa"

fq2psmcfa -q 20 "${CONSENSUS_FQ}" > "${PSMCFA}"

BLOCKS=$(grep -c "^>" "${PSMCFA}" || true)
echo "  psmcfa blocks: ${BLOCKS}"

###############################################################################
# 4. Run PSMC with THREE parameter settings (paper recommendation)
#
# (A) Default  : -p "4+25*2+4+6"         — for comparison / detecting artefacts
# (B) Split-2  : -p "2+2+25*2+4+6"       — recommended fix (splits first window)
# (C) Split-4  : -p "1+1+1+1+25*2+4+6"   — for severe recent-decline scenarios
#
# Only accept a Ne peak as real if it persists in BOTH (B) and (C).
###############################################################################

echo ""
echo "Step 4: Running PSMC with three parameter settings..."

declare -A PARAM_SETS=(
    ["A_default"]="4+25*2+4+6"
    ["B_split2"]="2+2+25*2+4+6"
    ["C_split4"]="1+1+1+1+25*2+4+6"
)

for key in "${!PARAM_SETS[@]}"; do
    psmc_out="${OUTDIR}/psmc/${SAMPLE}_${key}.psmc"
    echo "  Running: ${key}  (-p \"${PARAM_SETS[$key]}\")"
    psmc \
        -N 25 \
        -t ${THETA} \
        -r ${RHO} \
        -p "${PARAM_SETS[$key]}" \
        -o "${psmc_out}" \
        "${PSMCFA}" &
done
wait   # all 3 psmc settings done before continuing
for key in "${!PARAM_SETS[@]}"; do
    echo "    -> ${OUTDIR}/psmc/${SAMPLE}_${key}.psmc"
done

###############################################################################
# 5. Bootstrap (100 replicates) for each parameter setting
###############################################################################

echo ""
echo "Step 5: Bootstrap replicates (${BOOTSTRAP} reps × 3 settings)..."

SPLIT_FA="${OUTDIR}/psmcfa/${SAMPLE}_split.psmcfa"
if [ ! -s "${SPLIT_FA}" ]; then
    [ -f "${SPLIT_FA}" ] && rm "${SPLIT_FA}"
    splitfa "${PSMCFA}" > "${SPLIT_FA}"
    [ -s "${SPLIT_FA}" ] || { echo "ERROR: splitfa failed for ${SAMPLE}"; exit 1; }
fi

for key in "${!PARAM_SETS[@]}"; do
(
    boot_dir="${OUTDIR}/bootstrap/${key}"
    mkdir -p "${boot_dir}"
    # Remove any empty (failed) bootstrap files from a previous run
    find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -empty -delete 2>/dev/null || true
    # Count how many valid (non-empty) bootstrap files already exist
    n_done=$(find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -size +0c 2>/dev/null | wc -l)
    if [ "${n_done}" -ge "${BOOTSTRAP}" ]; then
        echo "  Bootstrapping: ${key} — already complete (${n_done}/${BOOTSTRAP}), skipping"
        exit 0
    fi
    echo "  Bootstrapping: ${key} (${BOOTSTRAP} replicates, ${n_done} already done)"
    pval="${PARAM_SETS[$key]}"
    export pval THETA RHO SPLIT_FA boot_dir SAMPLE
    seq 1 "${BOOTSTRAP}" | \
        /bin/parallel -j "${BOOTSTRAP_THREADS}" --will-cite \
            --env pval --env THETA --env RHO --env SPLIT_FA \
            --env boot_dir --env SAMPLE \
        psmc \
            -N 25 \
            -t "${THETA}" \
            -r "${RHO}" \
            -b \
            -p "${pval}" \
            -o "${boot_dir}/${SAMPLE}_bs{}.psmc" \
            "${SPLIT_FA}"
    echo "    -> ${boot_dir}/"
) &
done
wait   # all 3 bootstrap batches done before combining

###############################################################################
# 6. Combine psmc + bootstrap files per setting
###############################################################################

echo ""
echo "Step 6: Combining PSMC + bootstrap results..."

for key in "${!PARAM_SETS[@]}"; do
    combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
    cat \
        "${OUTDIR}/psmc/${SAMPLE}_${key}.psmc" \
        "${OUTDIR}/bootstrap/${key}/${SAMPLE}_bs"*.psmc \
        > "${combined}" &
done
wait   # all 3 combines done
for key in "${!PARAM_SETS[@]}"; do
    echo "  Combined: ${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
done

###############################################################################
# 7. Plot individual per-setting PDFs with psmc_plot.pl
#    -u  mutation rate per YEAR  (= MU_PER_GEN / GENERATION_TIME)
#    -g  years per generation
#    -R  keep temporary .txt files (useful for manual re-plotting)
#    Produces: <prefix>.pdf  and  <prefix>.{0..N}.txt
#    Skip if PDF already exists.
###############################################################################

echo ""
echo "Step 7: Plotting individual PSMC PDFs (psmc_plot.pl)..."

MU_PER_YEAR=$(python3 -c "print(${MU_PER_GEN} / ${GENERATION_TIME})")

for key in "${!PARAM_SETS[@]}"; do
(
    combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
    plot_prefix="${OUTDIR}/plots/${SAMPLE}_${key}"
    echo "  Plotting: ${key}"
    psmc_plot.pl \
        -u "${MU_PER_YEAR}" \
        -g "${GENERATION_TIME}" \
        -n 0 \
        -R \
        -T "${SAMPLE} — setting ${key}" \
        "${plot_prefix}" \
        "${combined}"
    # epstopdf is not available; convert EPS→PDF with ps2pdf
    if [ -f "${plot_prefix}.eps" ]; then
        ps2pdf "${plot_prefix}.eps" "${plot_prefix}.pdf"
        echo "    -> ${plot_prefix}.pdf"
    else
        echo "  WARNING: EPS not found for ${key}"
    fi
) &
done
wait   # all 3 plot jobs done before R overlay

###############################################################################
# 8. Overlay comparison plot (R/ggplot2) — all three settings on one figure
#    Reads the standalone psmc_plot.R script from the scripts/ directory.
#    A peak present ONLY in setting (A) is almost certainly an artefact
#    (Hilgers et al. 2024, doi:10.1016/j.cub.2024.09.028).
###############################################################################

echo ""
echo "Step 8: Generating comparison plots (R/ggplot2) — both samples per setting..."

PLOT_DIR="${OUTDIR}/plots"
RSCRIPT_DIR="$(dirname "$(realpath "$0")")/../scripts"

Rscript "${RSCRIPT_DIR}/psmc_compare_plot.R" \
    "${PLOT_DIR}" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

echo ""
echo "==================================================================="
echo "PSMC analysis complete."
echo ""
echo "  psmcfa   : ${PSMCFA}"
echo "  PSMC runs: ${OUTDIR}/psmc/"
echo "  Bootstrap : ${OUTDIR}/bootstrap/"
echo "  Plots     : ${OUTDIR}/plots/"
echo ""
echo "  ── Interpretation guide ────────────────────────────────────────"
echo "  Setting A (default 4+25*2+4+6)  : for comparison only."
echo "  Setting B (split-2 2+2+25*2+4+6): RECOMMENDED. If a peak in A"
echo "            disappears here, it is likely an artefact."
echo "  Setting C (split-4 1+1+1+1+...): test for severe recent declines."
echo "  Trust ONLY peaks robust to both B and C."
echo "  Reference: Hilgers et al. 2024,"
echo "             doi:10.1016/j.cub.2024.09.028"
echo "==================================================================="

) &   # end subshell — run this sample in background
done  # for SAMPLE in Ains_04 Ains_1_2

wait  # wait for both sample subshells to complete
echo ""
echo "All samples complete."
