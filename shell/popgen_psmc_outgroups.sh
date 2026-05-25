#!/bin/bash
###############################################################################
# PSMC Demographic History — Outgroup species (A. herodias + A. cinerea)
#
# Mirrors popgen_psmc.sh but runs on the four outgroup samples mapped
# against the Ardea cinerea reference (GCA_982553185.1).
# Using a congeneric reference avoids heterozygosity suppression caused by
# reference bias when mapping to the heterologous A. insignis assembly.
#
# Samples (current run set):
#   Aher_1  — Ardea herodias  SRR18034035  (Illumina NovaSeq)
#   Aher_2  — Ardea herodias  SRR18034036  (Illumina NovaSeq)
#
# Three PSMC parameter settings (Hilgers et al. 2024 artefact correction):
#   (A) Default  : -p "4+25*2+4+6"
#   (B) Split-2  : -p "2+2+25*2+4+6"
#   (C) Split-4  : -p "1+1+1+1+25*2+4+6"
#
# Demographic parameters:
#   Generation time (g) : 10 years  (large Ardea herons)
#   Mutation rate (μ)   : 1.23 × 10⁻⁹ subst/site/year (avian neutral clock)
#   Per-gen rate        : μ_g = 1.23 × 10⁻⁸
#
# Input  : results/PopGen/mapping/<SAMPLE>_ILL_scaffold.bam
# Output : results/PopGen/PSMC_outgroups/
#
# Submit: qsub shell/popgen_psmc_outgroups.sh
###############################################################################

#PBS -N popgen_psmc_outgroups
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_psmc_outgroups.log
#PBS -j oe
#PBS -l select=1:ncpus=100:mem=400gb

set -euo pipefail

###############################################################################
# Paths & parameters
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
MAPDIR="${WD}/results/PopGen/PSMC_outgroups/mapping"
REF="${MAPDIR}/Ardea_cinerea_GCA_982553185.1.bgz.fa.gz"
OUTDIR="${WD}/results/PopGen/PSMC_outgroups"
LOGS="${WD}/logs"
THREADS=100          # total CPUs requested; 2 samples × 25 threads each
SAMPLE_THREADS=25    # threads per sample (2 samples run in parallel)
BOOTSTRAP=100
BOOTSTRAP_THREADS=25 # parallel bootstrap jobs per setting

GENERATION_TIME=10
MU_PER_GEN="1.23e-8"

THETA=5
RHO=5

###############################################################################
# Environment
###############################################################################

export PATH="/opt/anaconda3/envs/psmc-0.6.5/bin:/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:/opt/bioinformatics/bcftools-1.16/misc:${PATH}"
SAMTOOLS=/opt/bioinformatics/samtools-1.18/samtools

mkdir -p "${OUTDIR}"/{depth,consensus,psmcfa,psmc,bootstrap,plots}

###############################################################################
# Process selected outgroup samples in parallel (each in a subshell)
###############################################################################

for SAMPLE in Aher_1 Aher_2; do
(
BAM="${MAPDIR}/${SAMPLE}_ILL_Acin_ref.bam"

echo "==================================================================="
echo "PSMC Demographic Analysis — ${SAMPLE}"
echo "==================================================================="

if [ ! -f "${BAM}" ]; then
    echo "ERROR: BAM not found for ${SAMPLE}: ${BAM}"
    echo "  Run popgen_map_outgroups.sh first."
    exit 1
fi

if [ ! -f "${BAM}.bai" ]; then
    echo "Indexing BAM..."
    "${SAMTOOLS}" index -@ "${SAMPLE_THREADS}" "${BAM}"
fi

###############################################################################
# 1. Mean depth for dynamic depth filter
###############################################################################

echo ""
echo "Step 1: Computing mean depth for ${SAMPLE}..."

DEPTH_FILE="${OUTDIR}/depth/${SAMPLE}_depth.txt"

if [ -f "${DEPTH_FILE}" ] && [ -s "${DEPTH_FILE}" ]; then
    echo "  Depth file already exists — skipping"
else
    [ -f "${DEPTH_FILE}" ] && rm "${DEPTH_FILE}"
    "${SAMTOOLS}" depth -a -Q 20 -q 20 "${BAM}" \
        | awk '{sum+=$3; n++} END {
            mean = sum/n;
            printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                   mean, int(mean/3), int(mean*2)
        }' > "${DEPTH_FILE}"
    [ -s "${DEPTH_FILE}" ] || { echo "ERROR: depth computation failed for ${SAMPLE}"; exit 1; }
fi

source "${DEPTH_FILE}"
echo "  Mean depth : ${mean_depth}×"
echo "  min_dp     : ${min_dp}"
echo "  max_dp     : ${max_dp}"

###############################################################################
# 2. Diploid consensus FASTQ — parallel per contig
###############################################################################

echo ""
echo "Step 2: Generating diploid consensus FASTQ for ${SAMPLE}..."

CONSENSUS_FQ="${OUTDIR}/consensus/${SAMPLE}_consensus.fastq.gz"
TMPCONSENSUS="${OUTDIR}/consensus/tmp_contigs_${SAMPLE}"
mkdir -p "${TMPCONSENSUS}"

if [ -f "${CONSENSUS_FQ}" ] && [ -s "${CONSENSUS_FQ}" ]; then
    echo "  Consensus FASTQ already exists — skipping"
else

    export BAM REF TMPCONSENSUS min_dp SAMTOOLS

    cut -f1 "${REF}.fai" | \
    parallel -j "${SAMPLE_THREADS}" --halt soon,fail=1 \
        --env SAMTOOLS --env BAM --env TMPCONSENSUS --env min_dp \
        '"${SAMTOOLS}" consensus \
            -A \
            -f fastq \
            --min-MQ 20 \
            --min-BQ 20 \
            -d ${min_dp} \
            -l 0 \
            -r {} \
            ${BAM} \
        | gzip > ${TMPCONSENSUS}/{}.fastq.gz'

    echo "  Concatenating per-contig consensus..."
    cut -f1 "${REF}.fai" | \
        xargs -I{} zcat "${TMPCONSENSUS}"/{}.fastq.gz \
        | gzip > "${CONSENSUS_FQ}"

    rm -rf "${TMPCONSENSUS}"
fi

echo "  Consensus FASTQ: ${CONSENSUS_FQ}"

###############################################################################
# 3. Convert to psmcfa
###############################################################################

echo ""
echo "Step 3: Converting consensus FASTQ to psmcfa for ${SAMPLE}..."

PSMCFA="${OUTDIR}/psmcfa/${SAMPLE}.psmcfa"

if [ ! -s "${PSMCFA}" ]; then
    fq2psmcfa -q 20 "${CONSENSUS_FQ}" > "${PSMCFA}"
fi

BLOCKS=$(grep -c "^>" "${PSMCFA}" || true)
echo "  psmcfa blocks: ${BLOCKS}"

###############################################################################
# 4. PSMC with three parameter settings
###############################################################################

echo ""
echo "Step 4: Running PSMC (3 settings) for ${SAMPLE}..."

declare -A PARAM_SETS=(
    ["A_default"]="4+25*2+4+6"
    ["B_split2"]="2+2+25*2+4+6"
    ["C_split4"]="1+1+1+1+25*2+4+6"
)

for key in "${!PARAM_SETS[@]}"; do
    psmc_out="${OUTDIR}/psmc/${SAMPLE}_${key}.psmc"
    if [ ! -s "${psmc_out}" ]; then
        echo "  Running: ${key}  (-p \"${PARAM_SETS[$key]}\")"
        psmc \
            -N 25 \
            -t ${THETA} \
            -r ${RHO} \
            -p "${PARAM_SETS[$key]}" \
            -o "${psmc_out}" \
            "${PSMCFA}" &
    else
        echo "  Skipping (already done): ${key}"
    fi
done
wait

###############################################################################
# 5. Bootstrap (100 replicates × 3 settings)
###############################################################################

echo ""
echo "Step 5: Bootstrap replicates for ${SAMPLE}..."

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
    find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -empty -delete 2>/dev/null || true
    n_done=$(find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -size +0c 2>/dev/null | wc -l)
    if [ "${n_done}" -ge "${BOOTSTRAP}" ]; then
        echo "  Bootstrapping: ${key} — already complete (${n_done}/${BOOTSTRAP}), skipping"
        exit 0
    fi
    echo "  Bootstrapping: ${key} (${BOOTSTRAP} reps, ${n_done} already done)"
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
) &
done
wait

###############################################################################
# 6. Combine psmc + bootstrap files
###############################################################################

echo ""
echo "Step 6: Combining PSMC + bootstrap results for ${SAMPLE}..."

for key in "${!PARAM_SETS[@]}"; do
    combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
    cat \
        "${OUTDIR}/psmc/${SAMPLE}_${key}.psmc" \
        "${OUTDIR}/bootstrap/${key}/${SAMPLE}_bs"*.psmc \
        > "${combined}" &
done
wait

###############################################################################
# 7. Plot per-setting PDFs with psmc_plot.pl
###############################################################################

echo ""
echo "Step 7: Plotting individual PSMC PDFs for ${SAMPLE}..."

MU_PER_YEAR=$(python3 -c "print(${MU_PER_GEN} / ${GENERATION_TIME})")

for key in "${!PARAM_SETS[@]}"; do
(
    combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
    plot_prefix="${OUTDIR}/plots/${SAMPLE}_${key}"
    psmc_plot.pl \
        -u "${MU_PER_YEAR}" \
        -g "${GENERATION_TIME}" \
        -n 0 \
        -R \
        -T "${SAMPLE} — setting ${key}" \
        "${plot_prefix}" \
        "${combined}"
    if [ -f "${plot_prefix}.eps" ]; then
        ps2pdf "${plot_prefix}.eps" "${plot_prefix}.pdf"
    fi
) &
done
wait

echo ""
echo "  Done: ${SAMPLE}"
echo "  PSMC runs  : ${OUTDIR}/psmc/"
echo "  Bootstrap  : ${OUTDIR}/bootstrap/"
echo "  Plots      : ${OUTDIR}/plots/"

) &   # end sample subshell
done  # for SAMPLE

wait   # all 4 samples

###############################################################################
# 8. Species-level comparison plots (R/ggplot2)
###############################################################################

echo ""
echo "Step 8: Generating per-species comparison plots (R/ggplot2)..."

PLOT_DIR="${OUTDIR}/plots"
MU_PER_YEAR=$(python3 -c "print(${MU_PER_GEN} / ${GENERATION_TIME})")
RSCRIPT_DIR="$(dirname "$(realpath "$0")")/../scripts"

Rscript "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/scripts/psmc_outgroups_plot.R" \
    "${PLOT_DIR}" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

###############################################################################
# 9. All-species comparison plots (A. insignis + A. herodias + A. cinerea)
###############################################################################

echo ""
echo "Step 9: Generating all-species comparison plots (R/ggplot2)..."

AINS_PLOT_DIR="${WD}/results/PopGen/PSMC/plots"

Rscript "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/scripts/psmc_all_species_plot.R" \
    "${AINS_PLOT_DIR}" \
    "${PLOT_DIR}" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

echo ""
echo "==================================================================="
echo "Outgroup PSMC analyses complete."
echo "  Outputs : ${OUTDIR}/"
echo ""
echo "  ── Interpretation guide ────────────────────────────────────────"
echo "  Setting A (default 4+25*2+4+6)  : for comparison only."
echo "  Setting B (split-2 2+2+25*2+4+6): RECOMMENDED artefact check."
echo "  Setting C (split-4 1+1+1+1+...): test severe recent declines."
echo "  Trust ONLY peaks robust to both B and C."
echo "  Reference: Hilgers et al. 2024, doi:10.1016/j.cub.2024.09.028"
echo "==================================================================="
