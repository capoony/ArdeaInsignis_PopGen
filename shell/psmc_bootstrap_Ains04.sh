#!/bin/bash
###############################################################################
# Re-run PSMC bootstraps for Ains_04 only
# Root cause: Ains_04_split.psmcfa was 0 bytes in previous run,
#             causing all 100 bootstrap psmc outputs to be empty.
# This script runs Steps 5-8 for Ains_04 only.
###############################################################################

#PBS -N psmc_bs_Ains04
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/psmc_bs_Ains04.log
#PBS -j oe
#PBS -l select=1:ncpus=200:mem=200gb

set -euo pipefail

export PATH="/opt/anaconda3/envs/psmc-0.6.5/bin:/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:/opt/bioinformatics/bcftools-1.16/misc:${PATH}"

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
OUTDIR="${WD}/results/PopGen/PSMC"
SAMPLE="Ains_04"
BOOTSTRAP=100
BOOTSTRAP_THREADS=66
GENERATION_TIME=10
MU_PER_GEN="1.23e-8"
THETA=5
RHO=5

declare -A PARAM_SETS=(
    ["A_default"]="4+25*2+4+6"
    ["B_split2"]="2+2+25*2+4+6"
    ["C_split4"]="1+1+1+1+25*2+4+6"
)

PSMCFA="${OUTDIR}/psmcfa/${SAMPLE}.psmcfa"

###############################################################################
# Step 5: Bootstrap
###############################################################################

echo "Step 5: Bootstrap replicates for ${SAMPLE}..."

SPLIT_FA="${OUTDIR}/psmcfa/${SAMPLE}_split.psmcfa"
if [ ! -s "${SPLIT_FA}" ]; then
    [ -f "${SPLIT_FA}" ] && rm "${SPLIT_FA}"
    splitfa "${PSMCFA}" > "${SPLIT_FA}"
    [ -s "${SPLIT_FA}" ] || { echo "ERROR: splitfa failed"; exit 1; }
fi
echo "  splitfa OK: $(ls -lh ${SPLIT_FA})"

for key in "${!PARAM_SETS[@]}"; do
(
    boot_dir="${OUTDIR}/bootstrap/${key}"
    mkdir -p "${boot_dir}"
    find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -empty -delete 2>/dev/null || true
    n_done=$(find "${boot_dir}" -name "${SAMPLE}_bs*.psmc" -size +0c 2>/dev/null | wc -l)
    if [ "${n_done}" -ge "${BOOTSTRAP}" ]; then
        echo "  ${key}: already complete (${n_done}/${BOOTSTRAP}), skipping"
        exit 0
    fi
    echo "  ${key}: running ${BOOTSTRAP} replicates (${n_done} already done)"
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
    echo "  ${key}: done -> ${boot_dir}/"
) &
done
wait
echo "All bootstrap batches done."

###############################################################################
# Step 6: Combine psmc + bootstrap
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
echo "  Combined files updated."

###############################################################################
# Step 7: Re-plot with psmc_plot.pl -R (generates .txt files for R)
###############################################################################

echo ""
echo "Step 7: Re-plotting with psmc_plot.pl..."

MU_PER_YEAR=$(python3 -c "print(${MU_PER_GEN} / ${GENERATION_TIME})")

for key in "${!PARAM_SETS[@]}"; do
(
    combined="${OUTDIR}/psmc/${SAMPLE}_${key}_combined.psmc"
    plot_prefix="${OUTDIR}/plots/${SAMPLE}_${key}"
    # Remove old .txt files so -R writes fresh ones
    rm -f "${plot_prefix}".*.txt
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
        echo "  ${key} -> ${plot_prefix}.pdf"
    fi
) &
done
wait
echo "  Plots updated."

###############################################################################
# Step 8: R comparison plots
###############################################################################

echo ""
echo "Step 8: Generating R comparison plots..."

PLOT_DIR="${OUTDIR}/plots"
RSCRIPT_DIR="$(dirname "$(realpath "$0")")/../scripts"

Rscript "${RSCRIPT_DIR}/psmc_compare_plot.R" \
    "${PLOT_DIR}" \
    "${MU_PER_GEN}" \
    "${GENERATION_TIME}"

echo ""
echo "=== Ains_04 bootstrap re-run complete ==="
echo "  Bootstrap .txt files: ${OUTDIR}/plots/${SAMPLE}_*.txt"
echo "  Comparison plots:     ${OUTDIR}/plots/PSMC_compare_*.pdf/png"
