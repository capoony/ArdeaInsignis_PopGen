#!/usr/bin/env bash
set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
PSMC_DIR="${WD}/results/PopGen/PSMC/psmc"
PLOT_DIR="${WD}/results/PopGen/PSMC/plots"
PSMC_PLOT="/opt/anaconda3/envs/psmc-0.6.5/bin/psmc_plot.pl"
MU_PER_YEAR="1.23e-9"
GEN_TIME=10

mkdir -p "${PLOT_DIR}"

# Step 1: generate scaled .txt files from the 3 main Ains_04 PSMC runs
for key in A_default B_split2 C_split4; do
    echo "psmc_plot.pl -> ${key}..."
    "${PSMC_PLOT}" \
        -u "${MU_PER_YEAR}" \
        -g "${GEN_TIME}" \
        -n 0 \
        -R \
        "${PLOT_DIR}/Ains_04_${key}" \
        "${PSMC_DIR}/Ains_04_${key}.psmc"
done

echo "Txt files created:"
ls "${PLOT_DIR}"/Ains_04_*.0.txt

# Step 2: run R overlay plot (no bootstrap — that's fine, it just skips the CI)
Rscript "${WD}/scripts/psmc_plot.R" \
    "${PSMC_DIR}" \
    "${WD}/results/PopGen/PSMC/bootstrap" \
    "${PLOT_DIR}" \
    "Ains_04" \
    "1.23e-8" \
    "${GEN_TIME}"

echo ""
echo "Output:"
ls -lh "${PLOT_DIR}"/Ains_04_PSMC_comparison.*
