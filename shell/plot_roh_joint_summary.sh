#!/bin/bash
###############################################################################
# Combined ROH summary across all four specimens
#
# Aggregates bcftools-roh output from the two joint-calling ROH runs:
#   - popgen_roh_joint.sh            → Ains_04, Ains_1_2   (A. insignis)
#   - popgen_roh_joint_outgroups.sh  → Aher_1,  Aher_2      (A. herodias)
#
# and produces a single compound figure (2x2 panels) comparing all four
# samples side-by-side:
#   A) F_ROH - fraction of the assembled genome contained in ROH (per sample)
#   B) N ROH per length category (dodged bar chart)
#   C) ROH length histogram, 100 kb - 1 Mb (colored by sample)
#   D) ROH length histogram, 1 - 5 Mb (colored by sample)

#
# plus a combined summary CSV table.
#
# Input : results/PopGen/ROH_joint/roh/joint_Ains.roh            (step 19)
#         results/PopGen/ROH_joint_outgroups/roh/joint_Aher.roh  (step 27)
# Output: results/PopGen/ROH_joint_summary/plots/
#
# Tools required (conda env or module):
#   R + ggplot2/dplyr/scales/patchwork
#
# Submit: qsub shell/plot_roh_joint_summary.sh
###############################################################################

#PBS -N plot_roh_joint_summary
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/plot_roh_joint_summary.log
#PBS -j oe
#PBS -l select=1:ncpus=4:mem=16gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"

ROH_AINS="${WD}/results/PopGen/ROH_joint/roh/joint_Ains.roh"
ROH_AHER="${WD}/results/PopGen/ROH_joint_outgroups/roh/joint_Aher.roh"

echo "==================================================================="
echo "Combined ROH summary — all four specimens"
echo "==================================================================="

for f in "${ROH_AINS}" "${ROH_AHER}"; do
    if [ ! -f "${f}" ]; then
        echo "ERROR: Required ROH file not found: ${f}" >&2
        echo "       Make sure step 19 (popgen_roh_joint.sh) and step 27" >&2
        echo "       (popgen_roh_joint_outgroups.sh) have completed successfully." >&2
        exit 1
    fi
done

mkdir -p "${WD}/results/PopGen/ROH_joint_summary/plots"

echo "Running R summary/plotting script..."
Rscript "${WD}/scripts/plot_roh_joint_summary.R"

echo ""
echo "==================================================================="
echo "Combined ROH summary complete"
echo "  Plots: ${WD}/results/PopGen/ROH_joint_summary/plots/"
echo "==================================================================="
