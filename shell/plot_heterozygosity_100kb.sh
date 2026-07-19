#!/bin/bash
###############################################################################
# Plot heterozygosity density in 100kb windows
# Extracts 0/1 genotypes from VCFs and creates facet_wrap plot
###############################################################################

#PBS -N plot_het
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/plot_het_100kb.log
#PBS -j oe
#PBS -l select=1:ncpus=50:mem=200gb

set -euo pipefail

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"

mkdir -p "${WD}/results/PopGen/het_positions"

echo "Extracting heterozygous sites for all samples..."

# Ains_04
if [ ! -f "${WD}/results/PopGen/het_positions/Ains_04_het.txt" ]; then
    echo "Processing Ains_04..."
    $BCFTOOLS query -f '[%CHROM\t%POS\t%GT\n]' "${WD}/results/PopGen/ROH/vcf/Ains_04.vcf.gz" 2>/dev/null | \
        awk '$3=="0/1" {print $1, $2}' > "${WD}/results/PopGen/het_positions/Ains_04_het.txt"
    wc -l "${WD}/results/PopGen/het_positions/Ains_04_het.txt"
fi

# Ains_1_2
if [ ! -f "${WD}/results/PopGen/het_positions/Ains_1_2_het.txt" ]; then
    echo "Processing Ains_1_2..."
    $BCFTOOLS query -f '[%CHROM\t%POS\t%GT\n]' "${WD}/results/PopGen/ROH/vcf/Ains_1_2.vcf.gz" 2>/dev/null | \
        awk '$3=="0/1" {print $1, $2}' > "${WD}/results/PopGen/het_positions/Ains_1_2_het.txt"
    wc -l "${WD}/results/PopGen/het_positions/Ains_1_2_het.txt"
fi

# Aher_1
if [ ! -f "${WD}/results/PopGen/het_positions/Aher_1_het.txt" ]; then
    echo "Processing Aher_1..."
    $BCFTOOLS query -f '[%CHROM\t%POS\t%GT\n]' "${WD}/results/PopGen/ROH_outgroups/vcf/Aher_1.vcf.gz" 2>/dev/null | \
        awk '$3=="0/1" {print $1, $2}' > "${WD}/results/PopGen/het_positions/Aher_1_het.txt"
    wc -l "${WD}/results/PopGen/het_positions/Aher_1_het.txt"
fi

# Aher_2
if [ ! -f "${WD}/results/PopGen/het_positions/Aher_2_het.txt" ]; then
    echo "Processing Aher_2..."
    $BCFTOOLS query -f '[%CHROM\t%POS\t%GT\n]' "${WD}/results/PopGen/ROH_outgroups/vcf/Aher_2.vcf.gz" 2>/dev/null | \
        awk '$3=="0/1" {print $1, $2}' > "${WD}/results/PopGen/het_positions/Aher_2_het.txt"
    wc -l "${WD}/results/PopGen/het_positions/Aher_2_het.txt"
fi

echo "All het positions extracted. Running R plotting script..."

Rscript "${WD}/scripts/plot_heterozygosity_100kb.R"

echo "Done. Plot saved to ${WD}/results/PopGen/ROH/plots/het_density_100kb.{pdf,png}"
