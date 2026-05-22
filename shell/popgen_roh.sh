#!/bin/bash
###############################################################################
# Runs of Homozygosity (ROH) — Ardea insignis
#
# Identifies ROH from the ONT reads-to-assembly BAM using bcftools mpileup,
# bcftools call, and bcftools roh (RoH-HMM method), followed by an R/ggplot2
# summary figure.
#
# Input : results/denovo/results/mapping/ArdeaInsignis.bam
# Output: results/PopGen/ROH/
#
# Filtering thresholds (applied to genotype-level VCF):
#   - mapq  >= 20
#   - baseq >= 20
#   - min depth: mean_depth / 3
#   - max depth: 2 × mean_depth
#   (avoid high-depth repeat artefacts and low-depth poorly covered sites)
#
# Tools required (conda env or module):
#   samtools, bcftools >= 1.14, R + ggplot2/dplyr/scales
#
# Submit: qsub shell/popgen_roh.sh
###############################################################################

#PBS -N popgen_roh
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_roh.log
#PBS -j oe
#PBS -l select=1:ncpus=50:mem=200gb

set -euo pipefail

###############################################################################
# Paths
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
REF="${WD}/results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz"   # bgzip + .fai (ready for bcftools)
OUTDIR="${WD}/results/PopGen/ROH"
LOGS="${WD}/logs"
THREADS=50

# Loop over both A. insignis individuals (Illumina BAMs from popgen_map_illumina.sh)
for SAMPLE in Ains_04 Ains_1_2; do

BAM="${WD}/results/PopGen/mapping/${SAMPLE}_ILL_scaffold.bam"

###############################################################################
# Environment
###############################################################################

export PATH="/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:${PATH}"

###############################################################################
# 1. Check BAM index
###############################################################################

echo "==================================================================="
echo "ROH Analysis — ${SAMPLE}"
echo "==================================================================="

if [ ! -f "${BAM}.bai" ] && [ ! -f "${BAM%.bam}.bai" ]; then
    echo "Indexing BAM..."
    samtools index -@ "${THREADS}" "${BAM}"
fi

###############################################################################
# 2. Compute mean depth (used to set dynamic depth filters)
###############################################################################

echo ""
echo "Step 1: Computing genome-wide mean depth..."

mkdir -p "${OUTDIR}/depth"
DEPTH_FILE="${OUTDIR}/depth/${SAMPLE}_depth_summary.txt"
if [ -f "${DEPTH_FILE}" ]; then
    echo "  Depth summary already exists — skipping (${DEPTH_FILE})"
else
    samtools depth -a -Q 20 -q 20 "${BAM}" \
        | awk '{sum+=$3; n++} END {
            mean = sum/n;
            printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                   mean, int(mean/3), int(mean*2)
        }' > "${DEPTH_FILE}"
fi

source "${DEPTH_FILE}"   # sets $mean_depth, $min_dp, $max_dp
echo "  Mean depth: ${mean_depth}×"
echo "  Depth filter: DP >= ${min_dp} and DP <= ${max_dp}"

###############################################################################
# 3. Call genotypes in parallel per contig (mpileup → call → filter)
#    bcftools mpileup is single-threaded per region; parallelise across contigs
#    using GNU parallel, then concatenate the per-contig VCFs.
#
# IMPORTANT: bcftools roh requires ALL sites (variant + invariant) to be
# present in the VCF.  If only variant sites are emitted (--variants-only),
# the HMM interprets the large gaps between SNPs as missing data rather than
# homozygous-reference stretches, producing absurdly few and tiny ROH
# segments.  We therefore call ALL sites and filter only on depth, keeping
# hom-ref, hom-alt and het calls alike.
###############################################################################

echo ""
echo "Step 2: Parallel genotype calling with bcftools mpileup + call (all sites)..."

VCF="${OUTDIR}/vcf/${SAMPLE}.vcf.gz"

BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"

if [ -f "${VCF}" ] && [ -f "${VCF}.tbi" ]; then
    echo "  VCF already exists — skipping genotype calling (${VCF})"
    N_VARS=$(${BCFTOOLS} stats "${VCF}" | awk '/^SN.*number of SNPs/{print $6}')
    echo "  Retained SNPs: ${N_VARS}"
else
    TMPVCF="${OUTDIR}/vcf/tmp_contigs"
    mkdir -p "${TMPVCF}"

    # Number of parallel jobs — use all available cores
    PARALLEL_JOBS="${THREADS}"

    # Export everything parallel needs inside the sub-shell
    export BAM REF TMPVCF min_dp max_dp

    export BCFTOOLS

    # Run one mpileup|call|filter job per contig in parallel
    cut -f1 "${REF}.fai" | \
    parallel -j "${PARALLEL_JOBS}" --halt soon,fail=1 \
        '${BCFTOOLS} mpileup \
            --fasta-ref '"${REF}"' \
            --min-MQ 20 \
            --min-BQ 20 \
            --annotate FORMAT/DP \
            --output-type u \
            --regions {} \
            '"${BAM}"' \
        | ${BCFTOOLS} call \
            --multiallelic-caller \
            --output-type u \
        | ${BCFTOOLS} filter \
            --include '"'"'FORMAT/DP >= '"${min_dp}"' && FORMAT/DP <= '"${max_dp}"' && TYPE!="indel"'"'"' \
            --output-type z \
            --output '"${TMPVCF}"'/{}.vcf.gz \
        && ${BCFTOOLS} index --tbi '"${TMPVCF}"'/{}.vcf.gz'

    echo "  Per-contig VCFs done. Concatenating..."

    # Concatenate in reference order, then index
    cut -f1 "${REF}.fai" | \
        awk -v d="${TMPVCF}" '{print d"/"$1".vcf.gz"}' > "${TMPVCF}/vcf_list.txt"

    ${BCFTOOLS} concat \
        --file-list "${TMPVCF}/vcf_list.txt" \
        --allow-overlaps \
        --output-type z \
        --threads "${THREADS}" \
        --output "${VCF}"

    ${BCFTOOLS} index --tbi "${VCF}"

    N_VARS=$(${BCFTOOLS} stats "${VCF}" | awk '/^SN.*number of SNPs/{print $6}')
    echo "  Retained SNPs: ${N_VARS}"

    # Clean up per-contig tmp files
    rm -rf "${TMPVCF}"
fi

###############################################################################
# 4. Run bcftools roh (HMM-based ROH detection)
###############################################################################

echo ""
echo "Step 3: Running bcftools roh..."

ROH_OUT="${OUTDIR}/roh/${SAMPLE}.roh"

if [ -f "${ROH_OUT}" ]; then
    echo "  ROH file already exists — skipping (${ROH_OUT})"
else
    ${BCFTOOLS} roh \
        --AF-dflt 0.4 \
        --output-type r \
        --output "${ROH_OUT}" \
        "${VCF}"
fi
# NOTE: --GTs-only was removed. With --GTs-only, bcftools roh skips all
# hom-ref sites (ALT=".") — 1.18 billion sites — leaving the HMM with only
# the 270k SNP positions and no information about intervening hom-ref stretches,
# producing absurdly few ROH. Without --GTs-only, bcftools roh uses the PL
# genotype-likelihood fields written by bcftools call -m for every site
# (including hom-ref), so all 1.18 billion sites properly inform the HMM.

echo "  ROH output: ${ROH_OUT}"

###############################################################################
# 5. Plot ROH summary with R/ggplot2
###############################################################################

echo ""
echo "Step 4: Plotting ROH summary..."

PLOT_DIR="${OUTDIR}/plots"

Rscript - << RSCRIPT
suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(scales)
})

roh_file   <- "${ROH_OUT}"
plot_dir   <- "${PLOT_DIR}"
sample_id  <- "${SAMPLE}"
genome_mb  <- 1198.15   # total assembly length in Mb (from QUAST)

# Read ROH file (header lines start with #)
roh <- read.table(roh_file, sep = "\t", comment.char = "#",
                  col.names = c("RG","Sample","Chrom","Start","End",
                                "Length","nSNPs","Quality"))

roh\$Length_Mb <- roh\$Length / 1e6

# Classify ROH into length categories (standard conservation genetics bins)
roh\$Category <- cut(roh\$Length_Mb,
    breaks = c(0, 0.1, 1, 5, 10, Inf),
    labels = c("<100 kb","100 kb–1 Mb","1–5 Mb","5–10 Mb",">10 Mb"),
    right  = FALSE)

# Summary stats
total_roh_mb <- sum(roh\$Length_Mb)
froh         <- total_roh_mb / genome_mb
n_roh        <- nrow(roh)

cat(sprintf("Total ROH: %d  |  Total ROH length: %.1f Mb  |  FROH: %.4f\n",
            n_roh, total_roh_mb, froh))

# Write summary table
summary_tab <- roh %>%
    group_by(Category) %>%
    summarise(
        N_ROH      = n(),
        Total_Mb   = sum(Length_Mb),
        Mean_Mb    = mean(Length_Mb),
        .groups    = "drop"
    )
write.csv(summary_tab,
          file.path(plot_dir, paste0(sample_id, "_ROH_summary.csv")),
          row.names = FALSE)

# ── Plot 1: ROH length distribution (histogram) ─────────────────────────────
p1 <- ggplot(roh, aes(x = Length_Mb)) +
    geom_histogram(bins = 60, fill = "steelblue", colour = "white", linewidth = 0.2) +
    scale_x_log10(labels = label_comma()) +
    labs(title    = paste0(sample_id, " — ROH length distribution"),
         subtitle = sprintf("N = %d ROH  |  Total = %.1f Mb  |  F_ROH = %.4f",
                            n_roh, total_roh_mb, froh),
         x = "ROH length (Mb, log scale)", y = "Count") +
    theme_bw(base_size = 13)

ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_histogram.pdf")),
       p1, width = 8, height = 5)
ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_histogram.png")),
       p1, width = 8, height = 5, dpi = 300)

# ── Plot 2: Total ROH Mb by category (bar chart) ────────────────────────────
p2 <- ggplot(summary_tab, aes(x = Category, y = Total_Mb, fill = Category)) +
    geom_col(colour = "white") +
    geom_text(aes(label = paste0("n=", N_ROH)), vjust = -0.4, size = 3.5) +
    scale_fill_brewer(palette = "Blues", direction = 1) +
    labs(title = paste0(sample_id, " — ROH by length category"),
         subtitle = sprintf("Total ROH = %.1f Mb  |  F_ROH = %.4f",
                            total_roh_mb, froh),
         x = "ROH length class", y = "Total length (Mb)") +
    theme_bw(base_size = 13) +
    theme(legend.position = "none")

ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_by_class.pdf")),
       p2, width = 8, height = 5)
ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_by_class.png")),
       p2, width = 8, height = 5, dpi = 300)

# ── Plot 3: ROH karyogram (position along chromosomes) ──────────────────────
# Only plot chromosomes with >= 1 ROH; limit to top-50 longest
top_chroms <- roh %>%
    group_by(Chrom) %>%
    summarise(total = sum(Length_Mb), .groups = "drop") %>%
    arrange(desc(total)) %>%
    slice_head(n = 50) %>%
    pull(Chrom)

roh_plot <- roh %>% filter(Chrom %in% top_chroms)
roh_plot\$Chrom <- factor(roh_plot\$Chrom, levels = rev(top_chroms))

p3 <- ggplot(roh_plot, aes(xmin = Start/1e6, xmax = End/1e6,
                            ymin = as.numeric(Chrom) - 0.4,
                            ymax = as.numeric(Chrom) + 0.4)) +
    geom_rect(fill = "firebrick", alpha = 0.8) +
    scale_y_continuous(breaks = seq_along(levels(roh_plot\$Chrom)),
                       labels = levels(roh_plot\$Chrom)) +
    labs(title    = paste0(sample_id, " — ROH karyogram (top-50 scaffolds)"),
         subtitle = sprintf("F_ROH = %.4f", froh),
         x = "Position (Mb)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.y = element_text(size = 6))

h <- max(5, length(top_chroms) * 0.22 + 2)
ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_karyogram.pdf")),
       p3, width = 14, height = h, limitsize = FALSE)
ggsave(file.path(plot_dir, paste0(sample_id, "_ROH_karyogram.png")),
       p3, width = 14, height = h, dpi = 300, limitsize = FALSE)

cat("Plots written to:", plot_dir, "\n")
RSCRIPT

echo ""
echo "==================================================================="
echo "ROH analysis complete — ${SAMPLE}"
echo "  VCF:    ${VCF}"
echo "  ROH:    ${ROH_OUT}"
echo "  Plots:  ${OUTDIR}/plots/"
echo "  FROH:   (see ${OUTDIR}/plots/${SAMPLE}_ROH_summary.csv)"
echo "==================================================================="

done  # for SAMPLE in Ains_04 Ains_1_2
