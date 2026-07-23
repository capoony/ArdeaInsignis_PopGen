#!/bin/bash
###############################################################################
# Runs of Homozygosity (ROH) — Ardea herodias outgroups (JOINT SNP CALLING)
#
# Identifies ROH from the Illumina reads-to-Ains-reference BAMs using bcftools
# JOINT mpileup (both Aher samples together), bcftools call, and bcftools roh
# (RoH-HMM method), followed by an R/ggplot2 summary figure.
#
# KEY DIFFERENCE from popgen_roh_outgroups.sh:
#   - SNPs are called JOINTLY across both Aher_1 and Aher_2 BAMs
#   - Ensures consistent variant ascertainment across samples
#   - bcftools roh is run on the multi-sample VCF and outputs per-sample ROH
#
# Input : results/PopGen/PSMC_outgroups/mapping/{Aher_1,Aher_2}_ILL_Ains_ref.bam
# Output: results/PopGen/ROH_joint_outgroups/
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
# Submit: qsub shell/popgen_roh_joint_outgroups.sh
###############################################################################

#PBS -N popgen_roh_joint_outgroups
#PBS -o /media/inter/mkapun/projects/ArdeaInsignis_PopGen/logs/popgen_roh_joint_outgroups.log
#PBS -j oe
#PBS -l select=1:ncpus=50:mem=200gb

set -euo pipefail

###############################################################################
# Paths
###############################################################################

WD="/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
REF="${WD}/results/PopGen/PSMC_outgroups/mapping/ragtag.scaffold.bgz.fa.gz"   # bgzip + .fai
FAI="${REF}.fai"
OUTDIR="${WD}/results/PopGen/ROH_joint_outgroups"
LOGS="${WD}/logs"
THREADS=50

# Both A. herodias individuals (Illumina BAMs from popgen_map_outgroups_ains_ref.sh)
SAMPLES=("Aher_1" "Aher_2")
BAM1="${WD}/results/PopGen/PSMC_outgroups/mapping/${SAMPLES[0]}_ILL_Ains_ref.bam"
BAM2="${WD}/results/PopGen/PSMC_outgroups/mapping/${SAMPLES[1]}_ILL_Ains_ref.bam"

BCFTOOLS="/opt/bioinformatics/bcftools-1.16/bcftools"

###############################################################################
# Environment
###############################################################################

export PATH="/opt/anaconda3/envs/busco_6.0.0/bin:/opt/bioinformatics/bcftools-1.16:${PATH}"

###############################################################################
# 1. Check BAM indices
###############################################################################

echo "==================================================================="
echo "ROH Analysis — JOINT CALLING (${SAMPLES[*]})"
echo "==================================================================="

for BAM in "${BAM1}" "${BAM2}"; do
    if [ ! -f "${BAM}.bai" ] && [ ! -f "${BAM%.bam}.bai" ]; then
        echo "Indexing BAM: ${BAM}"
        samtools index -@ "${THREADS}" "${BAM}"
    else
        echo "BAM already indexed: ${BAM}"
    fi
done

###############################################################################
# 2. Compute per-sample mean depths (used to set dynamic depth filters)
###############################################################################

echo ""
echo "Step 1: Computing per-sample mean depths..."

mkdir -p "${OUTDIR}/depth"
DEPTH_FILE1="${OUTDIR}/depth/${SAMPLES[0]}_depth_summary.txt"
DEPTH_FILE2="${OUTDIR}/depth/${SAMPLES[1]}_depth_summary.txt"

# Compute depth separately for each sample
for i in 0 1; do
    BAM="${BAM1}"
    DEPTH_FILE="${DEPTH_FILE1}"
    if [ "$i" -eq 1 ]; then
        BAM="${BAM2}"
        DEPTH_FILE="${DEPTH_FILE2}"
    fi
    
    if [ -f "${DEPTH_FILE}" ]; then
        echo "  Depth summary already exists — skipping (${DEPTH_FILE})"
    else
        samtools depth -Q 20 -q 20 "${BAM}" \
            | awk '{sum+=$3; n++} END {
                mean = sum/n;
                printf "mean_depth=%.2f\nmin_dp=%d\nmax_dp=%d\n",
                       mean, int(mean/3), int(mean*2)
            }' > "${DEPTH_FILE}"
    fi
done

source "${DEPTH_FILE1}"
DEPTH1="${mean_depth}"
MIN_DP1="${min_dp}"
MAX_DP1="${max_dp}"

source "${DEPTH_FILE2}"
DEPTH2="${mean_depth}"
MIN_DP2="${min_dp}"
MAX_DP2="${max_dp}"

echo "  ${SAMPLES[0]}: mean depth = ${DEPTH1}×  (DP >= ${MIN_DP1}, DP <= ${MAX_DP1})"
echo "  ${SAMPLES[1]}: mean depth = ${DEPTH2}×  (DP >= ${MIN_DP2}, DP <= ${MAX_DP2})"

###############################################################################
# 3. Joint genotype calling in parallel per contig (mpileup → call → filter)
#
# IMPORTANT: bcftools roh requires ALL sites (variant + invariant) to be
# present in the VCF.  We therefore call ALL sites and filter only on depth,
# keeping hom-ref, hom-alt and het calls alike.
###############################################################################

echo ""
echo "Step 2: Parallel joint genotype calling with bcftools mpileup + call (all sites)..."

mkdir -p "${OUTDIR}/vcf"
VCF="${OUTDIR}/vcf/joint_Aher.vcf.gz"

if [ -f "${VCF}" ] && [ -f "${VCF}.tbi" ]; then
    echo "  Joint VCF already exists — skipping genotype calling (${VCF})"
else
    TMPVCF="${OUTDIR}/vcf/tmp_contigs"
    mkdir -p "${TMPVCF}"

    # Number of parallel jobs — use all available cores
    PARALLEL_JOBS="${THREADS}"

    # Export everything parallel needs inside the sub-shell
    export BAM1 BAM2 REF TMPVCF MIN_DP1 MAX_DP1 MIN_DP2 MAX_DP2
    export BCFTOOLS

    # Run one mpileup|call|filter job per contig in parallel
    # Joint calling with --ploidy 2 for both samples
    # Depth filters are per-sample: DP[0] for sample 1, DP[1] for sample 2
    cut -f1 "${REF}.fai" | \
    parallel -j "${PARALLEL_JOBS}" --halt soon,fail=1 \
        '${BCFTOOLS} mpileup \
            --fasta-ref '"${REF}"' \
            --min-MQ 20 \
            --min-BQ 20 \
            --annotate FORMAT/DP \
            --output-type u \
            --regions {} \
            '"${BAM1}"' \
            '"${BAM2}"' \
        | ${BCFTOOLS} call \
            --multiallelic-caller \
            --ploidy 2 \
            --output-type u \
        | ${BCFTOOLS} filter \
            --include '"'"'TYPE!="indel" && FORMAT/DP[0]>='${MIN_DP1}' && FORMAT/DP[0]<='${MAX_DP1}' && FORMAT/DP[1]>='${MIN_DP2}' && FORMAT/DP[1]<='${MAX_DP2}' && FORMAT/DP[0]>=0 && FORMAT/DP[1]>=0'"'"' \
            --output-type z \
            --output '"${TMPVCF}"'/{}.vcf.gz \
        && ${BCFTOOLS} index --tbi '"${TMPVCF}"'/{}.vcf.gz' \
        2> "${TMPVCF}/parallel_errors.log"

    echo "  Per-contig VCFs done. Concatenating..."

    # Concatenate in reference order, then index
    # Filter to only contigs that were successfully created
    cut -f1 "${REF}.fai" | \
        awk -v d="${TMPVCF}" '{print d"/"$1".vcf.gz"}' | \
        while read -r vcf_file; do
            if [ -f "${vcf_file}" ]; then
                echo "${vcf_file}"
            else
                echo "WARNING: Missing VCF file: ${vcf_file}" >&2
            fi
        done > "${TMPVCF}/vcf_list.txt"

    if [ ! -s "${TMPVCF}/vcf_list.txt" ]; then
        echo "ERROR: No per-contig VCF files found in ${TMPVCF}"
        exit 1
    fi

    ${BCFTOOLS} concat \
        --file-list "${TMPVCF}/vcf_list.txt" \
        --allow-overlaps \
        --output-type z \
        --threads "${THREADS}" \
        --output "${VCF}"

    ${BCFTOOLS} index --tbi "${VCF}"

    # Clean up per-contig tmp files
    rm -rf "${TMPVCF}"
fi

###############################################################################
# 4. Run bcftools roh (HMM-based ROH detection) on joint VCF
###############################################################################

mkdir -p "${OUTDIR}/roh"

echo ""
echo "Step 3: Running bcftools roh on joint VCF..."

ROH_OUT="${OUTDIR}/roh/joint_Aher.roh"

if [ -f "${ROH_OUT}" ]; then
    echo "  ROH file already exists — skipping (${ROH_OUT})"
else
    ${BCFTOOLS} roh \
        --AF-dflt 0.5 \
        --include-noalt \
        --output-type r \
        --output "${ROH_OUT}" \
        "${VCF}"

fi

echo "  ROH output: ${ROH_OUT}"

###############################################################################
# 5. Plot ROH summary with R/ggplot2
#    The ROH file contains results for BOTH samples; we generate plots per sample
###############################################################################

echo ""
echo "Step 4: Plotting ROH summary..."

mkdir -p "${OUTDIR}/plots"
PLOT_DIR="${OUTDIR}/plots"

Rscript - << RSCRIPT
suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(scales)
})

roh_file   <- "${ROH_OUT}"
plot_dir   <- "${PLOT_DIR}"
genome_mb  <- 1198.15   # total assembly length in Mb (from QUAST)
sample_ids <- c("${SAMPLES[0]}", "${SAMPLES[1]}")

# Read chromosome lengths from reference .fai
fai_file   <- "${FAI}"
chrom_lengths <- read.table(fai_file, sep = "\t",
                            col.names = c("Chrom","Length","Offset","LineBases","LineWidth"))
# Keep only pseudochromosomes (CM-prefixed)
chrom_lengths <- chrom_lengths[grepl("^CM", chrom_lengths\$Chrom), ]
chrom_lengths\$Length_Mb <- chrom_lengths\$Length / 1e6
# Order by length descending
chrom_lengths <- chrom_lengths[order(chrom_lengths\$Length, decreasing = TRUE), ]
chrom_lengths\$Chrom <- factor(chrom_lengths\$Chrom, levels = rev(chrom_lengths\$Chrom))

# Read ROH file (header lines start with #)
roh <- read.table(roh_file, sep = "\t", comment.char = "#",
                  col.names = c("RG","Sample","Chrom","Start","End",
                                "Length","nSNPs","Quality"))

# Process each sample separately
for (sample_id in sample_ids) {

    roh_sample <- roh[roh\$Sample == sample_id, ]

    cat(sprintf("\\n=== %s ===\\n", sample_id))
    cat(sprintf("Raw ROH segments: %d\\n", nrow(roh_sample)))

    # Guard against empty ROH results
    if (nrow(roh_sample) == 0) {
        cat("No ROH detected for", sample_id, "\n")
        next
    }

    # Filter: retain only ROH >= 100 kb (standard minimum for reliable ROH detection)
    roh_sample <- roh_sample[roh_sample\$Length >= 100000, ]

    if (nrow(roh_sample) == 0) {
        cat("No ROH >= 100 kb detected for", sample_id, "\n")
        next
    }

    roh_sample\$Length_Mb <- roh_sample\$Length / 1e6

    # Classify ROH into length categories (standard conservation genetics bins)
    roh_sample\$Category <- cut(roh_sample\$Length_Mb,
        breaks = c(0, 0.1, 1, 5, 10, Inf),
        labels = c("<100 kb","100 kb–1 Mb","1–5 Mb","5–10 Mb",">10 Mb"),
        right  = FALSE)

    # Summary stats
    total_roh_mb <- sum(roh_sample\$Length_Mb)
    froh         <- total_roh_mb / genome_mb
    n_roh        <- nrow(roh_sample)

    cat(sprintf("Total ROH: %d  |  Total ROH length: %.1f Mb  |  FROH: %.4f\\n",
                n_roh, total_roh_mb, froh))

    # Write summary table
    summary_tab <- roh_sample %>%
        group_by(Category) %>%
        summarise(
            N_ROH      = n(),
            Total_Mb   = sum(Length_Mb),
            Mean_Mb    = mean(Length_Mb),
            .groups    = "drop"
        )
    write.csv(summary_tab,
              file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_summary.csv")),
              row.names = FALSE)

    # ── Plot 1: ROH length distribution (histogram) ─────────────────────────
    p1 <- ggplot(roh_sample, aes(x = Length_Mb)) +
        geom_histogram(bins = 60, fill = "steelblue", colour = "white", linewidth = 0.2) +
        scale_x_log10(labels = label_comma()) +
        labs(title    = paste0(sample_id, " — ROH length distribution (joint call)"),
             subtitle = sprintf("N = %d ROH  |  Total = %.1f Mb  |  F_ROH = %.4f",
                                n_roh, total_roh_mb, froh),
             x = "ROH length (Mb, log scale)", y = "Count") +
        theme_bw(base_size = 13)

    ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_histogram.pdf")),
           p1, width = 8, height = 5)
    ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_histogram.png")),
           p1, width = 8, height = 5, dpi = 300)

    # ── Plot 2: Total ROH Mb by category (bar chart) ────────────────────────
    p2 <- ggplot(summary_tab, aes(x = Category, y = Total_Mb, fill = Category)) +
        geom_col(colour = "white") +
        geom_text(aes(label = paste0("n=", N_ROH)), vjust = -0.4, size = 3.5) +
        scale_fill_brewer(palette = "Blues", direction = 1) +
        labs(title = paste0(sample_id, " — ROH by length category (joint call)"),
             subtitle = sprintf("Total ROH = %.1f Mb  |  F_ROH = %.4f",
                                total_roh_mb, froh),
             x = "ROH length class", y = "Total length (Mb)") +
        theme_bw(base_size = 13) +
        theme(legend.position = "none")

    ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_by_class.pdf")),
           p2, width = 8, height = 5)
    ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_by_class.png")),
           p2, width = 8, height = 5, dpi = 300)

    # ── Plot 3: ROH karyogram (position along chromosomes) ──────────────────
    # Plot ALL pseudochromosomes with full-length outlines and ROHs colored by class
    {
        # Restrict to pseudochromosomes
        roh_plot <- roh_sample %>% filter(grepl("^CM", Chrom))
        if (nrow(roh_plot) == 0) {
            cat("No ROH on pseudochromosomes for", sample_id, "\n")
        }
        if (nrow(roh_plot) > 0) {
            roh_plot\$Chrom <- factor(roh_plot\$Chrom, levels = levels(chrom_lengths\$Chrom))
            roh_plot <- roh_plot[!is.na(roh_plot\$Chrom), ]
        }
        # Always ensure ymin/ymax exist for plotting
        if (!("ymin" %in% colnames(roh_plot))) roh_plot\$ymin <- numeric(nrow(roh_plot))
        if (!("ymax" %in% colnames(roh_plot))) roh_plot\$ymax <- numeric(nrow(roh_plot))

        # Create named vector for y positions (avoids factor-to-numeric coercion issues)
        ypos <- setNames(seq_along(levels(chrom_lengths\$Chrom)), levels(chrom_lengths\$Chrom))

        # Prepare chromosome outline data
        chrom_plot <- chrom_lengths
        chrom_plot\$ymin <- ypos[as.character(chrom_plot\$Chrom)] - 0.4
        chrom_plot\$ymax <- ypos[as.character(chrom_plot\$Chrom)] + 0.4

        p3 <- ggplot() +
            # Full chromosome length outlines
            geom_rect(data = chrom_plot,
                      aes(xmin = 0, xmax = Length_Mb,
                          ymin = ymin, ymax = ymax),
                      fill = NA, color = "grey50", linewidth = 0.3) +
            # ROH segments colored by category (if any)
            {
                if (nrow(roh_plot) > 0) {
                    roh_plot\$ymin <- ypos[as.character(roh_plot\$Chrom)] - 0.4
                    roh_plot\$ymax <- ypos[as.character(roh_plot\$Chrom)] + 0.4
                    list(
                        geom_rect(data = roh_plot,
                                  aes(xmin = Start/1e6, xmax = End/1e6,
                                      ymin = ymin, ymax = ymax,
                                      fill = Category),
                                  alpha = 0.8),
                        scale_fill_manual(values = c("100 kb–1 Mb" = "#a6cee3",
                                                      "1–5 Mb" = "#1f78b4",
                                                      "5–10 Mb" = "#fd8d3c",
                                                      ">10 Mb" = "#e31a1c"),
                                          name = "ROH length")
                    )
                } else NULL
            } +
            scale_y_continuous(breaks = seq_along(levels(chrom_lengths\$Chrom)),
                               labels = levels(chrom_lengths\$Chrom)) +
            labs(title    = paste0(sample_id, " — ROH karyogram"),
                 subtitle = sprintf("F_ROH = %.4f", froh),
                 x = "Position (Mb)", y = NULL) +
            theme_bw(base_size = 10) +
            theme(axis.text.y = element_text(size = 6))

        h <- max(5, nrow(chrom_lengths) * 0.22 + 2)
        ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_karyogram.pdf")),
               p3, width = 14, height = h, limitsize = FALSE)
        ggsave(file.path(plot_dir, paste0(sample_id, "_joint_Aher_ROH_karyogram.png")),
               p3, width = 14, height = h, dpi = 300, limitsize = FALSE)
    }
}

cat("\\nPlots written to:", plot_dir, "\n")
RSCRIPT

echo ""
echo "==================================================================="
echo "Joint ROH analysis complete (outgroups)"
echo "  Joint VCF: ${VCF}"
echo "  Joint ROH: ${ROH_OUT}"
echo "  Plots:     ${OUTDIR}/plots/"
echo "  Samples:   ${SAMPLES[*]}"
echo "==================================================================="