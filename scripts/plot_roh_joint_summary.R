#!/usr/bin/env Rscript
###############################################################################
# plot_roh_joint_summary.R
#
# Combined ROH (Runs of Homozygosity) summary across all four specimens:
#   Ains_04, Ains_1_2   (A. insignis  — results/PopGen/ROH_joint/roh/joint_Ains.roh)
#   Aher_1,  Aher_2     (A. herodias  — results/PopGen/ROH_joint_outgroups/roh/joint_Aher.roh)
#
# Produces one compound figure (4 panels via cowplot) plus a combined
# summary table:
#   Panel A : F_ROH - fraction of the assembled genome contained in ROH (>=100 kb)
#   Panel B : N ROH per length category, dodged by sample
#   Panel C : ROH length histogram, 100 kb - 1 Mb, colored by sample
#   Panel D : ROH length histogram, 1 - 5 Mb, colored by sample
#


# Input : results/PopGen/ROH_joint/roh/joint_Ains.roh
#         results/PopGen/ROH_joint_outgroups/roh/joint_Aher.roh
# Output: results/PopGen/ROH_joint_summary/plots/ROH_all_samples_summary.{pdf,png}
#         results/PopGen/ROH_joint_summary/plots/all_samples_ROH_summary.csv
#
# Usage: Rscript scripts/plot_roh_joint_summary.R
###############################################################################

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(scales)
    library(cowplot)
})

# ── Configuration ────────────────────────────────────────────────────────────

WD <- "/media/inter/mkapun/projects/ArdeaInsignis_PopGen"

roh_files <- c(
    Ains = file.path(WD, "results/PopGen/ROH_joint/roh/joint_Ains.roh"),
    Aher = file.path(WD, "results/PopGen/ROH_joint_outgroups/roh/joint_Aher.roh")
)

genome_mb <- 1198.15 # total assembly length in Mb (from QUAST); shared reference

# Sample metadata: order, species, display colour
sample_info <- data.frame(
    Sample  = c("Ains_04", "Ains_1_2", "Aher_1", "Aher_2"),
    Species = c("A. insignis", "A. insignis", "A. herodias", "A. herodias"),
    stringsAsFactors = FALSE
)
sample_levels <- sample_info$Sample
sample_info$Sample <- factor(sample_info$Sample, levels = sample_levels)

SAMPLE_COLOURS <- c(
    "Ains_04"  = "#1B9E77", # teal-green
    "Ains_1_2" = "#66C2A5", # lighter teal-green
    "Aher_1"   = "#D95F02", # orange
    "Aher_2"   = "#FDBF6F"  # lighter orange
)

out_dir <- file.path(WD, "results/PopGen/ROH_joint_summary/plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Load & combine ROH data ──────────────────────────────────────────────────

read_roh <- function(f) {
    if (!file.exists(f)) {
        stop("ROH file not found: ", f)
    }
    read.table(f,
        sep = "\t", comment.char = "#",
        col.names = c(
            "RG", "Sample", "Chrom", "Start", "End",
            "Length", "nSNPs", "Quality"
        ),
        stringsAsFactors = FALSE
    )
}

roh_all <- bind_rows(lapply(roh_files, read_roh))

# Keep only the four samples of interest, in defined order
roh_all <- roh_all[roh_all$Sample %in% sample_levels, ]
roh_all$Sample <- factor(roh_all$Sample, levels = sample_levels)

cat("Loaded ROH records per sample (raw):\n")
print(table(roh_all$Sample))

# Filter: retain only ROH >= 100 kb (standard minimum for reliable ROH detection)
roh_all <- roh_all[roh_all$Length >= 100000, ]
roh_all$Length_Mb <- roh_all$Length / 1e6

# Classify ROH into length categories (standard conservation genetics bins)
roh_all$Category <- cut(roh_all$Length_Mb,
    breaks = c(0, 0.1, 1, 5, 10, Inf),
    labels = c("<100 kb", "100 kb-1 Mb", "1-5 Mb", "5-10 Mb", ">10 Mb"),
    right  = FALSE
)

# Keep only length categories that actually contain data (across all samples
# combined); categories with zero ROH anywhere in the dataset are dropped
# from the axis entirely, while per-sample zero counts within a retained
# category are still shown (for direct comparability across samples).
roh_all$Category <- droplevels(roh_all$Category)


# ── Per-sample summary stats (N_ROH, Total_Mb, Mean_Mb, F_ROH) ──────────────

summary_by_cat <- roh_all %>%
    group_by(Sample, Category, .drop = FALSE) %>%
    summarise(
        N_ROH    = n(),
        Total_Mb = sum(Length_Mb),
        Mean_Mb  = ifelse(n() > 0, mean(Length_Mb), NA_real_),
        .groups  = "drop"
    ) %>%
    left_join(sample_info, by = "Sample")

overall_stats <- roh_all %>%
    group_by(Sample) %>%
    summarise(
        N_ROH_total    = n(),
        Total_ROH_Mb   = sum(Length_Mb),
        F_ROH          = Total_ROH_Mb / genome_mb,
        .groups        = "drop"
    ) %>%
    left_join(sample_info, by = "Sample")

cat("\n=== Overall per-sample ROH statistics (>=100 kb) ===\n")
print(as.data.frame(overall_stats))

summary_out <- summary_by_cat %>%
    left_join(
        overall_stats %>% select(Sample, N_ROH_total, Total_ROH_Mb, F_ROH),
        by = "Sample"
    ) %>%
    select(Sample, Species, Category, N_ROH, Total_Mb, Mean_Mb,
           N_ROH_total, Total_ROH_Mb, F_ROH) %>%
    arrange(Sample, Category)

write.csv(summary_out,
    file.path(out_dir, "all_samples_ROH_summary.csv"),
    row.names = FALSE
)
cat("\nCombined summary table written to:",
    file.path(out_dir, "all_samples_ROH_summary.csv"), "\n")

# ── Panel A: F_ROH — fraction of the genome contained in ROH, per sample ────

p_a <- ggplot(overall_stats, aes(x = Sample, y = F_ROH, fill = Sample)) +
    geom_col(colour = "white", width = 0.6) +
    geom_text(aes(label = sprintf("%.3f", F_ROH)), vjust = -0.4, size = 3.8) +
    scale_fill_manual(values = SAMPLE_COLOURS, name = "Sample") +
    scale_y_continuous(labels = label_percent(), expand = expansion(mult = c(0, 0.15))) +
    labs(
        title = "A. Fraction of genome in ROH (F_ROH)",
        subtitle = sprintf("Genome size = %.1f Mb; ROH >= 100 kb", genome_mb),
        x = NULL, y = expression(F[ROH] * "  (Total ROH Mb / genome Mb)")
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.subtitle = element_text(size = 8, colour = "grey30"))

# ── Panel B: N ROH per length category, dodged by sample ────────────────────

p_b <- ggplot(summary_by_cat, aes(x = Category, y = N_ROH, fill = Sample)) +
    geom_col(position = position_dodge2(preserve = "single"), colour = "white") +
    scale_fill_manual(values = SAMPLE_COLOURS, name = "Sample") +
    labs(
        title = "B. Number of ROH per length category",
        x = "ROH length class", y = "Number of ROH"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")

# ── Panel C: histogram of ROH lengths, 100 kb - 1 Mb ────────────────────────

roh_100kb_1mb <- roh_all %>% filter(Length_Mb >= 0.1, Length_Mb < 1)

p_c <- ggplot(roh_100kb_1mb, aes(x = Length_Mb, fill = Sample)) +
    geom_histogram(position = "identity", alpha = 0.55, bins = 40, colour = "white", linewidth = 0.1) +
    scale_fill_manual(values = SAMPLE_COLOURS, name = "Sample") +
    scale_x_continuous(labels = label_comma()) +
    labs(
        title = "C. ROH length distribution: 100 kb - 1 Mb",
        x = "ROH length (Mb)", y = "Count"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")

# ── Panel D: histogram of ROH lengths, 1 - 5 Mb ─────────────────────────────

roh_1_5mb <- roh_all %>% filter(Length_Mb >= 1, Length_Mb < 5)

p_d <- ggplot(roh_1_5mb, aes(x = Length_Mb, fill = Sample)) +
    geom_histogram(position = "identity", alpha = 0.55, bins = 40, colour = "white", linewidth = 0.1) +
    scale_fill_manual(values = SAMPLE_COLOURS, name = "Sample") +
    scale_x_continuous(labels = label_comma()) +
    labs(
        title = "D. ROH length distribution: 1 - 5 Mb",
        x = "ROH length (Mb)", y = "Count"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")



# ── Compound figure (cowplot, shared legend) ────────────────────────────────
# NOTE: patchwork on this system is an old release incompatible with the
# ggplot2 >= 4.0 guide system, so we use cowplot::plot_grid() instead, with a
# single shared legend extracted from one panel via get_legend().

shared_legend <- get_legend(
    p_a + theme(legend.position = "bottom", legend.box = "horizontal")
)

panel_grid <- plot_grid(
    p_a + theme(legend.position = "none"),
    p_b + theme(legend.position = "none"),
    p_c + theme(legend.position = "none"),
    p_d + theme(legend.position = "none"),
    ncol = 2, nrow = 2, align = "hv", labels = NULL
)



title_gg <- ggdraw() +
    draw_label(
        "Runs of Homozygosity (ROH) summary \u2014 all four specimens (joint calling)",
        fontface = "bold", size = 15, x = 0.02, hjust = 0
    )
subtitle_gg <- ggdraw() +
    draw_label(
        "A. insignis: Ains_04, Ains_1_2  |  A. herodias (outgroup): Aher_1, Aher_2  |  ROH >= 100 kb",
        size = 11, colour = "grey30", x = 0.02, hjust = 0
    )

compound <- plot_grid(
    title_gg, subtitle_gg, panel_grid, shared_legend,
    ncol = 1, rel_heights = c(0.05, 0.04, 1, 0.08)
)

pdf_out <- file.path(out_dir, "ROH_all_samples_summary.pdf")
png_out <- file.path(out_dir, "ROH_all_samples_summary.png")

ggsave(pdf_out, compound, width = 14, height = 11)
ggsave(png_out, compound, width = 14, height = 11, dpi = 300)

cat("\nCompound figure written to:\n  ", pdf_out, "\n  ", png_out, "\n", sep = "")
cat("\nDone.\n")
