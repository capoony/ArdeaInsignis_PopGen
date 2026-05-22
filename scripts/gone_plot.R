#!/usr/bin/env Rscript
###############################################################################
# gone_plot.R — Plot GONE Ne estimates for Ardea insignis
#
# Usage: Rscript gone_plot.R [results_dir] [gen_time]
#   results_dir : directory containing <SAMPLE>_Ne.txt files
#   gen_time    : generation time in years (default 10)
#
# Input files (GONE Output_Ne_* format):
#   Line 1: header (ignored)
#   Col 1 : Generation (generations ago)
#   Col 2 : Geometric mean Ne
#   Col 3 onwards: per-replicate Ne estimates
#
# Outputs (in results_dir/../plots/):
#   GONE_Ne_combined.pdf/png   — all three samples overlaid
#   GONE_Ne_per_sample.pdf/png — faceted per sample
###############################################################################

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(scales)
    library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) {
    args[1]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/GONE/results"
}
gen_time <- if (length(args) >= 2) as.numeric(args[2]) else 10

plot_dir <- file.path(dirname(results_dir), "plots")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

cat("GONE Plot\n")
cat("  results_dir:", results_dir, "\n")
cat("  gen_time   :", gen_time, " years\n")
cat("  plot_dir   :", plot_dir, "\n\n")

###############################################################################
# Sample aesthetics (same palette as PSMC plots for visual consistency)
###############################################################################

sample_colours <- c(
    "Ardea_insignis" = "#7570B3", # purple — combined
    "Ains_04"        = "#1B9E77", # teal
    "Ains_1_2"       = "#D95F02" # orange
)
sample_labels <- c(
    "Ardea_insignis" = "Combined (both)",
    "Ains_04"        = "Ains_04",
    "Ains_1_2"       = "Ains_1_2"
)

###############################################################################
# Read GONE Ne output files
# Format: two-column (generation, Ne_mean) or multi-column with replicates
###############################################################################

read_gone_ne <- function(file, sample) {
    # GONE Output_Ne: skip first line (header text), then tab-separated
    # Col 1: Generation (integer, generations ago, starting at 1)
    # Col 2: Geometric_mean (Ne estimate)
    # Col 3+: individual replicate estimates (REPS=40 columns)
    lines <- readLines(file)

    # Find the data start (first line that starts with a digit after optional header)
    data_start <- which(grepl("^[0-9]", lines))[1]
    if (is.na(data_start)) {
        warning("No numeric data found in: ", file)
        return(NULL)
    }

    dat <- read.table(
        text    = paste(lines[data_start:length(lines)], collapse = "\n"),
        header  = FALSE,
        sep     = "\t",
        fill    = TRUE
    )
    colnames(dat)[1:2] <- c("Generation", "Ne_mean")

    # Convert generations to years before present
    dat$Years_BP <- dat$Generation * gen_time

    # 95% CI from replicates (columns 3+) if available
    if (ncol(dat) >= 4) {
        rep_cols <- dat[, 3:ncol(dat), drop = FALSE]
        # Replace zeros with NA (GONE outputs 0 for missing estimates)
        rep_cols[rep_cols == 0] <- NA
        dat$Ne_lo <- apply(rep_cols, 1, quantile, probs = 0.025, na.rm = TRUE)
        dat$Ne_hi <- apply(rep_cols, 1, quantile, probs = 0.975, na.rm = TRUE)
    } else {
        dat$Ne_lo <- dat$Ne_mean
        dat$Ne_hi <- dat$Ne_mean
    }

    # Replace 0 or negative Ne with NA
    dat$Ne_mean[dat$Ne_mean <= 0] <- NA
    dat$Ne_lo[dat$Ne_lo <= 0] <- NA
    dat$Ne_hi[dat$Ne_hi <= 0] <- NA

    dat$Sample <- sample
    dat[, c("Sample", "Generation", "Years_BP", "Ne_mean", "Ne_lo", "Ne_hi")]
}

###############################################################################
# Load all available Ne files
###############################################################################

samples_found <- c()
all_data <- list()

for (samp in c("Ardea_insignis", "Ains_04", "Ains_1_2")) {
    ne_file <- file.path(results_dir, paste0(samp, "_Ne.txt"))
    if (!file.exists(ne_file)) {
        cat("  SKIP:", samp, "(no Ne file found)\n")
        next
    }
    dat <- tryCatch(read_gone_ne(ne_file, samp), error = function(e) {
        cat("  ERROR reading", ne_file, ":", conditionMessage(e), "\n")
        NULL
    })
    if (!is.null(dat) && nrow(dat) > 0) {
        all_data[[samp]] <- dat
        samples_found <- c(samples_found, samp)
        cat("  Loaded:", samp, "—", nrow(dat), "time points\n")
    }
}

if (length(all_data) == 0) {
    cat("No GONE Ne files found in:", results_dir, "\n")
    cat("Expected files: Ardea_insignis_Ne.txt, Ains_04_Ne.txt, Ains_1_2_Ne.txt\n")
    quit(status = 0)
}

df <- bind_rows(all_data)
df$Sample <- factor(df$Sample, levels = c("Ardea_insignis", "Ains_04", "Ains_1_2"))

###############################################################################
# Theme (consistent with PSMC plots)
###############################################################################

theme_psmc <- theme_bw(base_size = 12) +
    theme(
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text          = element_text(size = 11),
        axis.title         = element_text(size = 12),
        legend.title       = element_blank(),
        legend.position    = "top",
        legend.text        = element_text(size = 11),
        strip.background   = element_rect(fill = "grey90"),
        strip.text         = element_text(size = 11)
    )

###############################################################################
# Plot 1: All samples overlaid (main figure)
###############################################################################

present_cols <- sample_colours[samples_found]
present_labels <- sample_labels[samples_found]

p_combined <- ggplot(df, aes(
    x = Years_BP, y = Ne_mean,
    colour = Sample, fill = Sample
)) +
    # CI ribbon
    geom_ribbon(aes(ymin = Ne_lo, ymax = Ne_hi),
        alpha = 0.15, colour = NA
    ) +
    # Main Ne line (step)
    geom_step(linewidth = 0.9) +
    # Axes
    scale_x_log10(
        name   = "Years before present",
        labels = label_comma(),
        limits = c(100, 1e6),
        breaks = c(1e2, 1e3, 1e4, 1e5, 1e6)
    ) +
    scale_y_log10(
        name   = expression(paste("Effective population size ", N[e])),
        labels = label_comma(),
        breaks = 10^(2:7)
    ) +
    annotation_logticks(sides = "bl") +
    scale_colour_manual(values = present_cols, labels = present_labels) +
    scale_fill_manual(values = present_cols, labels = present_labels) +
    labs(
        title = expression(paste(italic("Ardea insignis"), " — GONE demographic history")),
        subtitle = paste0(
            "LD-based Ne estimation | Generation time: ",
            gen_time, " yr | cMMb = 2.0 (avian average)"
        ),
        caption = "Santiago et al. 2020 (doi:10.1093/molbev/msaa169)\nShaded band = 95% CI across GONE replicates"
    ) +
    theme_psmc

# Save
ggsave(file.path(plot_dir, "GONE_Ne_combined.pdf"), p_combined,
    width = 9, height = 6, device = "pdf"
)
ggsave(file.path(plot_dir, "GONE_Ne_combined.png"), p_combined,
    width = 9, height = 6, dpi = 300
)
cat("\n  Saved: GONE_Ne_combined.pdf/png\n")

###############################################################################
# Plot 2: Faceted per sample
###############################################################################

p_facet <- ggplot(df, aes(
    x = Years_BP, y = Ne_mean,
    colour = Sample, fill = Sample
)) +
    geom_ribbon(aes(ymin = Ne_lo, ymax = Ne_hi),
        alpha = 0.20, colour = NA
    ) +
    geom_step(linewidth = 0.9) +
    facet_wrap(~Sample,
        ncol = 1,
        labeller = labeller(Sample = as_labeller(sample_labels))
    ) +
    scale_x_log10(
        name   = "Years before present",
        labels = label_comma(),
        limits = c(100, 1e6),
        breaks = c(1e2, 1e3, 1e4, 1e5, 1e6)
    ) +
    scale_y_log10(
        name   = expression(paste("Effective population size ", N[e])),
        labels = label_comma(),
        breaks = 10^(2:7)
    ) +
    annotation_logticks(sides = "bl") +
    scale_colour_manual(values = present_cols) +
    scale_fill_manual(values = present_cols) +
    labs(
        title   = expression(paste(italic("Ardea insignis"), " — GONE demographic history (per sample)")),
        caption = "Santiago et al. 2020 | Shaded = 95% CI across replicates"
    ) +
    theme_psmc +
    theme(legend.position = "none")

ggsave(file.path(plot_dir, "GONE_Ne_per_sample.pdf"), p_facet,
    width = 9, height = 10, device = "pdf"
)
ggsave(file.path(plot_dir, "GONE_Ne_per_sample.png"), p_facet,
    width = 9, height = 10, dpi = 300
)
cat("  Saved: GONE_Ne_per_sample.pdf/png\n")

cat("\nDone. Plots written to:", plot_dir, "\n")
