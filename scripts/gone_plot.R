#!/usr/bin/env Rscript
###############################################################################
# gone_plot.R — Plot GONE Ne estimates (single or multiple runs)
#
# Usage: Rscript gone_plot.R [results_dir] [gen_time] [title_prefix]
#   results_dir  : directory containing *_Ne.txt and/or Output_Ne_* files
#   gen_time     : generation time in years (default 10)
#   title_prefix : optional title prefix (e.g., "Ardea herodias")
#
# Input files (GONE Output_Ne_* format):
#   Line 1: header (ignored)
#   Col 1 : Generation (generations ago)
#   Col 2 : Geometric mean Ne
#   Col 3 onwards: per-replicate Ne estimates
#
# Outputs (in results_dir/../plots/):
#   GONE_Ne_combined.pdf/png   — all available curves overlaid
#   GONE_Ne_per_sample.pdf/png — faceted per sample/run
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
title_prefix <- if (length(args) >= 3) args[3] else NULL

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
    "Ardea_insignis" = "#7570B3", # purple — legacy single-sample label
    "Ains_combined"  = "#7570B3", # purple — current combined run
    "Aher_combined"  = "#E7298A", # magenta — outgroup combined run
    "Ardea_herodias" = "#E7298A", # magenta — alternative label
    "Ains_04"        = "#1B9E77", # teal
    "Ains_1_2"       = "#D95F02" # orange
)
sample_labels <- c(
    "Ardea_insignis" = "Ardea insignis",
    "Ains_combined"  = "Combined (both)",
    "Aher_combined"  = "Aher combined",
    "Ardea_herodias" = "Ardea herodias",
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
        sep     = "",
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

discover_ne_files <- function(dir) {
    files <- list.files(dir, full.names = TRUE)
    files[grepl("(_Ne\\.txt$|^Output_Ne_)", basename(files))]
}

derive_sample_id <- function(path) {
    b <- basename(path)
    if (grepl("_Ne\\.txt$", b)) {
        return(sub("_Ne\\.txt$", "", b))
    }
    if (grepl("^Output_Ne_", b)) {
        return(sub("^Output_Ne_", "", b))
    }
    b
}

ne_files <- discover_ne_files(results_dir)

if (length(ne_files) == 0) {
    cat("No GONE Ne files found in:", results_dir, "\n")
    quit(status = 0)
}

seen_samples <- c()

for (ne_file in ne_files) {
    samp <- derive_sample_id(ne_file)

    # Prefer explicit *_Ne.txt over Output_Ne_* if both exist
    if (samp %in% seen_samples) next

    dat <- tryCatch(read_gone_ne(ne_file, samp), error = function(e) {
        cat("  ERROR reading", ne_file, ":", conditionMessage(e), "\n")
        NULL
    })
    if (!is.null(dat) && nrow(dat) > 0) {
        all_data[[samp]] <- dat
        samples_found <- c(samples_found, samp)
        seen_samples <- c(seen_samples, samp)
        cat("  Loaded:", samp, "from", basename(ne_file), "—", nrow(dat), "time points\n")
    }
}

if (length(all_data) == 0) quit(status = 0)

df <- bind_rows(all_data)

# Set stable display order when known, then append any unknown sample IDs
preferred <- c("Ardea_insignis", "Ains_combined", "Aher_combined", "Ardea_herodias", "Ains_04", "Ains_1_2")
extra <- setdiff(unique(df$Sample), preferred)
df$Sample <- factor(df$Sample, levels = c(preferred, extra))

plot_title <- if (!is.null(title_prefix) && nzchar(title_prefix)) {
    paste0(title_prefix, " - GONE demographic history")
} else if (length(samples_found) == 1 && samples_found[[1]] == "Aher_combined") {
    expression(paste(italic("Ardea herodias"), " - GONE demographic history (combined run)"))
} else if (length(samples_found) == 1 && samples_found[[1]] %in% c("Ardea_insignis", "Ains_combined")) {
    expression(paste(italic("Ardea insignis"), " - GONE demographic history (combined run)"))
} else {
    "GONE demographic history"
}

auto_log_breaks <- function(n = 5) {
    function(lims) {
        lims <- lims[is.finite(lims) & lims > 0]
        if (length(lims) < 2) {
            return(NULL)
        }
        if (lims[1] == lims[2]) {
            center <- lims[1]
            return(center * c(0.8, 0.9, 1, 1.1, 1.25))
        }
        10^(seq(log10(min(lims)), log10(max(lims)), length.out = n))
    }
}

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
missing_cols <- is.na(present_cols)
if (any(missing_cols)) {
    fallback <- hue_pal()(sum(missing_cols))
    present_cols[missing_cols] <- fallback
}

present_labels <- sample_labels[samples_found]
missing_labels <- is.na(present_labels)
if (any(missing_labels)) present_labels[missing_labels] <- samples_found[missing_labels]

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
        breaks = auto_log_breaks(6)
    ) +
    annotation_logticks(sides = "bl") +
    scale_colour_manual(values = present_cols, labels = present_labels) +
    scale_fill_manual(values = present_cols, labels = present_labels) +
    labs(
        title = plot_title,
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
        breaks = auto_log_breaks(6)
    ) +
    annotation_logticks(sides = "bl") +
    scale_colour_manual(values = present_cols) +
    scale_fill_manual(values = present_cols) +
    labs(
        title   = plot_title,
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
