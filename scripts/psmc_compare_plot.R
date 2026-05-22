#!/usr/bin/env Rscript
# psmc_compare_plot.R
#
# Produces 3 plots (one per PSMC parameter setting A/B/C), each showing
# both individuals (Ains_04 and Ains_1_2) side-by-side with bootstrap 95% CI
# ribbons. Y-axis is log10-scaled.
#
# Usage:
#   Rscript scripts/psmc_compare_plot.R
# or with custom paths:
#   Rscript scripts/psmc_compare_plot.R <plot_dir> <mu_per_gen> <gen_time>
#
# Input: <plot_dir>/<sample>_<setting>.<i>.txt
#   index 0   = main run
#   index 1..N = bootstrap replicates (absent → CI ribbon omitted)

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

# ── Parameters ────────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
plot_dir <- if (length(args) >= 1) {
    args[1]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC/plots"
}
mu_gen <- if (length(args) >= 2) as.numeric(args[2]) else 1.23e-8
gen_time <- if (length(args) >= 3) as.numeric(args[3]) else 10

stopifnot(!is.na(mu_gen), !is.na(gen_time))

SAMPLES <- c("Ains_04", "Ains_1_2")

SETTINGS <- list(
    A_default = "(A) Default  –p 4+25*2+4+6  [artefact-prone, comparison only]",
    B_split2  = "(B) Split-2  –p 2+2+25*2+4+6  [recommended fix]",
    C_split4  = "(C) Split-4  –p 1+1+1+1+25*2+4+6  [severe recent-decline test]"
)

SAMPLE_COLOURS <- c(
    "Ains_04"  = "#1B9E77", # teal-green
    "Ains_1_2" = "#D95F02" # orange
)
SAMPLE_LABELS <- c(
    "Ains_04"  = "yellow",
    "Ains_1_2" = "Yellow left leg / NT6012"
)
FILL_COLOURS <- c(
    "Ains_04"  = "#1B9E77",
    "Ains_1_2" = "#D95F02"
)

X_MIN <- 1e4
X_MAX <- 5e6

# ── Helper: read one scaled txt file ─────────────────────────────────────────
read_txt <- function(f) {
    tryCatch(
        {
            d <- read.table(f,
                header = FALSE, sep = "\t",
                col.names = c("years", "Ne_x1e4", "pi", "seg1", "seg2"),
                stringsAsFactors = FALSE
            )
            d$Ne <- d$Ne_x1e4 * 1e4
            d <- d[is.finite(d$years) & is.finite(d$Ne) & d$Ne > 0, ]
            d
        },
        error = function(e) NULL
    )
}

# ── Build data for one setting ────────────────────────────────────────────────
build_setting_data <- function(key) {
    main_rows <- list()
    ci_rows <- list()

    for (samp in SAMPLES) {
        # Main run (index 0)
        f0 <- file.path(plot_dir, paste0(samp, "_", key, ".0.txt"))
        if (!file.exists(f0)) {
            message("  Missing main file: ", f0)
            next
        }
        d0 <- read_txt(f0)
        if (is.null(d0) || nrow(d0) == 0) next
        d0$sample <- samp
        main_rows[[samp]] <- d0

        # Bootstrap replicates (indices 1..N)
        pattern <- paste0("^", samp, "_", key, "\\.[1-9][0-9]*\\.txt$")
        bs_files <- list.files(plot_dir, pattern = pattern, full.names = TRUE)

        if (length(bs_files) > 0) {
            ref_years <- sort(unique(d0$years[d0$years >= X_MIN]))
            bs_mat <- sapply(bs_files, function(f) {
                d <- read_txt(f)
                if (is.null(d) || nrow(d) == 0) {
                    return(rep(NA_real_, length(ref_years)))
                }
                d <- d[order(d$years), ]
                approx(log10(d$years), d$Ne,
                    xout = log10(ref_years), rule = 2
                )$y
            })
            if (is.null(dim(bs_mat))) bs_mat <- matrix(bs_mat, ncol = 1)
            ci_rows[[samp]] <- data.frame(
                sample = samp,
                years = ref_years,
                Ne_lo = apply(bs_mat, 1, quantile, 0.025, na.rm = TRUE),
                Ne_hi = apply(bs_mat, 1, quantile, 0.975, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
            cat(sprintf(
                "    %s %s: %d bootstrap replicates\n",
                samp, key, length(bs_files)
            ))
        } else {
            cat(sprintf(
                "    %s %s: no bootstrap files — CI ribbon omitted\n",
                samp, key
            ))
        }
    }

    main_data <- do.call(rbind, Filter(Negate(is.null), main_rows))
    ci_data <- if (length(ci_rows) > 0) {
        do.call(rbind, Filter(Negate(is.null), ci_rows))
    } else {
        NULL
    }

    list(main = main_data, ci = ci_data)
}

# ── Build each plot ───────────────────────────────────────────────────────────
for (key in names(SETTINGS)) {
    cat(sprintf("\nSetting %s ...\n", key))

    dat <- build_setting_data(key)

    if (is.null(dat$main) || nrow(dat$main) == 0) {
        message("  No data for setting ", key, " — skipping")
        next
    }

    plot_main <- dat$main[dat$main$years >= X_MIN, ]

    p <- ggplot(
        plot_main,
        aes(
            x = years, y = Ne,
            colour = sample, fill = sample
        )
    ) +

        # CI ribbons (if bootstrap available)
        {
            if (!is.null(dat$ci) && nrow(dat$ci) > 0) {
                ci_plot <- dat$ci[dat$ci$years >= X_MIN, ]
                geom_ribbon(
                    data = ci_plot,
                    aes(
                        x = years, ymin = Ne_lo, ymax = Ne_hi,
                        fill = sample, colour = NULL
                    ),
                    alpha = 0.18, inherit.aes = FALSE
                )
            } else {
                NULL
            }
        } +

        # Main PSMC trajectory
        geom_step(linewidth = 1.0, lineend = "round") +
        scale_x_log10(
            limits = c(X_MIN, X_MAX),
            labels = label_scientific(),
            breaks = c(1e4, 1e5, 1e6, 5e6),
            minor_breaks = NULL
        ) +
        scale_y_log10(
            labels = label_comma(),
            breaks = 10^(2:6),
            minor_breaks = NULL
        ) +
        annotation_logticks(sides = "bl", size = 0.3) +
        scale_colour_manual(
            values = SAMPLE_COLOURS,
            labels = SAMPLE_LABELS,
            name   = "Individual"
        ) +
        scale_fill_manual(
            values = FILL_COLOURS,
            labels = SAMPLE_LABELS,
            name   = "Individual"
        ) +
        labs(
            title = paste0("PSMC effective population size — ", SETTINGS[[key]]),
            subtitle = paste0(
                "\u03bc = ", mu_gen, " per generation  |  g = ", gen_time, " yr  |  ",
                "Shaded = 95% bootstrap CI\n",
                "Hilgers et al. 2024 (doi:10.1016/j.cub.2024.09.028): ",
                "trust only peaks robust to settings B \u0026 C"
            ),
            x = "Years before present",
            y = expression(paste("Effective population size  (", N[e], ")"))
        ) +
        theme_bw(base_size = 13) +
        theme(
            legend.position      = "bottom",
            legend.text          = element_text(size = 12),
            legend.title         = element_text(size = 12, face = "bold"),
            plot.title           = element_text(size = 13, face = "bold"),
            plot.subtitle        = element_text(size = 9, colour = "grey40"),
            panel.grid.major     = element_line(colour = "grey88"),
            panel.grid.minor     = element_blank(),
            axis.title           = element_text(size = 12)
        )

    pdf_out <- file.path(plot_dir, paste0("PSMC_compare_", key, ".pdf"))
    png_out <- file.path(plot_dir, paste0("PSMC_compare_", key, ".png"))
    suppressWarnings({
        ggsave(pdf_out, p, width = 10, height = 6)
        ggsave(png_out, p, width = 10, height = 6, dpi = 300)
    })
    cat(sprintf("  -> %s\n  -> %s\n", pdf_out, png_out))
}

cat("\nDone.\n")
