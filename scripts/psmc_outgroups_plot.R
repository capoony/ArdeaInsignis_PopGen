#!/usr/bin/env Rscript
# psmc_outgroups_plot.R
#
# Produces comparison plots for the outgroup PSMC analyses:
#   - A. herodias (Aher_1, Aher_2) — one plot per setting (A/B/C)
#   - A. cinerea  (Acin_1, Acin_2) — one plot per setting (A/B/C)
#   - All 4 samples combined       — one plot per setting (A/B/C)
#
# Bootstrapped 95% CI ribbons included where available.
#
# Usage (called from popgen_psmc_outgroups.sh step 8):
#   Rscript scripts/psmc_outgroups_plot.R <plot_dir> <mu_per_gen> <gen_time>
#
# Input : <plot_dir>/<sample>_<setting>.<i>.txt
#           index 0   = main run
#           index 1..N = bootstrap replicates

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

# ── Parameters ────────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
plot_dir <- if (length(args) >= 1) {
    args[1]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups/plots"
}
mu_gen <- if (length(args) >= 2) as.numeric(args[2]) else 1.23e-8
gen_time <- if (length(args) >= 3) as.numeric(args[3]) else 10

stopifnot(!is.na(mu_gen), !is.na(gen_time))

SETTINGS <- list(
    A_default = "(A) Default  \u2013p 4+25*2+4+6  [artefact-prone, comparison only]",
    B_split2  = "(B) Split-2  \u2013p 2+2+25*2+4+6  [recommended fix]",
    C_split4  = "(C) Split-4  \u2013p 1+1+1+1+25*2+4+6  [severe recent-decline test]"
)

# Sample groups to plot
GROUPS <- list(
    Aherodias = c("Aher_1", "Aher_2"),
    Acinerea  = c("Acin_1", "Acin_2"),
    all4      = c("Aher_1", "Aher_2", "Acin_1", "Acin_2")
)

GROUP_TITLES <- list(
    Aherodias = "Ardea herodias",
    Acinerea  = "Ardea cinerea",
    all4      = "Ardea herodias + A. cinerea"
)

# Colour palette — 4 samples
SAMPLE_COLOURS <- c(
    "Aher_1" = "#1B9E77", # teal
    "Aher_2" = "#66C2A5", # light teal
    "Acin_1" = "#D95F02", # orange
    "Acin_2" = "#FC8D62" # light orange
)

SAMPLE_LABELS <- c(
    "Aher_1" = "A. herodias 1  (SRR18034035)",
    "Aher_2" = "A. herodias 2  (SRR18034036)",
    "Acin_1" = "A. cinerea 1  (SRR18034047)",
    "Acin_2" = "A. cinerea 2  (SRR31729374)"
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

# ── Build data for one group × setting ───────────────────────────────────────
build_data <- function(samples, key) {
    main_rows <- list()
    ci_rows <- list()

    for (samp in samples) {
        f0 <- file.path(plot_dir, paste0(samp, "_", key, ".0.txt"))
        if (!file.exists(f0)) {
            message("  Missing main file: ", f0)
            next
        }
        d0 <- read_txt(f0)
        if (is.null(d0) || nrow(d0) == 0) next
        d0$sample <- samp
        main_rows[[samp]] <- d0

        # Bootstrap CI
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

# ── Build and save each plot ──────────────────────────────────────────────────
make_plot <- function(samples, key, group_name, setting_label) {
    cat(sprintf("\n  Group: %s  Setting: %s\n", group_name, key))

    dat <- build_data(samples, key)

    if (is.null(dat$main) || nrow(dat$main) == 0) {
        message("  No data for group ", group_name, " setting ", key, " — skipping")
        return(invisible(NULL))
    }

    plot_main <- dat$main[dat$main$years >= X_MIN, ]

    # Only include colours/labels for samples present in data
    present <- unique(plot_main$sample)
    cols_use <- SAMPLE_COLOURS[present]
    labs_use <- SAMPLE_LABELS[present]

    p <- ggplot(
        plot_main,
        aes(x = years, y = Ne, colour = sample, fill = sample)
    ) +

        # CI ribbons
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

        geom_step(linewidth = 1.0, lineend = "round") +

        scale_x_log10(
            limits       = c(X_MIN, X_MAX),
            labels       = label_scientific(),
            breaks       = c(1e4, 1e5, 1e6, 5e6),
            minor_breaks = NULL
        ) +
        scale_y_log10(
            labels       = label_comma(),
            breaks       = 10^(2:7),
            minor_breaks = NULL
        ) +
        annotation_logticks(sides = "bl", size = 0.3) +
        scale_colour_manual(values = cols_use, labels = labs_use, name = "Sample") +
        scale_fill_manual(values = cols_use, labels = labs_use, name = "Sample") +
        labs(
            title = paste0(
                "PSMC effective population size \u2014 ",
                GROUP_TITLES[[group_name]], "  |  ", setting_label
            ),
            subtitle = paste0(
                "\u03bc = ", mu_gen, " per generation  |  g = ", gen_time, " yr  |  ",
                "Mapped to Ardea insignis reference  |  ",
                "Shaded = 95% bootstrap CI\n",
                "Hilgers et al. 2024 (doi:10.1016/j.cub.2024.09.028): ",
                "trust only peaks robust to settings B & C"
            ),
            x = "Years before present",
            y = expression(paste("Effective population size  (", N[e], ")"))
        ) +
        theme_bw(base_size = 13) +
        theme(
            legend.position  = "bottom",
            legend.text      = element_text(size = 11),
            legend.title     = element_text(size = 11, face = "bold"),
            plot.title       = element_text(size = 13, face = "bold"),
            plot.subtitle    = element_text(size = 9, colour = "grey40"),
            panel.grid.major = element_line(colour = "grey88"),
            panel.grid.minor = element_blank(),
            axis.title       = element_text(size = 12)
        )

    pdf_out <- file.path(
        plot_dir,
        paste0("PSMC_outgroups_", group_name, "_", key, ".pdf")
    )
    png_out <- file.path(
        plot_dir,
        paste0("PSMC_outgroups_", group_name, "_", key, ".png")
    )
    suppressWarnings({
        ggsave(pdf_out, p, width = 10, height = 6)
        ggsave(png_out, p, width = 10, height = 6, dpi = 300)
    })
    cat(sprintf("  -> %s\n  -> %s\n", pdf_out, png_out))
    invisible(p)
}

# ── Run all combinations ──────────────────────────────────────────────────────
for (key in names(SETTINGS)) {
    cat(sprintf("\n=== Setting %s ===\n", key))
    for (grp in names(GROUPS)) {
        make_plot(GROUPS[[grp]], key, grp, SETTINGS[[key]])
    }
}

cat("\nDone.\n")
