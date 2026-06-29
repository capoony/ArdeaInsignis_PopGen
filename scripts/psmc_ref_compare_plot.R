#!/usr/bin/env Rscript
# psmc_ref_compare_plot.R
#
# Compare outgroup PSMC trajectories for the same samples (Aher_1, Aher_2)
# under two mapping references:
#   1) A. insignis ragtag reference
#   2) A. cinerea reference
#
# One plot per PSMC setting (A/B/C), faceted by sample, with 95% bootstrap CI.
#
# Usage:
#   Rscript scripts/psmc_ref_compare_plot.R
# or:
#   Rscript scripts/psmc_ref_compare_plot.R <plot_dir_ains_ref> <plot_dir_acin_ref> <out_dir> <mu_per_gen> <gen_time>

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
plot_dir_ains <- if (length(args) >= 1) {
    args[1]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent_ains_ref/plots"
}
plot_dir_acin <- if (length(args) >= 2) {
    args[2]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_stringent/plots"
}
out_dir <- if (length(args) >= 3) {
    args[3]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups_ref_compare/plots"
}
mu_gen <- if (length(args) >= 4) as.numeric(args[4]) else 1.23e-8
gen_time <- if (length(args) >= 5) as.numeric(args[5]) else 10

stopifnot(!is.na(mu_gen), !is.na(gen_time))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

SAMPLES <- c("Aher_1", "Aher_2")
SAMPLE_LABELS <- c(
    "Aher_1" = "A. herodias 1 (SRR18034035)",
    "Aher_2" = "A. herodias 2 (SRR18034036)"
)

REFS <- c("Ains_ref", "Acin_ref")
REF_DIRS <- c(
    "Ains_ref" = plot_dir_ains,
    "Acin_ref" = plot_dir_acin
)
REF_LABELS <- c(
    "Ains_ref" = "Mapped to A. insignis (ragtag)",
    "Acin_ref" = "Mapped to A. cinerea"
)
REF_COLOURS <- c(
    "Ains_ref" = "#1B9E77",
    "Acin_ref" = "#D95F02"
)

SETTINGS <- list(
    A_default = "(A) Default  –p 4+25*2+4+6",
    B_split2  = "(B) Split-2  –p 2+2+25*2+4+6",
    C_split4  = "(C) Split-4  –p 1+1+1+1+25*2+4+6"
)

X_MIN <- 1e4
X_MAX <- 5e6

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

build_setting_data <- function(key) {
    main_rows <- list()
    ci_rows <- list()

    for (samp in SAMPLES) {
        for (ref in REFS) {
            dir_in <- REF_DIRS[[ref]]
            f0 <- file.path(dir_in, paste0(samp, "_", key, ".0.txt"))
            if (!file.exists(f0)) {
                message("  Missing main file: ", f0)
                next
            }

            d0 <- read_txt(f0)
            if (is.null(d0) || nrow(d0) == 0) next
            d0$sample <- samp
            d0$ref <- ref
            main_rows[[paste(samp, ref, sep = "__")]] <- d0

            pattern <- paste0("^", samp, "_", key, "\\.[1-9][0-9]*\\.txt$")
            bs_files <- list.files(dir_in, pattern = pattern, full.names = TRUE)

            if (length(bs_files) > 0) {
                ref_years <- sort(unique(d0$years[d0$years >= X_MIN]))
                bs_mat <- sapply(bs_files, function(f) {
                    d <- read_txt(f)
                    if (is.null(d) || nrow(d) == 0) {
                        return(rep(NA_real_, length(ref_years)))
                    }
                    d <- d[order(d$years), ]
                    approx(log10(d$years), d$Ne, xout = log10(ref_years), rule = 2)$y
                })
                if (is.null(dim(bs_mat))) bs_mat <- matrix(bs_mat, ncol = 1)

                ci_rows[[paste(samp, ref, sep = "__")]] <- data.frame(
                    sample = samp,
                    ref = ref,
                    years = ref_years,
                    Ne_lo = apply(bs_mat, 1, quantile, 0.025, na.rm = TRUE),
                    Ne_hi = apply(bs_mat, 1, quantile, 0.975, na.rm = TRUE),
                    stringsAsFactors = FALSE
                )
                cat(sprintf("    %s %s %s: %d bootstrap replicates\n", samp, ref, key, length(bs_files)))
            } else {
                cat(sprintf("    %s %s %s: no bootstrap files — CI ribbon omitted\n", samp, ref, key))
            }
        }
    }

    main_data <- do.call(rbind, Filter(Negate(is.null), main_rows))
    ci_data <- if (length(ci_rows) > 0) do.call(rbind, Filter(Negate(is.null), ci_rows)) else NULL
    list(main = main_data, ci = ci_data)
}

for (key in names(SETTINGS)) {
    cat(sprintf("\nSetting %s ...\n", key))
    dat <- build_setting_data(key)

    if (is.null(dat$main) || nrow(dat$main) == 0) {
        message("  No data for setting ", key, " — skipping")
        next
    }

    plot_main <- dat$main[dat$main$years >= X_MIN, ]
    plot_main$sample_label <- SAMPLE_LABELS[plot_main$sample]

    p <- ggplot(plot_main, aes(x = years, y = Ne, colour = ref, fill = ref)) +
        {
            if (!is.null(dat$ci) && nrow(dat$ci) > 0) {
                ci_plot <- dat$ci[dat$ci$years >= X_MIN, ]
                ci_plot$sample_label <- SAMPLE_LABELS[ci_plot$sample]
                geom_ribbon(
                    data = ci_plot,
                    aes(x = years, ymin = Ne_lo, ymax = Ne_hi, fill = ref, colour = NULL),
                    alpha = 0.16,
                    inherit.aes = FALSE
                )
            } else {
                NULL
            }
        } +
        geom_step(linewidth = 1.0, lineend = "round") +
        facet_wrap(~sample_label, ncol = 2) +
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
        scale_colour_manual(values = REF_COLOURS, labels = REF_LABELS, name = "Mapping reference") +
        scale_fill_manual(values = REF_COLOURS, labels = REF_LABELS, name = "Mapping reference") +
        labs(
            title = paste0("PSMC comparison across mapping references\n", SETTINGS[[key]]),
            subtitle = paste0(
                "\u03bc = ", mu_gen, " per generation  |  g = ", gen_time, " yr  |  ",
                "Aher samples only  |  Shaded = 95% bootstrap CI"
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
            axis.title       = element_text(size = 12),
            strip.text       = element_text(face = "bold")
        )

    pdf_out <- file.path(out_dir, paste0("PSMC_ref_compare_", key, ".pdf"))
    png_out <- file.path(out_dir, paste0("PSMC_ref_compare_", key, ".png"))

    suppressWarnings({
        ggsave(pdf_out, p, width = 12, height = 6)
        ggsave(png_out, p, width = 12, height = 6, dpi = 300)
    })
    cat(sprintf("  -> %s\n  -> %s\n", pdf_out, png_out))
}

cat("\nDone.\n")
