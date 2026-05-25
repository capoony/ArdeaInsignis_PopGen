#!/usr/bin/env Rscript
# psmc_all_species_plot.R
#
# Plots all 9 PSMC samples on a single figure per setting (A / B / C):
#   A. insignis   — Ains_04     (Illumina)
#   A. insignis   — Ains_1_2    (Illumina)
#   A. insignis   — Ardea_insignis (ONT)
#   A. herodias   — Aher_1
#   A. herodias   — Aher_2
#   A. cinerea    — Acin_1
#   A. cinerea    — Acin_2
#
# Bootstrap 95% CI ribbons included where available.
#
# Usage:
#   Rscript scripts/psmc_all_species_plot.R
# or with custom args:
#   Rscript scripts/psmc_all_species_plot.R <ains_dir> <outgroup_dir> <mu> <gen>

suppressPackageStartupMessages({
    library(ggplot2)
    library(scales)
})

# ── Parameters ────────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
ains_dir <- if (length(args) >= 1) {
    args[1]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC/plots"
}
out_dir <- if (length(args) >= 2) {
    args[2]
} else {
    "/media/inter/mkapun/projects/ArdeaInsignis_PopGen/results/PopGen/PSMC_outgroups/plots"
}
mu_gen <- if (length(args) >= 3) as.numeric(args[3]) else 1.23e-8
gen_time <- if (length(args) >= 4) as.numeric(args[4]) else 10

# Where to save combined plots (alongside outgroup plots)
save_dir <- out_dir

SETTINGS <- list(
    A_default = "(A) Default \u2013p 4+25*2+4+6  [comparison only]",
    B_split2  = "(B) Split-2 \u2013p 2+2+25*2+4+6  [recommended]",
    C_split4  = "(C) Split-4 \u2013p 1+1+1+1+25*2+4+6  [severe decline test]"
)

# ── Sample definitions ────────────────────────────────────────────────────────
# Each entry: list(dir, colour, label, species)
SAMPLES <- list(
    Ains_04 = list(
        dir     = ains_dir,
        colour  = "#1B9E77",
        label   = "A. insignis \u2013 yellow (Illumina)",
        species = "A. insignis"
    ),
    Ains_1_2 = list(
        dir     = ains_dir,
        colour  = "#66A61E",
        label   = "A. insignis \u2013 Yellow left leg (Illumina)",
        species = "A. insignis"
    ),
    Ardea_insignis = list(
        dir     = ains_dir,
        colour  = "#E6AB02",
        label   = "A. insignis \u2013 yellow (ONT)",
        species = "A. insignis"
    ),
    Aher_1 = list(
        dir     = out_dir,
        colour  = "#7570B3",
        label   = "A. herodias 1  (SRR18034035)",
        species = "A. herodias"
    ),
    Aher_2 = list(
        dir     = out_dir,
        colour  = "#B3B3CC",
        label   = "A. herodias 2  (SRR18034036)",
        species = "A. herodias"
    ),
    Acin_1 = list(
        dir     = out_dir,
        colour  = "#D95F02",
        label   = "A. cinerea 1  (SRR18034047)",
        species = "A. cinerea"
    ),
    Acin_2 = list(
        dir     = out_dir,
        colour  = "#FC8D62",
        label   = "A. cinerea 2  (SRR31729374)",
        species = "A. cinerea"
    )
)

X_MIN <- 1e4
X_MAX <- 5e6

# ── Helper: read one txt file ─────────────────────────────────────────────────
read_txt <- function(f) {
    tryCatch(
        {
            d <- read.table(f,
                header = FALSE, sep = "\t",
                col.names = c("years", "Ne_x1e4", "pi", "seg1", "seg2"),
                stringsAsFactors = FALSE
            )
            d$Ne <- d$Ne_x1e4 * 1e4
            d[is.finite(d$years) & is.finite(d$Ne) & d$Ne > 0, ]
        },
        error = function(e) NULL
    )
}

# ── Build data for one setting ────────────────────────────────────────────────
build_data <- function(key) {
    main_rows <- list()
    ci_rows <- list()

    for (sname in names(SAMPLES)) {
        s <- SAMPLES[[sname]]
        f0 <- file.path(s$dir, paste0(sname, "_", key, ".0.txt"))
        if (!file.exists(f0)) {
            message("  Missing: ", f0)
            next
        }
        d0 <- read_txt(f0)
        if (is.null(d0) || nrow(d0) == 0) next
        d0$sample <- sname
        d0$label <- s$label
        d0$species <- s$species
        d0$colour <- s$colour
        main_rows[[sname]] <- d0

        # Bootstrap CI
        pattern <- paste0("^", sname, "_", key, "\\.[1-9][0-9]*\\.txt$")
        bs_files <- list.files(s$dir, pattern = pattern, full.names = TRUE)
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
            ci_rows[[sname]] <- data.frame(
                sample = sname,
                label = s$label,
                species = s$species,
                colour = s$colour,
                years = ref_years,
                Ne_lo = apply(bs_mat, 1, quantile, 0.025, na.rm = TRUE),
                Ne_hi = apply(bs_mat, 1, quantile, 0.975, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
            cat(sprintf(
                "    %s %s: %d bootstrap replicates\n",
                sname, key, length(bs_files)
            ))
        } else {
            cat(sprintf("    %s %s: no bootstrap files\n", sname, key))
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

    dat <- build_data(key)
    if (is.null(dat$main) || nrow(dat$main) == 0) {
        message("  No data — skipping")
        next
    }

    plot_main <- dat$main[dat$main$years >= X_MIN, ]

    # Build named colour + label vectors in sample order
    present <- unique(plot_main$sample)
    col_map <- setNames(
        sapply(present, function(s) SAMPLES[[s]]$colour),
        sapply(present, function(s) SAMPLES[[s]]$label)
    )
    label_map <- setNames(
        sapply(present, function(s) SAMPLES[[s]]$label),
        present
    )

    # Recode sample → display label for ggplot
    plot_main$display <- label_map[plot_main$sample]
    plot_main$display <- factor(plot_main$display, levels = unname(label_map))

    p <- ggplot(plot_main, aes(
        x = years, y = Ne,
        colour = display, fill = display
    )) +

        # Species background bands
        annotate("rect",
            xmin = X_MIN, xmax = X_MAX,
            ymin = 1e2, ymax = Inf, alpha = 0
        ) +

        # CI ribbons
        {
            if (!is.null(dat$ci) && nrow(dat$ci) > 0) {
                ci_plot <- dat$ci[dat$ci$years >= X_MIN, ]
                ci_plot$display <- label_map[ci_plot$sample]
                ci_plot$display <- factor(ci_plot$display, levels = unname(label_map))
                geom_ribbon(
                    data = ci_plot,
                    aes(
                        x = years, ymin = Ne_lo, ymax = Ne_hi,
                        fill = display, colour = NULL
                    ),
                    alpha = 0.15, inherit.aes = FALSE
                )
            } else {
                NULL
            }
        } +
        geom_step(linewidth = 0.9, lineend = "round") +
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
        scale_colour_manual(values = col_map, name = "Sample") +
        scale_fill_manual(values = col_map, name = "Sample") +
        labs(
            title = paste0(
                "PSMC effective population size \u2014 all species  |  ",
                SETTINGS[[key]]
            ),
            subtitle = paste0(
                "\u03bc = ", mu_gen, " per generation  |  g = ", gen_time,
                " yr  |  All samples mapped to A. insignis reference  |  ",
                "Shaded = 95% bootstrap CI\n",
                "Hilgers et al. 2024 (doi:10.1016/j.cub.2024.09.028): ",
                "trust only peaks robust to settings B & C"
            ),
            x = "Years before present",
            y = expression(paste("Effective population size  (", N[e], ")"))
        ) +
        theme_bw(base_size = 13) +
        theme(
            legend.position  = "right",
            legend.text      = element_text(size = 10),
            legend.title     = element_text(size = 10, face = "bold"),
            plot.title       = element_text(size = 13, face = "bold"),
            plot.subtitle    = element_text(size = 9, colour = "grey40"),
            panel.grid.major = element_line(colour = "grey88"),
            panel.grid.minor = element_blank(),
            axis.title       = element_text(size = 12)
        )

    pdf_out <- file.path(save_dir, paste0("PSMC_all_species_", key, ".pdf"))
    png_out <- file.path(save_dir, paste0("PSMC_all_species_", key, ".png"))
    suppressWarnings({
        ggsave(pdf_out, p, width = 13, height = 6)
        ggsave(png_out, p, width = 13, height = 6, dpi = 300)
    })
    cat(sprintf("  -> %s\n  -> %s\n", pdf_out, png_out))
}

cat("\nDone.\n")
