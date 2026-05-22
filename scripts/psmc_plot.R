#!/usr/bin/env Rscript
# psmc_plot.R  — overlay PSMC plot for three parameter settings + bootstrap CI
#
# Usage:
#   Rscript psmc_plot.R <psmc_dir> <bootstrap_dir> <plot_dir> \
#                       <sample_id> <mu_per_gen> <generation_time>
#
# Reads the pre-computed <sample>_<setting>.<i>.txt files produced by
# psmc_plot.pl -R (file 0 = main run, 1..N = bootstrap replicates).
# Columns: years  Ne  pi  seg1  seg2  (already correctly scaled)

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
psmc_dir <- args[1] # kept for API compatibility
boot_dir <- args[2] # kept for API compatibility
plot_dir <- args[3]
sample_id <- args[4]
mu_gen <- as.numeric(args[5])
gen_time <- as.numeric(args[6])

stopifnot(!is.na(mu_gen), !is.na(gen_time))

settings_map <- c(
    "A_default" = "(A) Default  -p 4+25*2+4+6",
    "B_split2"  = "(B) Split-2  -p 2+2+25*2+4+6  [recommended]",
    "C_split4"  = "(C) Split-4  -p 1+1+1+1+25*2+4+6"
)
colours <- c(
    "A_default" = "#D95F02",
    "B_split2"  = "#1B9E77",
    "C_split4"  = "#7570B3"
)

read_txt <- function(f) {
    d <- read.table(f,
        header = FALSE, sep = "\t",
        col.names = c("years", "Ne_x1e4", "pi", "seg1", "seg2"),
        stringsAsFactors = FALSE
    )
    d$Ne <- d$Ne_x1e4 * 1e4 # psmc_plot.pl stores Ne in units of x10^4
    d <- d[is.finite(d$years) & is.finite(d$Ne) & d$Ne > 0, ]
    d
}

# Main results (index 0)
main_list <- lapply(names(settings_map), function(k) {
    f <- file.path(plot_dir, paste0(sample_id, "_", k, ".0.txt"))
    if (!file.exists(f)) {
        message("  Missing: ", f)
        return(NULL)
    }
    d <- read_txt(f)
    if (nrow(d) == 0) {
        return(NULL)
    }
    d$setting <- k
    d
})
main_data <- do.call(rbind, Filter(Negate(is.null), main_list))

if (is.null(main_data) || nrow(main_data) == 0) {
    stop(
        "No .0.txt data found in: ", plot_dir,
        "\n  Run psmc_plot.pl with -R to keep temporary files."
    )
}

main_data$label <- settings_map[main_data$setting]
cat(sprintf(
    "  Main data: %d rows across %d settings\n",
    nrow(main_data), length(unique(main_data$setting))
))

# Bootstrap replicates (indices 1..N)
bs_list <- lapply(names(settings_map), function(k) {
    pattern <- paste0("^", sample_id, "_", k, "\\.[1-9][0-9]*\\.txt$")
    files <- list.files(plot_dir, pattern = pattern, full.names = TRUE)
    if (length(files) == 0) {
        return(NULL)
    }
    do.call(rbind, lapply(seq_along(files), function(i) {
        d <- tryCatch(read_txt(files[i]), error = function(e) NULL)
        if (is.null(d) || nrow(d) == 0) {
            return(NULL)
        }
        d$setting <- k
        d$rep_id <- i
        d
    }))
})
bs_data <- do.call(rbind, Filter(Negate(is.null), bs_list))

# Bootstrap CI (interpolated onto main time grid)
if (!is.null(bs_data) && nrow(bs_data) > 0) {
    cat(sprintf("  Bootstrap data: %d rows\n", nrow(bs_data)))
    ci_data <- do.call(rbind, lapply(names(settings_map), function(k) {
        ref_years <- sort(unique(main_data$years[main_data$setting == k & main_data$years > 0]))
        if (length(ref_years) == 0) {
            return(NULL)
        }
        bs_k <- bs_data[bs_data$setting == k & bs_data$years > 0, ]
        rep_ids <- unique(bs_k$rep_id)
        if (length(rep_ids) == 0) {
            return(NULL)
        }
        mat <- sapply(rep_ids, function(r) {
            d <- bs_k[bs_k$rep_id == r, ]
            d <- d[order(d$years), ]
            approx(log10(d$years), d$Ne, xout = log10(ref_years), rule = 2)$y
        })
        if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1)
        data.frame(
            setting = k, label = settings_map[k], years = ref_years,
            Ne_lo = apply(mat, 1, quantile, 0.025, na.rm = TRUE),
            Ne_hi = apply(mat, 1, quantile, 0.975, na.rm = TRUE),
            stringsAsFactors = FALSE
        )
    }))
} else {
    cat("  No bootstrap .txt files found.\n")
    ci_data <- NULL
}

# Trim to years >= 10000, matching psmc_plot.pl default x minimum (-x 10000)
X_MIN <- 1e4
X_MAX <- 5e6
plot_data <- main_data[main_data$years >= X_MIN, ]
Ne_max <- max(plot_data$Ne, na.rm = TRUE)

p <- ggplot(plot_data, aes(x = years, y = Ne, colour = setting)) +
    scale_x_log10(limits = c(X_MIN, X_MAX), labels = scales::label_scientific()) +
    scale_y_log10(labels = scales::label_comma()) +
    labs(
        title = paste0(sample_id, " — PSMC effective population size"),
        subtitle = paste0(
            "mu = ", mu_gen, " per generation | g = ", gen_time, " yr\n",
            "Peaks present ONLY in setting (A) are likely ARTEFACTS\n",
            "(Hilgers et al. 2024, doi:10.1016/j.cub.2024.09.028)"
        ),
        x = "Years before present",
        y = expression(paste("Effective population size (", N[e], ")"))
    ) +
    scale_colour_manual(
        values = colours, name = "Parameter setting",
        labels = settings_map
    ) +
    scale_fill_manual(
        values = colours, name = "Parameter setting",
        labels = settings_map
    )

if (!is.null(ci_data) && nrow(ci_data) > 0) {
    ci_plot <- ci_data[ci_data$years >= X_MIN, ]
    p <- p + geom_ribbon(
        data = ci_plot,
        aes(x = years, ymin = Ne_lo, ymax = Ne_hi, fill = setting, colour = NULL),
        alpha = 0.15, inherit.aes = FALSE
    )
}

p <- p +
    geom_step(linewidth = 0.9) +
    theme_bw(base_size = 13) +
    theme(
        legend.position = "bottom", legend.text = element_text(size = 10),
        plot.subtitle = element_text(size = 9)
    )

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
pdf_out <- file.path(plot_dir, paste0(sample_id, "_PSMC_comparison.pdf"))
png_out <- file.path(plot_dir, paste0(sample_id, "_PSMC_comparison.png"))

suppressWarnings({
    ggsave(pdf_out, p, width = 12, height = 7)
    ggsave(png_out, p, width = 12, height = 7, dpi = 300)
})

cat("Overlay plot written to:", plot_dir, "\n")
cat(" ", pdf_out, "\n")
cat(" ", png_out, "\n")
