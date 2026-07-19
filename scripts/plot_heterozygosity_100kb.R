suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(scales)
    library(grid)
})

# Configuration
WD <- "/media/inter/mkapun/projects/ArdeaInsignis_PopGen"
vcf_files <- c(
    Ains_04 = file.path(WD, "results/PopGen/ROH/vcf/Ains_04.vcf.gz"),
    Ains_1_2 = file.path(WD, "results/PopGen/ROH/vcf/Ains_1_2.vcf.gz"),
    Aher_1 = file.path(WD, "results/PopGen/ROH_outgroups/vcf/Aher_1.vcf.gz"),
    Aher_2 = file.path(WD, "results/PopGen/ROH_outgroups/vcf/Aher_2.vcf.gz")
)
window_size <- 100000 # 100kb

# Read reference contig lengths
fai <- file.path(WD, "results/PopGen/mapping/ragtag.scaffold.bgz.fa.gz.fai")
contig_lengths <- read.table(fai, header = FALSE, stringsAsFactors = FALSE)
colnames(contig_lengths) <- c("chrom", "length", "offset", "offset2", "offset3")
contig_lengths$length <- as.numeric(contig_lengths$length)

# Keep only major CM150* pseudochromosomes (length > 100kb)
major_chroms <- contig_lengths[grep("^CM150", contig_lengths$chrom) & contig_lengths$length > 100000, ]
major_chroms <- major_chroms[order(-major_chroms$length), ]
chrom_order <- major_chroms$chrom

cat("Major pseudochromosomes (", nrow(major_chroms), "):\n", sep = "")
print(major_chroms)

# Process each sample
bcftools <- "/opt/bioinformatics/bcftools-1.16/bcftools"

all_data <- list()

for (sample_name in names(vcf_files)) {
    vcf <- vcf_files[sample_name]
    cat("Processing", sample_name, "from", vcf, "\n")

    # Extract only 0/1 genotypes: CHROM, POS, GT
    # Use awk to filter lines where GT == "0/1"
    het_file <- file.path(WD, "results/PopGen/het_positions", paste0(sample_name, "_het.txt"))
    dir.create(dirname(het_file), showWarnings = FALSE, recursive = TRUE)

    if (!file.exists(het_file)) {
        cat("  Extracting het positions...\n")
        cmd <- paste0(
            bcftools, " query -f '%CHROM\\t%POS\\n' ", vcf,
            " | awk -v w=", window_size, " '$3==\"0/1\" {print $1, $2}' > ", het_file
        )
        # Use the proper approach: filter for GT=0/1
        system(paste0(
            bcftools, " query -f '[%CHROM\\t%POS\\t%GT\\n]' ", vcf,
            " | awk '$3==\"0/1\" {print $1, $2}' > ", het_file
        ))
    }

    # Read het positions
    het <- read.table(het_file, header = FALSE, stringsAsFactors = FALSE)
    colnames(het) <- c("chrom", "pos")

    # Filter to major chromosomes only
    het <- het[het$chrom %in% chrom_order, ]

    if (nrow(het) == 0) {
        cat("  Warning: no het sites found for", sample_name, "\n")
        next
    }

    cat("  Found", nrow(het), "het sites\n")

    # Convert chrom to ordered factor
    het$chrom <- factor(het$chrom, levels = chrom_order)

    # Bin into windows
    het$window <- floor((het$pos - 1) / window_size) * window_size + window_size / 2

    # Count per window per chromosome
    window_counts <- het %>%
        group_by(chrom, window) %>%
        summarise(n = n(), .groups = "drop") %>%
        mutate(sample = sample_name)

    all_data[[sample_name]] <- window_counts
}

# Combine all samples
combined <- bind_rows(all_data)

# Add chromosome lengths for facet widths
chrom_lengths_df <- major_chroms %>%
    select(chrom, length) %>%
    mutate(chrom = factor(chrom, levels = chrom_order))

combined <- merge(combined, chrom_lengths_df, by = "chrom", all.x = TRUE)

# Create the plot
cat("Creating plot...\n")

# Calculate relative chromosome widths for facet layout
chrom_widths <- major_chroms$length / max(major_chroms$length)

p <- ggplot(combined, aes(x = window, y = n, group = chrom)) +
    geom_line(color = "steelblue", linewidth = 0.3) +
    scale_x_continuous(labels = function(x) paste0(x / 1e6, "Mb")) +
    scale_y_continuous(trans = "log1p", labels = comma) +
    facet_grid(sample ~ chrom, scales = "free", space = "free_x") +
    labs(
        title = "Heterozygosity density across major pseudochromosomes",
        subtitle = "100 kb windows | 0/1 genotype count",
        x = "Chromosomal position",
        y = "Heterozygous sites per window"
    ) +
    theme_bw(base_size = 10) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        axis.text.y = element_text(size = 7),
        strip.text.x = element_text(size = 7, angle = 90),
        strip.text.y = element_text(size = 8),
        panel.spacing = unit(0.5, "lines")
    )

out_prefix <- file.path(WD, "results/PopGen/ROH/plots/het_density_100kb")

ggsave(paste0(out_prefix, ".pdf"), p, width = 30, height = 10, limitsize = FALSE)
ggsave(paste0(out_prefix, ".png"), p, width = 30, height = 10, dpi = 300, limitsize = FALSE)

cat("Plot saved to:", out_prefix, "\n")

# Calculate per-sample statistics
cat("\n=== Per-sample heterozygosity statistics (100kb windows) ===\n")

stats_list <- list()

for (sample_name in names(vcf_files)) {
    if (sample_name %in% names(all_data)) {
        sample_data <- all_data[[sample_name]]

        # Get all possible windows per chromosome (including zeros)
        all_windows <- expand.grid(
            chrom = chrom_order,
            window = seq(window_size / 2, max(major_chroms$length), by = window_size)
        )
        colnames(all_windows) <- c("chrom", "window")

        # Merge with observed data
        sample_full <- merge(all_windows, sample_data[, c("chrom", "window", "n")],
            by = c("chrom", "window"), all.x = TRUE
        )
        sample_full$n[is.na(sample_full$n)] <- 0

        n_windows <- nrow(sample_full)
        mean_het <- mean(sample_full$n)
        median_het <- median(sample_full$n)
        sd_het <- sd(sample_full$n)
        cv <- if (mean_het > 0) sd_het / mean_het else Inf

        # Proportion of different window types
        prop_zero <- sum(sample_full$n == 0) / n_windows
        prop_low <- sum(sample_full$n <= 1) / n_windows # 0 or 1 het sites

        # Longest run of zero/low windows per chromosome
        max_zero_run <- 0
        max_low_run <- 0

        for (chrom_name in chrom_order) {
            chrom_data <- sample_full[sample_full$chrom == chrom_name, ]
            if (nrow(chrom_data) == 0) next

            # Zero runs
            zero_runs <- rle(chrom_data$n == 0)
            if (any(zero_runs$values)) {
                max_zero_run <- max(max_zero_run, max(zero_runs$lengths[zero_runs$values]))
            }

            # Low runs (0 or 1)
            low_runs <- rle(chrom_data$n <= 1)
            if (any(low_runs$values)) {
                max_low_run <- max(max_low_run, max(low_runs$lengths[low_runs$values]))
            }
        }

        stats_list[[sample_name]] <- data.frame(
            sample = sample_name,
            total_windows = n_windows,
            mean_het = mean_het,
            median_het = median_het,
            sd_het = sd_het,
            cv = cv,
            prop_zero = prop_zero,
            prop_low = prop_low,
            max_zero_run = max_zero_run,
            max_low_run = max_low_run,
            stringsAsFactors = FALSE
        )

        cat(sprintf(
            "  %-10s: mean=%.2f, median=%.1f, sd=%.2f, CV=%.3f, zero=%.1f%%, low=%.1f%%, max_zero_run=%d, max_low_run=%d\n",
            sample_name, mean_het, median_het, sd_het, cv,
            prop_zero * 100, prop_low * 100, max_zero_run, max_low_run
        ))
    }
}

# Combine and save statistics
stats_df <- bind_rows(stats_list)

stats_file <- file.path(WD, "results/PopGen/ROH/het_statistics_100kb.txt")
write.table(stats_df, stats_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nStatistics saved to:", stats_file, "\n")
