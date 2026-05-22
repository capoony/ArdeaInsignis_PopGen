#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    cat("Usage: Rscript plot_paf_synteny.R <input.paf> <output.pdf>\n")
    quit(status = 1)
}

paf_file <- args[1]
out_pdf <- args[2]

cat("[INFO] Reading PAF:", paf_file, "\n")

col_names <- c(
    "qname", "qlen", "qstart", "qend", "strand",
    "tname", "tlen", "tstart", "tend", "nmatch", "alen", "mapq"
)
ali <- fread(paf_file, sep = "\t", fill = TRUE, select = 1:12, col.names = col_names)
cat("[INFO] Total alignments:", nrow(ali), "\n")

# Keep only chromosome-level refs (CM*) and high-quality alignments >= 50 kb
ali <- ali[grepl("^CM", tname) & mapq >= 1 & alen >= 50000]
cat("[INFO] After filtering (CM refs, alen>=50kb, mapq>=1):", nrow(ali), "\n")

# Order ref chromosomes by accession number
ref_order <- sort(unique(ali$tname))
ali[, tname := factor(tname, levels = ref_order)]

# For each contig: primary chromosome = ref with most aligned bases; order by ref + position
contig_primary <- ali[, .(
    primary_ref  = as.character(tname[which.max(alen)]),
    primary_tpos = as.numeric(median(tstart))
), by = qname]
contig_primary[, ref_rank := match(primary_ref, ref_order)]
setorder(contig_primary, ref_rank, primary_tpos)
contig_order <- contig_primary$qname

ali[, qname := factor(qname, levels = contig_order)]

# Cumulative query positions
contig_sizes <- ali[, .(qlen = qlen[1]), by = qname][match(contig_order, qname)]
contig_sizes[, cum_start := cumsum(shift(qlen, fill = 0))]
setkey(contig_sizes, qname)
ali[, x0 := contig_sizes[qname, cum_start] + qstart]
ali[, x1 := contig_sizes[qname, cum_start] + qend]

# Cumulative reference positions
ref_sizes <- ali[, .(tlen = tlen[1]), by = tname][match(ref_order, as.character(tname))]
ref_sizes[, cum_start := cumsum(shift(tlen, fill = 0))]
setkey(ref_sizes, tname)
ali[, y0 := ref_sizes[tname, cum_start] + tstart]
ali[, y1 := ref_sizes[tname, cum_start] + tend]

ali[, identity := nmatch / alen]

# Encode strand as hue family, identity as darkness within that family:
#   forward (+) -> light-to-dark blue   (low -> high identity)
#   reverse (-) -> light-to-dark red    (low -> high identity)
fwd_pal <- colorRampPalette(c("#deebf7", "#08306b")) # very light blue -> near-black navy
rev_pal <- colorRampPalette(c("#fee0d2", "#67000d")) # very light pink  -> near-black crimson

ali[, seg_color := {
    idx <- pmax(1L, pmin(100L, as.integer(identity * 99) + 1L))
    ifelse(strand == "+", fwd_pal(100)[idx], rev_pal(100)[idx])
}]

ref_breaks <- ref_sizes$cum_start
ref_mids <- ref_sizes[, cum_start + tlen / 2]
ref_labels_short <- sub("CM150(\\d+)\\.1", "Chr\\1", ref_order)
qry_breaks <- contig_sizes$cum_start
total_qlen <- sum(contig_sizes$qlen)
total_tlen <- sum(ref_sizes$tlen)

cat(
    "[INFO] Plotting", nrow(ali), "alignments across",
    length(contig_order), "contigs and", length(ref_order), "chromosomes\n"
)

p <- ggplot(ali) +
    geom_segment(aes(x = x0, xend = x1, y = y0, yend = y1, color = seg_color),
        linewidth = 1.0, alpha = 0.85
    ) +
    scale_color_identity() +
    geom_hline(yintercept = ref_breaks, color = "grey60", linewidth = 0.25) +
    geom_vline(xintercept = qry_breaks, color = "grey85", linewidth = 0.1) +
    scale_x_continuous(
        name = "Ardea insignis contigs (ordered by best-matching chromosome)",
        expand = c(0, 0), limits = c(0, total_qlen),
        labels = NULL, breaks = NULL
    ) +
    scale_y_continuous(
        name = "Egretta eulophotes chromosomes",
        breaks = ref_mids, labels = ref_labels_short,
        expand = c(0, 0), limits = c(0, total_tlen)
    ) +
    labs(
        title = "Synteny: Ardea insignis vs Egretta eulophotes",
        subtitle = sprintf(
            "%d alignments | %d contigs | blue = forward (+), red = reverse (-) | dark = high identity",
            nrow(ali), length(contig_order)
        )
    ) +
    theme_bw(base_size = 11) +
    theme(
        panel.grid = element_blank(),
        axis.text.y = element_text(size = 7),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40")
    )

out_png <- sub("\\.pdf$", ".png", out_pdf)

cat("[INFO] Writing PDF:", out_pdf, "\n")
ggsave(out_pdf, p, width = 16, height = 10)

cat("[INFO] Writing PNG:", out_png, "\n")
ggsave(out_png, p, width = 16, height = 10, dpi = 300)

cat("[DONE]\n")
