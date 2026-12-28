#!/usr/bin/env Rscript
# Scatter comparison of pooled mapping counts.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=2L) stop("Usage: Rscript plot_mapping_scatter.R MAPPING_COMPARISON.tsv OUTPUT_DIR")
input <- args[1]
outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c('feature','n_samples','genome_default','canonical_pad5_default') %in% names(d)))
d$feature[d$feature == 'svtRNA1-3b'] <- 'svtRNA1-3a'
stopifnot(nrow(d) == 17L, !anyNA(d$feature), !anyDuplicated(d$feature), all(d$n_samples == 23),
          all(is.finite(d$genome_default)), all(d$genome_default > 0),
          all(is.finite(d$canonical_pad5_default)), all(d$canonical_pad5_default >= 0))
d <- d[order(d$feature), , drop = FALSE]
# Precursor family palette.
palette <- c('vtRNA1-1' = '#9F4640', 'vtRNA1-2' = '#7EA860',
             'vtRNA1-3' = '#93B0E6', 'vtRNA2-1' = '#395A92')
d$precursor <- factor(sub('^s', '', sub('[a-z]+$', '', d$feature)), levels = names(palette))
stopifnot(!anyNA(d$precursor))
# Use raw count ratios (not ratios after adding 1).
threshold <- 1.5
d$ratio <- d$canonical_pad5_default / d$genome_default
d$marked <- d$ratio >= threshold | d$ratio <= 1 / threshold

plot_scatter <- function(base) {
  q <- d
  q$x <- log(q$genome_default + 1, base = base)
  q$y <- log(q$canonical_pad5_default + 1, base = base)
  q$label <- ''
  lim <- c(0, ceiling(max(q$x, q$y) + 0.25))
  # Exact raw-count fold-change boundaries in log_base(counts + 1) coordinates.
  # A fixed-width band of +/- log_base(1.5) would instead apply to counts + 1.
  band <- data.frame(x = seq(lim[1], lim[2], length.out = 1001L))
  genome <- base^band$x - 1
  band$lower <- log(genome / threshold + 1, base = base)
  band$upper <- log(genome * threshold + 1, base = base)
  q$band_lower <- log(q$genome_default / threshold + 1, base = base)
  q$band_upper <- log(q$genome_default * threshold + 1, base = base)
  stopifnot(all(q$marked == (q$y >= q$band_upper | q$y <= q$band_lower)))

  p <- ggplot(q, aes(x = x, y = y)) +
    geom_ribbon(data = band, aes(x = x, ymin = lower, ymax = upper),
                inherit.aes = FALSE, fill = 'grey75', alpha = 0.45) +
    geom_abline(slope = 1, intercept = 0, linetype = 'dashed',
                colour = 'grey40', linewidth = 0.55) +
    geom_point(aes(colour = precursor), size = 3.4, alpha = 0.95) +
    scale_colour_manual(values = palette, drop = FALSE, name = NULL) +
    scale_x_continuous(breaks = seq(lim[1], lim[2], 1), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq(lim[1], lim[2], 1), expand = expansion(mult = 0)) +
    coord_fixed(ratio = 1, xlim = lim, ylim = lim) +
    labs(x = sprintf('Genomic mapping\u2003log%d(counts+1)', base),
         y = sprintf('Precursor mapping\u2003log%d(counts+1)', base)) +
    theme_bw(base_size = 11, base_family = "Helvetica") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = 'grey92', linewidth = 0.3),
          axis.text = element_text(colour = 'black'), legend.position = 'top',
          legend.justification = 'center', plot.margin = margin(9, 12, 9, 9))
  suffix <- if (base == 2) '_log2' else ''
  stem <- file.path(outdir, paste0('svtRNA_canonical_vs_genome_scatter', suffix))
  ggsave(paste0(stem, '.pdf'), p, width = 7, height = 7,
         device = if (capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf,
         bg = 'white')
  ggsave(paste0(stem, '.png'), p, width = 7, height = 7, dpi = 300, bg = 'white')
  audit <- q[, c('feature','precursor','n_samples','genome_default','canonical_pad5_default',
                 'x','y','ratio','marked','band_lower','band_upper','label')]
  write.table(audit, paste0(stem, '_values.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
  print(audit[audit$marked, c('feature','genome_default','canonical_pad5_default','ratio')], row.names = FALSE)
  message('Scatter plot: ', stem)
  invisible(p)
}

plot_scatter(2)
