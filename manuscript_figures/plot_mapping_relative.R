#!/usr/bin/env Rscript
# Relative assigned counts for the paper.
# Input: pooled mapping count comparison TSV.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=2L) stop("Usage: Rscript plot_mapping_relative.R MAPPING_COMPARISON.tsv OUTPUT_DIR")
input <- args[1]
outdir <- args[2]
if (!file.exists(input)) stop("Missing input TSV: ",input)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

base <- 'genome_default'
canonical <- 'canonical_pad5_default'
strict <- 'genome_strict_NH1'
required <- c('feature', 'n_samples', base, canonical, strict)
d <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(required %in% names(d))) stop('Missing columns: ', paste(setdiff(required, names(d)), collapse = ', '))
# Standardize fragment identifiers without modifying counts.
d$feature[d$feature == 'svtRNA1-3b'] <- 'svtRNA1-3a'
d <- d[order(d$feature, method = 'radix'), , drop = FALSE]
stopifnot(nrow(d) == 17L, !anyNA(d$feature), !anyDuplicated(d$feature),
          all(nzchar(d$feature)), all(d$n_samples == 23))
for (col in c(base, canonical, strict)) {
  if (!is.numeric(d[[col]]) || any(!is.finite(d[[col]])) || any(d[[col]] < 0)) stop('Invalid counts in ', col)
}
if (any(d[[base]] <= 0)) stop('Original count must be positive for all features.')

method_labels <- setNames(c('Genomic mapping (default)', 'Precursor mapping (5-nt flanks)',
                            'Single mapped reads only'), c(base, canonical, strict))
method_colors <- setNames(c('#777777', '#2ca02c', '#1f77b4'), c(base, canonical, strict))
threshold <- 1.5
label_threshold <- 1.5
# Order features alphabetically from top to bottom.
n <- nrow(d)
y_center <- rev(seq_len(n))
family <- sub('[a-z]+$', '', d$feature)
separators <- (head(y_center, -1L) + tail(y_center, -1L)) / 2
separators <- separators[head(family, -1L) != tail(family, -1L)]

# Set axis limits with sufficient space for numeric labels.
max_ratio <- max(1, d[[canonical]] / d[[base]], d[[strict]] / d[[base]])
x_max <- max(5.85, max_ratio + 0.65)
make_plot <- function(methods, stem) {
  # Explicit positions preserve the order and alignment of zero-count ticks.
  spacing <- if (length(methods) == 3L) 0.23 else 0.31
  long <- do.call(rbind, lapply(seq_along(methods), function(i) {
    m <- methods[i]
    data.frame(feature = d$feature, method = m,
               y = y_center + ((length(methods) + 1) / 2 - i) * spacing,
               relative = d[[m]] / d[[base]], stringsAsFactors = FALSE)
  }))
  long$method <- factor(long$method, levels = methods)
  zeros <- long[long$relative == 0, , drop = FALSE]
  labels <- long[long$method == canonical & long$relative >= label_threshold, , drop = FALSE]
  p <- ggplot(long, aes(x = relative, y = y, fill = method)) +
    geom_hline(yintercept = separators, colour = 'grey82', linewidth = 0.35) +
    geom_col(orientation = 'y', width = spacing * 0.89, position = 'identity') +
    geom_point(data = zeros, aes(colour = method), shape = 124, size = 2.3, show.legend = FALSE) +
    geom_vline(xintercept = threshold, colour = 'grey25', linetype = 'dashed', linewidth = 0.55) +
    geom_text(data = labels, aes(x = relative + 0.065, label = sprintf('%.2f\u00d7', relative)),
              hjust = 0, size = 3.3, show.legend = FALSE) +
    scale_fill_manual(values = method_colors, breaks = methods, labels = unname(method_labels[methods]), name = NULL) +
    scale_colour_manual(values = method_colors, guide = 'none') +
    scale_y_continuous(breaks = seq_len(n), labels = rev(d$feature), expand = expansion(add = 0)) +
    scale_x_continuous(breaks = sort(unique(c(seq(0, floor(x_max), 1), threshold))),
                       labels = function(x) paste0(format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE), '\u00d7'),
                       expand = expansion(add = 0)) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0.45, n + 0.55), clip = 'off') +
    labs(x = 'Relative assigned count (whole genome = 1\u00d7)', y = NULL) +
    guides(fill = guide_legend(nrow = if (length(methods) == 3L) 2 else 1, byrow = TRUE)) +
    theme_classic(base_size = 11) +
    theme(panel.grid.major.x = element_line(colour = 'grey90', linewidth = 0.3),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          axis.text = element_text(colour = 'black'),
          axis.title.x = element_text(margin = margin(t = 10)),
          legend.position = 'top', legend.justification = 'left',
          legend.key.size = grid::unit(0.42, 'cm'), legend.text = element_text(size = 10),
          plot.margin = margin(8, 15, 8, 10))
  ggsave(file.path(outdir, paste0(stem, '.pdf')), p, width = 8.3, height = 10.2, device = if (capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf, bg = 'white')
  ggsave(file.path(outdir, paste0(stem, '.png')), p, width = 8.3, height = 10.2, dpi = 300, bg = 'white')
}
make_plot(c(base, canonical), 'svtRNA_canonical_vs_genome_paper')
# Retain source counts, calculated ratios and available single-best counts in the output table.
cols <- c(base, strict, intersect('genome_single_best', names(d)), canonical)
audit <- d[, c('feature', intersect(c('source_identifier','historical_identifier'), names(d)), 'n_samples', cols), drop = FALSE]
for (col in cols) audit[[paste0(col, '_fold')]] <- d[[col]] / d[[base]]
write.table(audit, file.path(outdir, 'svtRNA_canonical_comparison_values.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
message('Comparison figures and audit table: ', normalizePath(outdir))
