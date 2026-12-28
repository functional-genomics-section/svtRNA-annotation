#!/usr/bin/env Rscript
# Plot the relative contributions of nested primary-record subsets.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)!=2L) stop("Usage: Rscript plot_mapping_ambiguity.R MAPPING_AMBIGUITY.tsv OUTPUT_DIR")
input <- args[1]
outdir <- args[2]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE)
cols <- c('strict_unique_percent', 'multiple_one_best_percent', 'equal_best_percent')
stopifnot(all(c('Geneid', cols, 'B_all_primary_pooled','C_single_best_pooled','D_strict_NH1_pooled') %in% names(d)))
d$source_identifier <- d$Geneid
d$Geneid[d$Geneid == 'svtRNA1-3b'] <- 'svtRNA1-3a'
stopifnot(nrow(d) == 17L, !anyNA(d$Geneid), !anyDuplicated(d$Geneid))
B <- d$B_all_primary_pooled; C <- d$C_single_best_pooled; D <- d$D_strict_NH1_pooled
stopifnot(all(is.finite(B) & is.finite(C) & is.finite(D)), all(B > 0 & D >= 0 & D <= C & C <= B))
# Verify the existing percentages, not a different calculation or denominator.
expected <- cbind(100*D/B, 100*(C-D)/B, 100*(B-C)/B)
stopifnot(max(abs(as.matrix(d[,cols])-expected)) < 1e-7)
# Feature order (bottom to top).
order_original <- c('svtRNA1-2c','svtRNA1-2e','svtRNA1-1g','svtRNA1-3a','svtRNA1-1f',
                    'svtRNA1-2b','svtRNA1-1d','svtRNA1-2d','svtRNA1-1a','svtRNA1-1b',
                    'svtRNA2-1a','svtRNA2-1b','svtRNA2-1d','svtRNA1-1c','svtRNA1-2a','svtRNA1-1e','svtRNA2-1c')
stopifnot(setequal(d$Geneid, order_original))
d <- d[match(order_original,d$Geneid), , drop = FALSE]
labels <- c('Only one reported genomic placement','Multiple placements, unique best score','Multiple equal-best placements')
colors <- setNames(c('#1f77b4','#ff7f0e','#2ca02c'), labels)
# Use explicit rectangle boundaries to avoid accidental reversal of stack order.
mat <- as.matrix(d[,cols]); ends <- t(apply(mat, 1L, cumsum)); starts <- cbind(0, ends[,1:2,drop=FALSE])
long <- do.call(rbind, lapply(seq_along(cols), function(i) {
  data.frame(y = seq_len(nrow(d)), start = starts[,i], end = ends[,i], category = labels[i])
}))
long$category <- factor(long$category, levels = labels)
p <- ggplot(long) +
  geom_rect(aes(xmin = start, xmax = end, ymin = y - 0.365, ymax = y + 0.365, fill = category)) +
  scale_fill_manual(values = colors, breaks = labels, name = NULL) +
  scale_y_continuous(breaks = seq_len(nrow(d)), labels = d$Geneid, expand = expansion(add = 0.7)) +
  scale_x_continuous(breaks = seq(0, 100, 20), expand = expansion(mult = 0)) +
  coord_cartesian(xlim = c(0,100)) +
  labs(title = 'Genomic-alignment ambiguity by svtRNA',
       x = 'Contribution to assigned counts (%)', y = NULL,
       caption = 'Matched featureCounts subsets on 23 AGO samples; fractional overlap counts, not molecule counts.') +
  guides(fill = guide_legend(ncol = 1)) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = 'grey90', linewidth = 0.3),
        axis.text = element_text(colour = 'black'), legend.position = 'bottom',
        plot.title = element_text(hjust = 0.5, size = 13),
        plot.caption = element_text(hjust = 0.5, size = 10), plot.margin = margin(10,10,10,10))
stem <- file.path(outdir, 'mapping_ambiguity')
ggsave(paste0(stem, '.pdf'), p, width = 11.7, height = 9.1, device = if (capabilities('cairo')) grDevices::cairo_pdf else grDevices::pdf, bg = 'white')
ggsave(paste0(stem, '.png'), p, width = 11.7, height = 9.1, dpi = 300, bg = 'white')
write.table(d, paste0(stem, '_values.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
message('Mapping ambiguity: ', stem)
