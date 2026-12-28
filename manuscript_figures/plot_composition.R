#!/usr/bin/env Rscript
# Plot fragment length versus abundance for the manuscript.
# Input directory: output from scripts/analyze_counts.py. No precomputed data are shipped.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: Rscript plot_composition.R ANALYSIS_DIR OUTPUT_DIR")
input <- args[1]; output <- args[2]
if (dir.exists(output) && length(list.files(output))) stop("Output directory is not empty")
dir.create(output, recursive=TRUE, showWarnings=FALSE)
d <- read.delim(file.path(input,"composition.tsv"), check.names=FALSE)
d$family <- sub("[a-z]+$","",d$svtRNA)
origin_labels <- c("5prime"="5′ end","internal"="Internal","3prime"="3′ end")
family_colors <- c("svtRNA1-1"="#9F4640","svtRNA1-2"="#7EA860","svtRNA1-3"="#93B0E6","svtRNA2-1"="#395A92")
d$origin <- factor(d$origin, levels=names(origin_labels))
stopifnot(!anyNA(d$origin), !anyDuplicated(d[,c("collection","svtRNA")]))
save <- function(p, stem, w=7,h=5) {
  ggsave(file.path(output,paste0(stem,".pdf")),p,width=w,height=h,bg="white")
  ggsave(file.path(output,paste0(stem,".png")),p,width=w,height=h,dpi=300,bg="white")
}
comp <- aggregate(total_pct~collection+origin,d,sum)
names(comp)[3] <- "percentage"
write.table(comp,file.path(output,"positional_composition.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(all(abs(aggregate(percentage~collection,comp,sum)$percentage-100)<1e-6))
for (profile in c("miRNA_like","Total")) {
  collections <- if(profile=="miRNA_like") "miRNA_like_AGO" else c("Total_normal","Total_tumor")
  z <- d[d$collection %in% collections,]
  z$group <- factor(sub(paste0(profile,"_"),"",z$collection),levels=c("AGO","normal","tumor"),labels=c("AGO","Normal","Tumor"))
  one <- z[!duplicated(z$svtRNA),]
  counts <- as.data.frame(table(one$origin),stringsAsFactors=FALSE)
  names(counts) <- c("origin","n_fragments")
  counts$origin <- factor(counts$origin,levels=names(origin_labels))
  write.table(counts,file.path(output,paste0(profile,"_position_counts.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  # Abundance versus fragment length, with the same positional classes and family colors.
  q <- ggplot(z,aes(x=length_nt,y=log10(mean_rpm+1),color=family,shape=origin)) +
    geom_point(size=3) +
    facet_wrap(~group) +
    scale_color_manual(values=family_colors,name="Precursor") +
    scale_shape_discrete(labels=origin_labels,name="Positional origin") +
    labs(x="Fragment length (nt)",y="log10(mean RPM + 1)") +
    theme_bw(base_family="Helvetica") + theme(legend.position="bottom")
  save(q,paste0(profile,"_length_abundance"),7.5,5)
  # Source values for within-precursor abundance panels.
  write.table(z,file.path(output,paste0(profile,"_within_precursor_values.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
