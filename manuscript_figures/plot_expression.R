#!/usr/bin/env Rscript
# Manuscript expression distributions, abundance criteria and heatmaps.
# No alignment or featureCounts command is executed here.
# Combine sequence-equivalent intervals by genomic coordinates before RPM normalization.

options(stringsAsFactors = FALSE)
message("Generating svtRNA manuscript figures")
set.seed(42)

fail <- function(...) stop(paste0(...), call. = FALSE)
need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    fail("Missing R package '", pkg, "'. Install with install.packages('", pkg, "')")
}
for (p in c("ggplot2", "ggforce", "ggpubr", "gplots", "RColorBrewer", "ComplexUpset", "patchwork")) need(p)
# Load the libraries used to construct the expression plots.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggforce))

SCRIPT_FILE <- function() {
  z <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(z)) fail("Run this program with Rscript, not source()")
  normalizePath(sub("^--file=", "", z[[1]]))
}
HERE <- dirname(SCRIPT_FILE())

parse_args <- function(x) {
  if (length(x) %% 2L) fail("Each command-line option must have a value")
  out <- list()
  if (!length(x)) fail("Supply five count matrices and --output; see manuscript_figures/README.md")
  for (i in seq.int(1L, length(x), by = 2L)) {
    if (!grepl("^--[a-z-]+$", x[[i]])) fail("Invalid argument ", x[[i]])
    k <- substring(x[[i]], 3L)
    out[[k]] <- x[[i + 1L]]
  }
  out
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
required <- c("mirna-normal", "mirna-tumor", "mirna-ago", "total-normal", "total-tumor", "output")
if (!all(required %in% names(args))) fail("Required arguments: ", paste(paste0("--",required),collapse=" "))
if (any(!names(args) %in% required)) fail("Unknown argument: ", paste(setdiff(names(args),required),collapse=", "))
ROOT <- dirname(HERE)
OUTPUT <- args$output
Q <- .80
PREV <- .20
MARGIN <- 0L
AGO_MIN <- 2L
PERCENT_MODE <- "ago_depth_adjusted"
REFERENCE <- "condition_detected"
AGO_REFERENCE <- "detected"
if (dir.exists(OUTPUT) && length(list.files(OUTPUT, all.files = TRUE, no.. = TRUE)))
  fail("Output directory is not empty: ", OUTPUT, ". Choose another --output path.")
dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT, "figures"), showWarnings = FALSE)
dir.create(file.path(OUTPUT, "tables"), showWarnings = FALSE)
FIG <- file.path(OUTPUT, "figures")
TAB <- file.path(OUTPUT, "tables")

FAMILIES <- c("svtRNA1-1", "svtRNA1-2", "svtRNA1-3", "svtRNA2-1")
PALETTE <- c("svtRNA1-1" = "#9F4640", "svtRNA1-2" = "#7EA860",
             "svtRNA1-3" = "#93B0E6", "svtRNA2-1" = "#395A92")
SINA_Y_TICK_SIZE <- 12.5
SINA_PANEL_Y_TICK_SIZE <- 15
if (!is.finite(SINA_PANEL_Y_TICK_SIZE) || SINA_PANEL_Y_TICK_SIZE <= 0)
  fail("--sina-panel-y-tick-size must be positive")
# Set the study order for the independent AGO Sina panels.
DS_ORDER <- c("GSE58127", "PRJNA321524", "GSE43666", "GSE29116",
              "GSE45506", "GSE66665", "GSE139567", "GSE56836")
# Cervix (a/b/c), Kidney (a/b), Breast, Prostate. This only affects UpSet rows.
UPSET_AGO_ORDER <- c("GSE58127", "GSE29116", "GSE45506", "GSE43666",
                     "GSE139567", "GSE56836", "GSE66665", "PRJNA321524")
DUP_RULES <- read.delim(file.path(ROOT, "config/sequence_equivalences.tsv"), check.names = FALSE)
CELLULAR <- read.delim(file.path(ROOT, "config/cellular_samples.tsv"), check.names = FALSE)
writetab <- function(d, fn) write.table(d, file.path(TAB, fn), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
key <- function(chr, start, end, strand) {
  paste(sub("^chr", "", as.character(chr)), as.integer(start), as.integer(end), strand, sep = ":")
}
family <- function(n) {
  out <- sub("^(svtRNA[12]-[123]).*$", "\\1", n)
  out[!grepl("^svtRNA[12]-[123]", n)] <- NA_character_
  out
}
attr_name <- function(s) {
  token <- regmatches(s, regexpr("(^|;)Name=[^;]+", s, perl = TRUE))
  if (!length(token) || is.na(token) || !nzchar(token)) return(NA_character_)
  sub("^;?Name=", "", token)
}

read_gff <- function(file, annotation) {
  if (!file.exists(file)) fail("Annotation not found: ", file)
  lines <- readLines(file, warn = FALSE)
  lines <- lines[!grepl("^#|^[[:space:]]*$", lines)]
  rows <- strsplit(lines, "\t", fixed = TRUE)
  rows <- rows[vapply(rows, length, integer(1)) == 9L]
  rows <- rows[vapply(rows, function(r) r[[3]] == "miRNA", logical(1))]
  rows <- rows[vapply(rows, function(r) grepl("(^|;)Name=svtRNA", r[[9]]), logical(1))]
  if (!length(rows)) fail("No svtRNA miRNA-type rows in ", file)
  d <- data.frame(name = vapply(rows, function(r) attr_name(r[[9]]), ""),
                  chrom = vapply(rows, `[[`, "", 1),
                  start = as.integer(vapply(rows, `[[`, "", 4)),
                  end = as.integer(vapply(rows, `[[`, "", 5)),
                  strand = vapply(rows, `[[`, "", 7))
  d$key <- key(d$chrom, d$start, d$end, d$strand)
  if (anyDuplicated(d$key) || anyDuplicated(d$name)) fail("Duplicate coordinate/name in GFF3: ", file)
  if (annotation == "Total") {
    pos <- which(d$key == key("5", 140726212, 140726230, "+"))
    if (length(pos) != 1L) fail("Total sequence-duplicate interval missing")
    if (!d$name[pos] %in% c("svtRNA1-3a", "svtRNA1-3dup")) fail("Unexpected Total duplicate name")
    # Standardize the sequence-equivalent interval identifier by genomic coordinate.
    d$name[pos] <- "svtRNA1-3dup"
  }
  want <- if (annotation == "miRNA-like") 18L else 14L
  if (nrow(d) != want) fail(annotation, " requires ", want, " intervals, found ", nrow(d))
  d$family <- family(d$name)
  if (anyNA(d$family)) fail("Unrecognized family name in ", file)
  d
}

read_fc <- function(file, anno, annotation, collection) {
  if (!file.exists(file)) fail("featureCounts matrix missing: ", file)
  d <- read.delim(file, comment.char = "#", quote = "", check.names = FALSE,
                  stringsAsFactors = FALSE)
  if (!identical(names(d)[1:6], c("Geneid", "Chr", "Start", "End", "Strand", "Length")))
    fail("Unexpected featureCounts column header in ", file)
  if (ncol(d) < 7L) fail("No sample columns: ", file)
  names0 <- names(d)[-(1:6)]
  base <- sub("\\.bam$", "", basename(names0), ignore.case = TRUE)
  agg <- tolower(base) %in% c("all", "aggregate", "pooled")
  if (collection == "AGO" && any(agg)) fail("Unexpected all.bam aggregate in AGO recount")
  if (collection == "normal" && sum(agg) > 1L) fail("More than one normal aggregate column")
  if (collection == "tumor" && any(agg)) fail("Unexpected tumor aggregate column")
  samnames <- base[!agg]
  # Use the SRR accession as the stable sample identifier (BAM filenames may vary).
  for (i in seq_along(samnames)) {
    m <- regmatches(samnames[[i]], regexpr("SRR[0-9]+", samnames[[i]], ignore.case = TRUE))
    if (length(m) && nzchar(m)) samnames[[i]] <- toupper(m)
  }
  if (anyDuplicated(samnames)) fail("Repeated sample IDs: ", paste(unique(samnames[duplicated(samnames)]), collapse = ","))
  counts <- as.matrix(d[, -(1:6), drop = FALSE]); storage.mode(counts) <- "double"
  counts <- counts[, !agg, drop = FALSE]; colnames(counts) <- samnames
  if (any(!is.finite(counts)) || any(counts < 0)) fail("Invalid counts in ", file)
  if (any(colSums(counts) <= 0)) fail("Zero assigned-count library in ", file)
  meta <- data.frame(name = as.character(d$Geneid), chrom = as.character(d$Chr),
                     start = as.character(d$Start), end = as.character(d$End),
                     strand = as.character(d$Strand), stringsAsFactors = FALSE)
  issvt <- startsWith(meta$name, "svtRNA")
  if (sum(issvt) != nrow(anno)) fail(annotation, "/", collection, " expected ", nrow(anno), " svtRNA rows, got ", sum(issvt))
  if (any(grepl(";", meta$start[issvt], fixed = TRUE))) fail("Multi-interval svtRNA count row")
  meta$key <- NA_character_
  meta$key[issvt] <- key(meta$chrom[issvt], meta$start[issvt], meta$end[issvt], meta$strand[issvt])
  if (anyDuplicated(meta$key[issvt])) fail("Duplicated svtRNA genomic intervals in featureCounts matrix")
  if (!setequal(meta$key[issvt], anno$key)) {
    fail("Interval mismatch in ", annotation, "/", collection, ": missing=",
         paste(setdiff(anno$key, meta$key[issvt]), collapse = ","), " extra=",
         paste(setdiff(meta$key[issvt], anno$key), collapse = ","))
  }
  meta$name[issvt] <- anno$name[match(meta$key[issvt], anno$key)]
  if (anyDuplicated(meta$name)) fail("Duplicate feature names after coordinate reconciliation")
  meta$family <- family(meta$name)
  meta$is_svt <- issvt
  meta$length_nt <- rep(NA_integer_, nrow(meta))
  meta$length_nt[issvt] <- as.integer(meta$end[issvt]) - as.integer(meta$start[issvt]) + 1L
  den <- colSums(counts)
  expected <- if (collection == "normal") 38L else if (collection == "tumor") 59L else 23L
  if (ncol(counts) != expected) fail(collection, " requires ", expected, " samples, found ", ncol(counts))
  if (collection != "AGO" && !setequal(samnames,CELLULAR$sample_id[CELLULAR$collection==collection]))
    fail("Unexpected cellular sample IDs")
  if (sum(!issvt) != 2652L) fail("Expected 2652 miRNA rows")
  list(meta = meta, counts = counts, den = den, path = file, annotation = annotation, collection = collection)
}

merge_duplicate <- function(x, annotation) {
  rules <- DUP_RULES[DUP_RULES$annotation == annotation, , drop = FALSE]
  if (nrow(rules) != 1L) fail("Expected one explicit duplicate rule for ", annotation)
  rule <- rules[1,]
  source_key <- key(rule$source_chr, rule$source_start, rule$source_end, rule$source_strand)
  target_key <- key(rule$target_chr, rule$target_start, rule$target_end, rule$target_strand)
  src <- which(x$meta$key == source_key & x$meta$is_svt)
  dst <- which(x$meta$key == target_key & x$meta$is_svt)
  if (length(src) != 1L || length(dst) != 1L || src == dst) fail("Source/target coordinate not uniquely present")
  if (x$meta$name[src] != rule$source_name || x$meta$name[dst] != rule$target_name)
    fail("Duplicate rule name/coordinate mismatch for ", annotation)
  before <- colSums(x$counts)
  donor <- x$counts[src, ]
  recipient <- x$counts[dst, ]
  audit <- data.frame(annotation = annotation, collection = x$collection,
                      sample = colnames(x$counts), source_interval = source_key,
                      source_name = rule$source_name, source_count = as.numeric(donor),
                      target_interval = target_key, target_name = rule$target_name,
                      target_count_before = as.numeric(recipient),
                      target_count_after = as.numeric(recipient + donor),
                      original_library_denominator = as.numeric(x$den))
  x$counts[dst, ] <- recipient + donor
  x$counts <- x$counts[-src, , drop = FALSE]
  x$meta <- x$meta[-src, , drop = FALSE]
  if (any(abs(colSums(x$counts) - before) > 1e-7)) fail("Assigned-count conservation failed")
  if (any(abs(colSums(x$counts) - x$den) > 1e-7)) fail("Library denominators changed")
  if (sum(x$meta$is_svt) != if (annotation == "miRNA-like") 17L else 13L)
    fail("Unexpected number of merged representatives")
  x$merge_audit <- audit
  x$norm <- log10(1 + 1e6 * sweep(x$counts, 2, x$den, "/"))
  x
}

subset_samples <- function(x, smps, label) {
  ix <- match(smps, colnames(x$counts))
  if (anyNA(ix)) fail("AGO manifest contains samples absent from count matrix")
  y <- x
  y$counts <- x$counts[, ix, drop = FALSE]
  y$norm <- x$norm[, ix, drop = FALSE]
  y$den <- x$den[ix]
  y$collection <- label
  y
}

pooled <- function(x) {
  ct <- rowSums(x$counts)
  log10(1 + 1e6 * ct / sum(x$den))
}

ago_manifest <- function(path, expression) {
  if (!file.exists(path)) fail("AGO manifest missing: ", path)
  m <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("dataset", "sample_id") %in% names(m))) fail("AGO manifest must contain dataset, sample_id")
  m$sample_id <- toupper(as.character(m$sample_id))
  if (nrow(m) != 23L || anyDuplicated(m$sample_id)) fail("AGO manifest needs 23 unique samples")
  if (!setequal(m$sample_id, colnames(expression$counts))) fail("AGO sample IDs disagree with manifest")
  if (any(!m$dataset %in% DS_ORDER)) fail("Unexpected AGO study label(s): ", paste(setdiff(m$dataset, DS_ORDER), collapse = ","))
  m
}

# Within-sample Q80 reference uses features detected in at least one sample of
# the condition, retaining zero observations within otherwise detected rows.
quantile_bounds <- function(x, q, reference) {
  z <- x$norm
  if (reference == "condition_detected") {
    use <- rowSums(x$counts > 0) > 0
    z <- z[use, , drop = FALSE]
  }
  if (!nrow(z)) fail("No features retained for quantile reference")
  if (reference == "per_sample_expressed")
    return(vapply(seq_len(ncol(z)), function(i) {
      v <- z[, i]; v <- v[v > 0]
      if (!length(v)) fail("Empty expressed reference in sample ", colnames(z)[i])
      as.numeric(quantile(v, probs = q, names = FALSE))
    }, numeric(1)))
  apply(z, 2, function(v) as.numeric(quantile(v, probs = q, names = FALSE)))
}

cellular_status <- function(x, q, prevalence, margin, reference) {
  bounds <- quantile_bounds(x, q, reference)
  svts <- which(x$meta$is_svt)
  val <- x$norm[svts, , drop = FALSE]
  hits <- rowSums(sweep(val, 2, bounds, ">"))
  minimum <- ceiling(ncol(val) * prevalence - 1e-12)
  d <- data.frame(svtRNA = x$meta$name[svts], n_above = as.integer(hits),
                  n_samples = ncol(val), nominal_minimum = minimum,
                  robust_minimum = minimum + margin,
                  nominal = as.integer(hits >= minimum),
                  robust = as.integer(hits >= minimum + margin))
  lim <- data.frame(sample_id = colnames(val), condition = x$collection,
                    reference_n = if (reference == "condition_detected")
                      sum(rowSums(x$counts > 0) > 0) else nrow(x$counts),
                    quantile = q, threshold_log10RPM = as.numeric(bounds))
  list(status = d, thresholds = lim)
}

ago_status <- function(ago, manifest, reference_mode = "detected") {
  rows <- list(); refs <- list()
  k <- 0L
  for (ds in DS_ORDER) {
    smps <- manifest$sample_id[manifest$dataset == ds]
    if (!length(smps)) fail("No AGO samples for ", ds)
    sub <- subset_samples(ago, smps, ds)
    v <- pooled(sub)
    all_mir <- v[!sub$meta$is_svt]
    ref <- if (reference_mode == "detected") all_mir[all_mir > 0] else all_mir
    if (!length(ref)) fail("No miRNAs in reference for ", ds)
    meanlog <- mean(ref)
    svtidx <- which(sub$meta$is_svt)
    raw_pooled <- rowSums(sub$counts)
    k <- k + 1L
    rows[[k]] <- data.frame(dataset = ds, n_libraries = length(smps),
                            svtRNA = sub$meta$name[svtidx],
                            pooled_assigned_counts = raw_pooled[svtidx],
                            log10_RPM = v[svtidx], miRNA_mean_log10_RPM = meanlog,
                            passes = as.integer(v[svtidx] > meanlog),
                            family = sub$meta$family[svtidx])
    refs[[ds]] <- data.frame(dataset = ds, n_libraries = length(smps),
                             reference_mode = reference_mode,
                             n_reference_miRNAs = length(ref),
                             n_expressed_miRNAs = sum(all_mir > 0),
                             mean_log10RPM = meanlog,
                             median_log10RPM = median(ref))
  }
  list(detail = do.call(rbind, rows), reference = do.call(rbind, refs))
}

classifications <- function(n, t, ago = NULL, margin = 1L) {
  x <- merge(n$status, t$status, by = "svtRNA", suffixes = c("_normal", "_tumor"))
  if (!is.null(ago)) {
    nstud <- aggregate(passes ~ svtRNA, data = ago$detail, FUN = sum)
    names(nstud)[2] <- "ago_studies_above_mean"
    x <- merge(x, nstud, by = "svtRNA")
    x$ago_present <- as.integer(x$ago_studies_above_mean >= AGO_MIN)
  } else {
    x$ago_studies_above_mean <- NA_integer_
    x$ago_present <- 1L
  }
  x$selected_nominal <- as.integer(x$nominal_normal > 0 & x$nominal_tumor > 0 & x$ago_present > 0)
  x$selected_robust <- as.integer(x$robust_normal > 0 & x$robust_tumor > 0 & x$ago_present > 0)
  x$boundary_sensitive <- as.integer(x$selected_nominal > 0 & x$selected_robust == 0)
  x[order(x$svtRNA), ]
}

MANUSCRIPT_TITLES <- c(
  "GSE58127" = "GSE58127 (Multiple Tissues)",
  "PRJNA321524" = "PRJNA321524 (Prostate)",
  "GSE43666" = "GSE43666 (Cervix)",
  "GSE29116" = "GSE29116 (Cervix)",
  "GSE45506" = "GSE45506 (Cervix)",
  "GSE66665" = "GSE66665 (Breast)",
  "GSE139567" = "GSE139567 (Kidney)",
  "GSE56836" = "GSE56836 (Kidney)")

plot_sina <- function(x, title, file) {
  vals <- pooled(x)
  df <- data.frame(name = x$meta$name, family = x$meta$family,
                   Count = as.numeric(vals), is_svt = x$meta$is_svt)
  # Define the detected small-RNA feature population.
  nonzero_Conteos <- df[is.finite(df$Count) & df$Count > 0, , drop = FALSE]
  miRNAs_detected <- nonzero_Conteos[!nonzero_Conteos$is_svt, , drop = FALSE]
  svts_detected <- nonzero_Conteos[nonzero_Conteos$is_svt, , drop = FALSE]
  if (nrow(miRNAs_detected) < 4L || !nrow(svts_detected))
    fail("Insufficient expressed features for sina: ", title)
  nonzero_Conteos$vault_group <- ifelse(nonzero_Conteos$is_svt,
                                        nonzero_Conteos$family, "Other")
  vault_colors <- c(PALETTE, "Other" = "#000000")
  median_reference_value <- stats::median(miRNAs_detected$Count)
  mean_reference_value <- mean(miRNAs_detected$Count)
  upper_prob <- if (x$collection %in% c("GSE45506", "GSE56836")) .995 else .95
  original_plot_min <- as.numeric(stats::quantile(nonzero_Conteos$Count, .05, na.rm = TRUE))
  original_plot_max <- as.numeric(stats::quantile(nonzero_Conteos$Count, upper_prob, na.rm = TRUE))
  if (!is.finite(original_plot_min) || !is.finite(original_plot_max) ||
      original_plot_min >= original_plot_max)
    fail("Invalid Sina quantile bounds for ", title)

  # Expand the displayed bounds to retain all detected svtRNAs.
  # The violin includes the expanded range for cellular datasets and the percentile window for AGO datasets.
  cellular <- x$collection %in% c("normal", "tumor")
  plot_min <- min(original_plot_min, min(svts_detected$Count))
  plot_max <- max(original_plot_max, max(svts_detected$Count))
  if (!is.finite(plot_min) || !is.finite(plot_max) || plot_min >= plot_max)
    fail("Invalid final Sina display bounds for ", title)
  if (cellular) {
    violin_Conteos <- nonzero_Conteos[
      nonzero_Conteos$Count >= plot_min &
        nonzero_Conteos$Count <= plot_max, , drop = FALSE]
    sina_Conteos <- violin_Conteos
  } else {
    violin_Conteos <- nonzero_Conteos[
      nonzero_Conteos$Count >= original_plot_min &
        nonzero_Conteos$Count <= original_plot_max, , drop = FALSE]
    sina_Conteos <- nonzero_Conteos[
      (nonzero_Conteos$Count >= original_plot_min &
         nonzero_Conteos$Count <= original_plot_max) | nonzero_Conteos$is_svt,
      , drop = FALSE]
  }
  if (!all(svts_detected$name %in% sina_Conteos$name))
    fail("Detected svtRNA missing from Sina input: ", title)
  if (cellular && !all(svts_detected$name %in% violin_Conteos$name))
    fail("Detected svtRNA missing from cellular violin input: ", title)

  svt_all <- df[df$is_svt, , drop = FALSE]
  svt_detected <- is.finite(svt_all$Count) & svt_all$Count > 0
  svt_outside_original <- svt_detected &
    (svt_all$Count < original_plot_min | svt_all$Count > original_plot_max)
  svt_point_audit <- data.frame(
    annotation = x$annotation,
    collection = x$collection,
    svtRNA = svt_all$name,
    pooled_log10RPM = svt_all$Count,
    detected = svt_detected,
    outside_original_percentile_limits = svt_outside_original,
    included_in_plot = svt_detected,
    original_y_min = original_plot_min,
    original_y_max = original_plot_max,
    stringsAsFactors = FALSE
  )
  svt_point_audit$display_status <- ifelse(
    !svt_point_audit$detected,
    "not plotted: zero assigned counts",
    ifelse(svt_point_audit$outside_original_percentile_limits,
           "retained: outside original percentile limits",
           "retained: within original percentile limits")
  )

  # Record the actual data passed to the density layer, not just axis limits.
  svt_point_audit$final_y_min <- plot_min
  svt_point_audit$final_y_max <- plot_max
  svt_point_audit$included_in_violin <- svt_all$name %in% violin_Conteos$name
  svt_point_audit$violin_data_min <- min(violin_Conteos$Count)
  svt_point_audit$violin_data_max <- max(violin_Conteos$Count)
  svt_point_audit$n_detected_features <- nrow(nonzero_Conteos)
  svt_point_audit$n_violin_features <- nrow(violin_Conteos)
  svt_point_audit$n_features_in_original_window <- sum(
    nonzero_Conteos$Count >= original_plot_min &
      nonzero_Conteos$Count <= original_plot_max)
  svt_point_audit$violin_window_mode <- if (cellular) "expanded_cellular" else "original_AGO"
  if (cellular && any(svt_point_audit$detected & !svt_point_audit$included_in_violin))
    fail("Violin support audit failed: ", title)

  # Construct the violin and Sina layers using their respective input ranges.
  g <- ggplot() +
    geom_violin(data = violin_Conteos, aes(x = factor(1), y = Count), fill = "gray80", alpha = 0.25, color = "black") +
    geom_hline(yintercept = median_reference_value, linetype = "dashed", color = "red", size = 1) +
    geom_hline(yintercept = mean_reference_value, linetype = "solid", color = "black", size = 0.75) +
    geom_sina(data = sina_Conteos, aes(x = factor(1), y = Count, color = vault_group, group = factor(1), alpha = ifelse(vault_group == "Other", 0, 1)), size = 3.0, show.legend = c(color = TRUE, shape = FALSE)) +
    scale_color_manual(values = vault_colors, limits = setdiff(names(vault_colors), "Other")) +
    scale_alpha_identity() +
    theme_bw() +
    labs(title = title,
         x = "",
         y = "",
         color = "svtRNA Family") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = SINA_Y_TICK_SIZE),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.title = element_text(face = "bold"),
          legend.title = element_text(size = 14, face = "bold"),
          legend.text = element_text(size = 12, face = "bold")) +
    ylim(plot_min, plot_max) +
    coord_fixed(ratio = 0.65)

  save_gg(g, file, 5.4, 6.2)
  # Independent layout variant: fixed panel height/width = 0.80.
  # Replace the fixed data-unit aspect ratio, not the data or density settings.
  wide_plot <- suppressMessages(g + ggplot2::coord_cartesian() +
    ggplot2::theme(aspect.ratio = 0.80))
  save_gg(wide_plot, paste0(file, "_WIDE"), 6.2, 5.5)
  source <- data.frame(feature = df$name,
                       type = ifelse(df$is_svt, "svtRNA", "miRNA"),
                       family = df$family, pooled_log10RPM = df$Count,
                       included_in_violin = df$name %in% violin_Conteos$name)
  bounds <- c(as.numeric(plot_min), as.numeric(plot_max))
  list(plot = g, wide_plot = wide_plot, source = source, bounds = bounds,
       original_bounds = c(original_plot_min, original_plot_max),
       upper_prob = upper_prob, svt_audit = svt_point_audit,
       n_svt_outside_original_range = sum(svt_outside_original))
}

# Assemble expression panels with shared labels and unchanged plot data.
arrange_manuscript_sina <- function(plots, labels = "svtRNAs and miRNAs") {
  # Set the y-axis tick label size on each component before assembling the composite figure.
  plots <- lapply(plots, function(p) p +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = SINA_PANEL_Y_TICK_SIZE)))
  message("[SINA PANEL] Y tick label size: ", SINA_PANEL_Y_TICK_SIZE, " pt")
  if (length(plots) == 8L) {
    arrangement <- ggpubr::ggarrange(
      plots[[1]], plots[[2]], plots[[3]], plots[[4]],
      plots[[5]], plots[[6]], plots[[7]], plots[[8]],
      ncol = 4, nrow = 2,
      align = "hv", common.legend = TRUE, legend = "top",
      heights = c(1.25, 1.25), widths = c(1.1, 1, 1, 1))
  } else if (length(plots) == 2L) {
    arrangement <- ggpubr::ggarrange(
      plots[[1]], plots[[2]], ncol = 2, nrow = 1,
      align = "hv", common.legend = TRUE, legend = "top",
      heights = c(1.25, 1.25), widths = c(1, 1))
  } else {
    fail("Manuscript arrangement expects exactly 2 or 8 Sina plots")
  }
  ggpubr::annotate_figure(
    arrangement,
    left = ggpubr::text_grob("Abundance (log10 RPM + 1)", rot = 90,
                            face = "bold", size = 14),
    bottom = ggpubr::text_grob(labels, face = "bold", size = 14))
}

save_gg <- function(p, stem, w = 8.0, h = 5.5) {
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = w, height = h, units = "in", device = "pdf", bg = "white")
  ggplot2::ggsave(paste0(stem, ".png"), p, width = w, height = h, units = "in", dpi = 300, bg = "white")
}

plot_heatmap <- function(x, chosen, stem) {
  ids <- x$meta$name[x$meta$is_svt]
  chosen <- intersect(ids, chosen)
  if (length(chosen) < 2L) {
    writeLines("Skipped: fewer than two fragments selected", paste0(stem, "_SKIPPED.txt"))
    return(invisible(FALSE))
  }
  sel <- match(chosen, x$meta$name)
  m <- x$norm[sel, , drop = FALSE]
  rownames(m) <- x$meta$name[sel]
  colnames(m) <- colnames(x$norm)
  cols <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "YlGnBu"))(100)
  rowcolors <- unname(PALETTE[x$meta$family[sel]])
  draw <- function() {
    gplots::heatmap.2(m, col = cols, scale = "none", trace = "none",
                      dendrogram = "both", Rowv = TRUE, Colv = TRUE,
                      RowSideColors = rowcolors,
                      margins = c(9, 10), key.title = "Abundance",
                      key.xlab = "log10(RPM + 1)", cexRow = .85, cexCol = .50)
  }
  grDevices::pdf(paste0(stem, ".pdf"), width = 14, height = 8.5, useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())
  grDevices::png(paste0(stem, ".png"), width = 4200, height = 2550, res = 300)
  tryCatch(draw(), finally = grDevices::dev.off())
  invisible(TRUE)
}

# Intersection bars show the summed svtRNA abundance share of the intersection members.
# Calculate proportions from merged counts or linear RPM, not log-transformed values.
# All denominators are from the miRNA-like quantification.
positive_counts <- function(x) {
  ix <- which(x$meta$is_svt)
  data.frame(svtRNA = x$meta$name[ix],
             assigned = rowSums(x$counts[ix, , drop = FALSE]),
             depth_adjusted = rowSums(sweep(x$counts[ix, , drop = FALSE],
                                            2, x$den, "/") * 1e6),
             family = x$meta$family[ix])
}

percent_table <- function(ago, normal, tumor) {
  a <- positive_counts(ago); n <- positive_counts(normal); t <- positive_counts(tumor)
  if (!identical(sort(a$svtRNA), sort(n$svtRNA)) ||
      !identical(sort(a$svtRNA), sort(t$svtRNA)))
    fail("miRNA-like svtRNA representatives disagree between AGO, normal, and tumor")
  ids <- sort(a$svtRNA)
  a <- a[match(ids, a$svtRNA), , drop = FALSE]
  n <- n[match(ids, n$svtRNA), , drop = FALSE]
  t <- t[match(ids, t$svtRNA), , drop = FALSE]
  share <- function(v) {
    if (any(!is.finite(v)) || any(v < 0) || sum(v) <= 0)
      fail("Invalid totals used to calculate percentage of assigned svtRNA signal")
    100 * v / sum(v)
  }
  # Raw counts pool all libraries, thus a deeper library carries more weight.
  # Depth-adjusted abundance sums per-library RPM using the full-annotation denominators.
  # Balanced: equal weight to AGO, normal, and tumor after calculating their
  # separate depth-adjusted svtRNA shares. Each is divided by 3.
  df <- data.frame(svtRNA = ids, family = a$family,
                   ago_assigned = a$assigned,
                   normal_assigned = n$assigned,
                   tumor_assigned = t$assigned,
                   ago_raw = share(a$assigned),
                   all_raw = share(a$assigned + n$assigned + t$assigned),
                   ago_depth_adjusted = share(a$depth_adjusted),
                   all_depth_adjusted = share(a$depth_adjusted + n$depth_adjusted + t$depth_adjusted),
                   all_equal_collections = (share(a$depth_adjusted) +
                                            share(n$depth_adjusted) +
                                            share(t$depth_adjusted))/3,
                   stringsAsFactors = FALSE)
  for (col in c("ago_raw", "all_raw", "ago_depth_adjusted", "all_depth_adjusted", "all_equal_collections"))
    if (abs(sum(df[[col]]) - 100) > 1e-7) fail("Percentage doesn't sum to 100: ", col)
  df
}


# The Total and miRNA-like catalogs are quantified independently, including shared intervals.
total_percent_table <- function(normal, tumor) {
  n <- positive_counts(normal); t <- positive_counts(tumor)
  if (!setequal(n$svtRNA, t$svtRNA)) fail("Total normal/tumor representatives differ")
  n <- n[order(n$svtRNA), , drop = FALSE]
  t <- t[match(n$svtRNA, t$svtRNA), , drop = FALSE]
  share <- function(z) {
    if (!all(is.finite(z)) || any(z < 0) || sum(z) <= 0) fail("Invalid Total percentage denominator")
    100 * z / sum(z)
  }
  data.frame(svtRNA = n$svtRNA, family = n$family,
             normal_raw_assigned = n$assigned, tumor_raw_assigned = t$assigned,
             total_raw_pooled_pct = share(n$assigned + t$assigned),
             total_depth_adjusted_pct = share(n$depth_adjusted + t$depth_adjusted),
             total_equal_collections_pct =
               (share(n$depth_adjusted) + share(t$depth_adjusted))/2)
}

plot_criteria <- function(cl, ago, percentages, prefix) {
  if (is.null(ago)) return(invisible(NULL))
  rowlist <- list(); k <- 0L
  for (ds in DS_ORDER) {
    one <- ago$detail[ago$detail$dataset == ds, c("svtRNA", "passes")]
    k <- k + 1L
    rowlist[[k]] <- data.frame(svtRNA = one$svtRNA, criterion = ds,
                               pass = as.integer(one$passes))
  }
  qlabel <- paste0("Q", format(Q * 100, trim = TRUE))
  for (coll in c("normal", "tumor")) {
    label <- paste(if (coll == "normal") "Normal" else "Tumor", qlabel)
    k <- k + 1L
    rowlist[[k]] <- data.frame(svtRNA = cl$svtRNA, criterion = label,
                               pass = as.integer(cl[[paste0("nominal_",coll)]]))
  }
  d <- do.call(rbind, rowlist)
  # Reverse the input set order to display AGO above Normal and Tumor.
  desired_top_down <- c(UPSET_AGO_ORDER, paste("Normal", qlabel), paste("Tumor", qlabel))
  critnames <- rev(desired_top_down)
  ids <- as.character(cl$svtRNA)
  if (anyDuplicated(ids) || nrow(d) != length(ids) * length(critnames))
    fail("Incomplete or duplicated criterion matrix")
  wide <- data.frame(svtRNA = ids, family = family(ids), stringsAsFactors = FALSE)
  for (cr in critnames) {
    ix <- match(paste(ids, cr, sep = "::"), paste(d$svtRNA, d$criterion, sep = "::"))
    if (anyNA(ix)) fail("Criterion missing for ", cr)
    wide[[cr]] <- as.logical(d$pass[ix])
  }
  wide$n_criteria_met <- rowSums(wide[, critnames, drop = FALSE])
  wide$membership_signature <- apply(wide[, critnames, drop = FALSE], 1,
                                     function(v) paste(as.integer(v), collapse = ""))
  ix <- match(wide$svtRNA, percentages$svtRNA)
  if (anyNA(ix)) fail("Missing svtRNA percentage value")
  wide$percentage <- percentages[[PERCENT_MODE]][ix]
  if (abs(sum(wide$percentage) - 100) > 1e-7) fail("UpSet percentages do not sum to 100")
  writetab(wide, "miRNA_like_criterion_membership_wide.tsv")
  signature <- aggregate(percentage ~ membership_signature, wide, sum)
  signature$n_features <- as.integer(table(wide$membership_signature)[signature$membership_signature])
  signature$svtRNAs <- vapply(signature$membership_signature, function(sig)
    paste(wide$svtRNA[wide$membership_signature == sig], collapse = ";"), "")
  writetab(signature, "miRNA_like_intersection_percentages.tsv")

  {
    need("ComplexUpset")
    need("patchwork")

    # Use the same encoded intersection keys as ComplexUpset's actual bars.
    # This includes the intersection of features passing no criteria.
    upset_data_for_labels <- ComplexUpset::upset_data(
      wide, intersect = critnames, mode = "exclusive_intersection",
      sort_sets = FALSE, sort_intersections_by = "degree",
      sort_intersections = "descending", keep_empty_groups = TRUE,
      encode_sets = TRUE
    )
    intersection_order <- rev(upset_data_for_labels$sorted$intersections)
    intersection_order <- intersection_order[
      intersection_order %in% upset_data_for_labels$plot_intersections_subset
    ]
    intersection_members <- upset_data_for_labels$with_sizes[
      upset_data_for_labels$with_sizes$in_exclusive_intersection == 1,
      c("intersection", "svtRNA", "percentage"), drop = FALSE
    ]
    intersection_members$intersection <- as.character(intersection_members$intersection)
    if (nrow(intersection_members) != nrow(wide) ||
        anyDuplicated(intersection_members$svtRNA) ||
        !setequal(intersection_members$svtRNA, wide$svtRNA))
      fail("Could not map every svtRNA to exactly one UpSet intersection")

    member_labels <- do.call(rbind, lapply(intersection_order, function(intersection_id) {
      z <- intersection_members[
        intersection_members$intersection == intersection_id, , drop = FALSE
      ]
      if (!nrow(z)) return(NULL)
      z <- z[order(match(z$svtRNA, wide$svtRNA)), , drop = FALSE]
      data.frame(intersection = intersection_id,
                 svtRNAs = paste(z$svtRNA, collapse = "; "),
                 plot_label = paste(z$svtRNA, collapse = " / "),
                 n_features = nrow(z), percentage = sum(z$percentage),
                 stringsAsFactors = FALSE)
    }))
    if (is.null(member_labels) || nrow(member_labels) != length(intersection_order))
      fail("One or more displayed UpSet intersections lack an svtRNA member label")
    if (abs(sum(member_labels$percentage) - 100) > 1e-7 ||
        sum(member_labels$n_features) != nrow(wide))
      fail("UpSet labels do not account for all features and percentages")
    member_labels$intersection <- factor(member_labels$intersection, levels = intersection_order)
    # Save one single-line record per bar before inserting display-only newlines.
    writetab(member_labels, "miRNA_like_intersection_member_labels.tsv")
    member_labels$bar_label <- paste0(
      gsub(" / ", " /\n", member_labels$plot_label, fixed = TRUE),
      "\n", sprintf("%.1f%%", member_labels$percentage))
    message("[UPSET] ", nrow(member_labels), " directly labelled intersection bars; ",
            sum(member_labels$n_features), " svtRNA identifiers")

    # Add one label per intersection to the top bar annotation.
    upper <- ComplexUpset::intersection_size(
      mapping = ggplot2::aes(y = percentage, fill = family), counts = FALSE,
      width = 0.55) +
      ggplot2::scale_fill_manual(values = PALETTE, breaks = FAMILIES,
                                  name = "svtRNA family", drop = TRUE) +
      ggplot2::geom_text(data = member_labels,
        mapping = ggplot2::aes(x = intersection, y = percentage, label = bar_label),
        inherit.aes = FALSE, vjust = -0.12, hjust = 0.5,
        size = 3.0, lineheight = 0.95, color = "black") +
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(mult = c(0, max(.30, .075 * (max(member_labels$n_features) + 1)))),
        labels = function(y) paste0(format(round(y, 1), trim = TRUE), "%")) +
      ggplot2::ylab("Share of assigned svtRNA signal")
    side <- ComplexUpset::upset_set_size() +
      ggplot2::scale_y_continuous(
        breaks = function(limits) seq(0, ceiling(max(limits)), by = 1),
        labels = function(z) as.character(as.integer(round(z))))
    p <- ComplexUpset::upset(
      wide, intersect = critnames, name = "Abundance criterion",
      sort_sets = FALSE, sort_intersections_by = "degree",
      sort_intersections = "descending", keep_empty_groups = TRUE,
      mode = "exclusive_intersection", encode_sets = TRUE,
      width_ratio = .24, height_ratio = .68,
      base_annotations = list("Accumulated svtRNA abundance (%)" = upper),
      set_sizes = side
    ) + ggplot2::labs(
      title = "Abundance-criterion intersections",
      subtitle = paste0(
        "AGO: mean of detected miRNAs in >=", AGO_MIN, " studies; ",
        "Normal/Tumor: ", qlabel, " in >=", round(100*PREV), "% of each collection. ",
        "Bars: ", PERCENT_MODE, " (%); slash-separated IDs above each bar."))
    save_gg(p, paste0(prefix, "_criterion_membership"), 12.5, 9.0)
    return(d[, c("svtRNA", "criterion", "pass")])
  }
}

# Read supplied count matrices; no alignment or quantification is run.
MI_ANN <- file.path(ROOT,"annotations/miRNA_like.gff3")
TOTAL_ANN <- file.path(ROOT,"annotations/Total.gff3")
MI_NORMAL <- args[["mirna-normal"]]
MI_TUMOR <- args[["mirna-tumor"]]
MI_AGO <- args[["mirna-ago"]]
AGO_MANIFEST <- file.path(ROOT,"config/ago_samples.tsv")
TOT_NORMAL <- args[["total-normal"]]
TOT_TUMOR <- args[["total-tumor"]]

inputs <- data.frame(role = c("miRNA-like GFF3", "Total GFF3", "miRNA-like normal", "miRNA-like tumor",
                              "miRNA-like AGO", "AGO manifest", "Total normal", "Total tumor"),
                     file = c(MI_ANN, TOTAL_ANN, MI_NORMAL, MI_TUMOR, MI_AGO,
                              AGO_MANIFEST, TOT_NORMAL, TOT_TUMOR))
for (path in inputs$file) if (!file.exists(path)) fail("Required input missing: ", path)
inputs$md5 <- unname(tools::md5sum(inputs$file))
writetab(inputs, "input_provenance.tsv")
message("[READ] Annotation and raw count matrices")
mi_anno <- read_gff(MI_ANN, "miRNA-like")
to_anno <- read_gff(TOTAL_ANN, "Total")
mi_normal <- merge_duplicate(read_fc(MI_NORMAL, mi_anno, "miRNA-like", "normal"), "miRNA-like")
mi_tumor <- merge_duplicate(read_fc(MI_TUMOR, mi_anno, "miRNA-like", "tumor"), "miRNA-like")
mi_ago <- merge_duplicate(read_fc(MI_AGO, mi_anno, "miRNA-like", "AGO"), "miRNA-like")
to_normal <- merge_duplicate(read_fc(TOT_NORMAL, to_anno, "Total", "normal"), "Total")
to_tumor <- merge_duplicate(read_fc(TOT_TUMOR, to_anno, "Total", "tumor"), "Total")
for (x in list(mi_normal, mi_tumor, mi_ago, to_normal, to_tumor)) {
  writetab(x$merge_audit, paste0(gsub("-", "_", x$annotation), "_", x$collection, "_duplicate_merge_audit.tsv"))
}
message("[PASS] 18→17 miRNA-like; 14→13 Total; raw assigned counts conserved")
manifest <- ago_manifest(AGO_MANIFEST, mi_ago)
a <- ago_status(mi_ago, manifest, AGO_REFERENCE)
writetab(a$detail, "AGO_study_abundance_references_and_membership.tsv")
writetab(a$reference, "AGO_reference_summary.tsv")
n_mi <- cellular_status(mi_normal, Q, PREV, MARGIN, REFERENCE)
t_mi <- cellular_status(mi_tumor, Q, PREV, MARGIN, REFERENCE)
n_to <- cellular_status(to_normal, Q, PREV, MARGIN, REFERENCE)
t_to <- cellular_status(to_tumor, Q, PREV, MARGIN, REFERENCE)
c_mi <- classifications(n_mi, t_mi, a, MARGIN)
c_to <- classifications(n_to, t_to, NULL, MARGIN)
percentages <- percent_table(mi_ago, mi_normal, mi_tumor)
percentages$highly_abundant_Q80_20pct_AGO2 <- percentages$svtRNA %in%
  c_mi$svtRNA[c_mi$selected_nominal == 1]
writetab(percentages, "miRNA_like_percentage_AGO_and_all_methods.tsv")
total_percentages <- total_percent_table(to_normal, to_tumor)
total_percentages$highly_abundant_Total_Q80_20pct <- total_percentages$svtRNA %in%
  c_to$svtRNA[c_to$selected_nominal == 1]
writetab(total_percentages, "Total_percentage_normal_tumor_methods.tsv")
message("[PERCENT] AGO raw pooled high-abundance contribution: ",
  sprintf("%.2f%%", sum(percentages$ago_raw[percentages$highly_abundant_Q80_20pct_AGO2])))
message("[PERCENT] All raw pooled high-abundance contribution: ",
  sprintf("%.2f%%", sum(percentages$all_raw[percentages$highly_abundant_Q80_20pct_AGO2])))
for (item in list(list("miRNA_like", c_mi, n_mi, t_mi), list("Total", c_to, n_to, t_to))) {
  writetab(item[[2]], paste0(item[[1]], "_final_classification.tsv"))
  writetab(item[[3]]$thresholds, paste0(item[[1]], "_normal_sample_thresholds.tsv"))
  writetab(item[[4]]$thresholds, paste0(item[[1]], "_tumor_sample_thresholds.tsv"))
}
message("[CLASSIFY] miRNA-like nominal: ", paste(c_mi$svtRNA[c_mi$selected_nominal == 1], collapse = ", "))
# Expression distributions, heatmaps and UpSet plot.
message("[PLOT] AGO study distributions")
ago_results <- list()
sina_point_audits <- list()
for (ds in DS_ORDER) {
  samples <- manifest$sample_id[manifest$dataset == ds]
  part <- subset_samples(mi_ago, samples, ds)
  result <- plot_sina(part, MANUSCRIPT_TITLES[[ds]],
                      file.path(FIG, paste0("AGO_", ds, "_sina_violin")))
  writetab(result$source, paste0("AGO_", ds, "_violin_source.tsv"))
  ago_results[[ds]] <- result
  sina_point_audits[[paste0("AGO_", ds)]] <- result$svt_audit
}
ago_panel <- arrange_manuscript_sina(lapply(ago_results, `[[`, "plot"))
save_gg(ago_panel, file.path(FIG, "AGO_all_eight_datasets_sina_PANEL"), 16.0, 10.0)
ago_panel_wide <- arrange_manuscript_sina(lapply(ago_results, `[[`, "wide_plot"))
save_gg(ago_panel_wide, file.path(FIG, "AGO_all_eight_datasets_sina_PANEL_WIDE"), 18.0, 9.5)
message("[SINA PANEL] Original ggplot2/ggforce plots + original ggpubr::ggarrange composition")
for (ds in names(ago_results)) message("  ", ds, ": original 5th–",
  ago_results[[ds]]$upper_prob * 100, "th percentile: ",
  paste(round(ago_results[[ds]]$original_bounds, 3), collapse = " to "),
  "; detected svtRNA points retained: ",
  sum(ago_results[[ds]]$svt_audit$included_in_plot),
  "; points outside original limits now retained: ",
  ago_results[[ds]]$n_svt_outside_original_range)

message("[PLOT] Normal/tumor distributions and original-style heatmaps")
profiles <- list(
  "miRNA_like" = list(normal = mi_normal, tumor = mi_tumor,
                      classification = c_mi),
  "Total" = list(normal = to_normal, tumor = to_tumor,
                 classification = c_to))
for (profile in names(profiles)) {
  obj <- profiles[[profile]]
  pair_results <- list()
  chosen <- obj$classification$svtRNA[obj$classification$selected_robust == 1]
  for (coll in c("normal", "tumor")) {
    x <- obj[[coll]]
    stem <- file.path(FIG, paste0(profile, "_", coll))
    original_title <- if (coll == "normal") "Primary Cell Lines" else "Tumor Cell Lines"
    result <- plot_sina(x, original_title, paste0(stem, "_sina_violin"))
    writetab(result$source, paste0(profile, "_", coll, "_violin_source.tsv"))
    pair_results[[coll]] <- result
    sina_point_audits[[paste(profile, coll, sep = "_")]] <- result$svt_audit
    all_ids <- x$meta$name[x$meta$is_svt]
    plot_heatmap(x, all_ids, paste0(stem, "_heatmap_ALL"))
    plot_heatmap(x, chosen, paste0(stem, "_heatmap_SELECTED"))
  }
  p <- arrange_manuscript_sina(lapply(pair_results, `[[`, "plot"))
  save_gg(p, file.path(FIG, paste0(profile, "_normal_tumor_sina_PANEL")), 10.8, 6.8)
  p_wide <- arrange_manuscript_sina(lapply(pair_results, `[[`, "wide_plot"))
  save_gg(p_wide, file.path(FIG, paste0(profile, "_normal_tumor_sina_PANEL_WIDE")), 12.0, 6.0)
  message("[SINA PANEL] ", profile, " normal/tumor: original ggarrange composition")
}
if (length(sina_point_audits)) {
  sina_audit <- do.call(rbind, sina_point_audits)
  rownames(sina_audit) <- NULL
  writetab(sina_audit, "sina_svtRNA_point_display_audit.tsv")
}
message("[PLOT] ComplexUpset criterion-membership percentages")
criteria <- plot_criteria(c_mi, a, percentages, file.path(FIG, "miRNA_like"))
writetab(criteria, "miRNA_like_criterion_membership_long.tsv")
message("[SUCCESS] Restricted manuscript figures and labeled Sina panels created in ", FIG)
