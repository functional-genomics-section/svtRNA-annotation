# Mapping sensitivity analysis

This workflow requires independently obtained or generated FASTQ files, the whole-genome reference/index, baseline genomic BAMs and the matching counting reference. Study-specific mapping comparisons require matched libraries and preprocessing settings. Reads, BAMs, reference sequences, count matrices and plot data are not distributed here.

## A. Whole-genome default versus padded canonical precursors (17 intervals)

This is a like-for-like comparison of the 17 nonredundant miRNA-like intervals; one sequence-identical genomic interval (svtRNA1-3dup) is excluded from the counting GFF for both branches of this specific comparison. This is distinct from production quantification of 18 genomic intervals followed by consolidation. The canonical reference comprises four vtRNA precursors, expanded to contain the annotated feature endpoints and then padded by 5 nt on both ends. The minus-strand vtRNA2-1 sequence is reverse-complemented, and coordinates are projected to the biological orientation.

```bash
samtools faidx /path/to/GRCh38.fa
python3 scripts/prepare_mapping_reference.py /path/to/GRCh38.fa results/pad5
bowtie2-build results/pad5/canonical_pad5.fa results/pad5/canonical_pad5
# For each AGO sample, using the same trimmed read file as genomic alignment:
bowtie2 --end-to-end --seed 0 -p 8 -x results/pad5/canonical_pad5 -U /path/to/trimmed/SRR123456.fastq.gz \
  | samtools sort -@ 8 -o results/pad5/SRR123456.bam -
samtools index results/pad5/SRR123456.bam

# After aligning each sample (all 23 study libraries, no aggregate BAM):
featureCounts -T 4 -t miRNA -g Name --minOverlap 16 --fracOverlap 0.9 -O --fraction --primary -M -s 1 \
  -a results/pad5/genomic_17.gff3 -o results/genomic_17.txt /path/to/baseline_genomic_AGO/*.bam
featureCounts -T 4 -t miRNA -g Name --minOverlap 16 --fracOverlap 0.9 -O --fraction --primary -M -s 1 \
  -a results/pad5/precursor_17.gff3 -o results/precursor_17.txt results/pad5/*.bam
```

Use matching library IDs and compare pooled assigned counts by the same 17 intervals (sum across libraries). Axis units for the manuscript comparison are log2(counts+1); the identity line is y=x. The gray envelope is constructed as log2(genomic_count/1.5 + 1) and log2(genomic_count*1.5 + 1) so it corresponds to raw-count fold changes rather than counts plus a pseudocount. The actual count ratio, if reported, must distinguish zero counts from finite ratios. Preserve the same sample/feature order or match by accession and feature name. Match fragment identities by genomic coordinates rather than relying solely on name suffixes.

## B. Whole-genome k=20 sensitivity

Use the same trimmed AGO reads against the same GRCh38 genome index. Remap using the recorded sensitivity-search settings (not default mapping with only -k added). These are three derived primary-record subsets of the same k=20 run, rather than three independent remappings. Example for one sample:

```bash
mkdir -p results/k20/{all-primary,single-best,single-reported}
sample=SRR123456        # replace
dataset=GSE123456       # replace
bowtie2 --end-to-end --very-sensitive -N 0 -L 18 --seed 0 -k 20 -p 8 \
  -x /path/to/genome_index -U /path/to/trimmed/"$sample".fastq.gz \
  | samtools sort -n -@ 8 -o results/k20/"$sample".namesort.bam -
samtools view -h results/k20/"$sample".namesort.bam \
  | python3 scripts/add_bowtie2_multimap_tags.py --k 20 --sample "$sample" --dataset "$dataset" --summary results/k20/"$sample".tags.tsv \
  | samtools sort -@ 8 -o results/k20/"$sample".tagged.bam -
for mode in all-primary single-best single-reported; do
  samtools view -h results/k20/"$sample".tagged.bam \
    | python3 scripts/filter_reported_alignments.py "$mode" \
    | samtools sort -@ 8 -o results/k20/"$mode"/"$sample".bam -
  samtools index results/k20/"$mode"/"$sample".bam
done
```

The tagger adds NH (number of reported mapped alignments) and ZB (number with the best reported alignment score). all-primary keeps all mapped primary records; single-best retains reads with exactly one best-scoring reported alignment; single-reported retains reads with exactly one reported alignment (the "Single mapped reads" comparison). The 20-alignment reporting limit and aligner search mean these are operational definitions, not proof of absolute genomic uniqueness. All three remove secondary and supplementary records and set NH=1 on retained records (preserving original NH in ZN). Count each subset with the same combined miRNA + 17-interval genomic annotation used for the sensitivity experiment. Generate this from genomic_17.gff3 and the same miRBase reference using scripts/merge_annotations.py; match chromosome labels to the BAM header.

```bash
python3 scripts/merge_annotations.py --mirbase /path/to/hsa.gff3 --svtrna results/pad5/genomic_17.gff3 --chrom-prefix none --output results/combined_17.gff3
for mode in all-primary single-best single-reported; do
  featureCounts -T 4 -t miRNA -g Name -s 1 --minOverlap 16 --fracOverlap 0.90 -O --fraction --primary \
    -a results/combined_17.gff3 -o results/k20/"$mode".txt results/k20/"$mode"/*.bam
done
```

The subset counting command does not add -M: retained primary records have NH=1. Match libraries and compare the same genomic intervals; compare pooled ratios to the matching all-primary baseline for the multimapping sensitivity, and compare the precursor counts with baseline genomic counts for the targeted mapping comparison. Do not use the k20 all-primary count as a synonym for default genomic mapping.
