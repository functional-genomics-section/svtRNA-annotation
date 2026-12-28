# Input preparation, quantification and analysis

Run commands from the repository root. Paths shown are examples: replace them with paths to inputs obtained or generated independently. The original sequencing and intermediate files are not distributed with this repository. The supplied svtRNA GFF3 files can be used directly for quantification, without repeating fragment discovery. Use GRCh38 with the same sequence set and chromosome labels throughout. The study used the GRCh38_noalt_as genome index. The study used single-end small-RNA libraries; use the correct adapter for each library. The manuscript specifies Cutadapt 3.2, Bowtie2 2.3.5.1, samtools 1.10 and FlaiMapper 3.0.0; the quantification commands use Subread featureCounts 2.1.1 settings. Exact software versions and reference releases are important for reproduction.

## 1. External inputs
- Trimmed or raw single-end FASTQ files: obtain via the public accessions in config/ago_samples.tsv and config/cellular_samples.tsv. These are the expression cohorts (23 AGO, 38 normal, 59 tumor); the discovery cohort and pooling are separate.
- GRCh38 genome FASTA and Bowtie2 index.
- Human miRBase GFF3 for the same assembly, with 2,652 distinct mature miRNA names in the manuscript counting reference.
- For fragment discovery only, genome-coordinate FlaiMapper GFF predictions generated independently. Use 1-based inclusive GFF intervals and numeric scores; do not shift the exported genomic GFF coordinates. The study-specific file grouping is documented in config/discovery_inputs.tsv; the Total inputs represent four nonoverlapping parts of one pooled prediction set. No prediction files are included.
- An adapter sequence for each raw library (check the study's library preparation).

For example, to align a single externally obtained library, supply:

```bash
bowtie2-build /path/to/GRCh38.fa /path/to/genome_index
bash workflows/preprocessing.sh /path/to/sample.fastq.gz ADAPTER_SEQUENCE /path/to/genome_index results/bam/SRR123456 8
```

The wrapper performs the recorded Cutadapt minimum/maximum read lengths (16–100 nt), default single-end Bowtie2 genomic mapping, coordinate sorting and indexing. Do not treat the example adapter or accession as an actual study parameter. Replace them with the correct sample-specific values.

For annotation discovery, FlaiMapper is run separately on the relevant aligned libraries or pooled BAMs, producing the GFF inputs described above. The annotation workflow begins at these FlaiMapper GFF outputs; generating predictions is outside its scope. Apply the annotation procedure to independently generated predictions using the commands in the README, or use the supplied catalog GFF3 files for downstream analyses.

## 2. Quantification
Keep all genomic intervals, including the duplicate sequence locus. Combine each catalog separately with the complete miRNA GFF (select chr or none to match the BAM header):

```bash
python3 scripts/merge_annotations.py --mirbase /path/to/hsa.gff3 --svtrna annotations/miRNA_like.gff3 --chrom-prefix none --output results/miRNA_like_combined.gff3
python3 scripts/merge_annotations.py --mirbase /path/to/hsa.gff3 --svtrna annotations/Total.gff3 --chrom-prefix none --output results/Total_combined.gff3

# Supply one BAM per library; never include an additional pooled BAM.
bash scripts/quantify_svtRNAs.sh results/miRNA_like_combined.gff3 results/AGO_miRNA_like.txt 8 /path/to/AGO/*.bam
bash scripts/quantify_svtRNAs.sh results/miRNA_like_combined.gff3 results/normal_miRNA_like.txt 8 /path/to/normal/*.bam
bash scripts/quantify_svtRNAs.sh results/miRNA_like_combined.gff3 results/tumor_miRNA_like.txt 8 /path/to/tumor/*.bam
bash scripts/quantify_svtRNAs.sh results/Total_combined.gff3 results/normal_Total.txt 8 /path/to/normal/*.bam
bash scripts/quantify_svtRNAs.sh results/Total_combined.gff3 results/tumor_Total.txt 8 /path/to/tumor/*.bam
```

Check that globs resolve only to independent study libraries named with their SRR accession. Counting uses stranded forward assignment, primary alignments, minimum 16 nt overlap and 90% read overlap, with overlapping-feature and multimapping fractional assignment enabled. Counts and companion .summary files are generated. Fractional treatment depends on alignment tags; default Bowtie2 does not enumerate all alignments.

## 3. Numerical analysis
```bash
python3 -m pip install -r requirements.txt
python3 scripts/analyze_counts.py \
  --miRNA-like-AGO results/AGO_miRNA_like.txt \
  --miRNA-like-normal results/normal_miRNA_like.txt \
  --miRNA-like-tumor results/tumor_miRNA_like.txt \
  --Total-normal results/normal_Total.txt \
  --Total-tumor results/tumor_Total.txt \
  --output results/analysis
```

The script requires all five matrices with their .summary files and the exact study sample IDs. It joins svtRNA names by genomic interval and strand, adds the assigned duplicate-locus counts to the matching sequence representative, and computes linear RPM using the sum of all feature-assigned miRNA and svtRNA counts per library. It preserves assigned counts during consolidation and checks RPM sums. An aggregate column in the normal count matrix, if present, is excluded. The output contains RPM matrices, positional composition (coordinate-keyed 5′/internal/3′ classes in config/feature_origins.tsv), threshold selection, AGO study-level selection (pooled counts), donor counts, and sample statistics. Relative abundance percentages use sums of linear RPM; classification uses log10(RPM+1). Cellular threshold is the 80th percentile of the cohort-detected feature set per library, with strict greater-than and at least 8/38 normal and 12/59 tumor. miRNA-like selection additionally requires exceeding the detected-miRNA study mean in at least two AGO studies.

Mapped fraction = (all featureCounts records minus Unassigned_Unmapped) / all featureCounts records; quantification fraction = Assigned / all featureCounts records. These are distinct from the matrix's linear RPM denominator and from alignment-rate statistics reported by Bowtie2. Main Table 2 statistics summarize the fractions over independent libraries.

The optional [manuscript figure scripts](../manuscript_figures/README.md) document the study-specific visualizations. The numerical analysis and quantification commands above can be run independently of those scripts.
