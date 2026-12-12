# Tools for Transcriptomics

[Course overview](../README.md) · [Command reference](../CHEAT_SHEET.md) · [Worked laboratory exercises](../WORKED_PRACTICE.md)

**Laboratory setup:** Run commands from the course root after generating synthetic inputs with `python3 generate_demo_data.py`.

**Learning objectives:** Understand the purpose of splice-aware alignment, assembly, abundance estimation, differential analysis and visual validation, including the legacy tools used in the course.

### Lesson 4.01: Transcriptomics overview and alternative splicing

The genome is the inherited DNA reference; the transcriptome is the set of RNA molecules expressed in a biological sample at a particular time. Cells with nearly identical DNA can differ in RNA abundance. A gene may have several isoforms because of different splice junctions, transcription starts or ends. Exon skipping, alternative donor/acceptor sites and intron retention can change transcript structures. The number of annotated transcripts in a GTF is not expression level. Likewise, a gene absent from an observed read list may be below detection rather than truly absent.

RNA-seq reads originate from RNA-derived cDNA fragments; coverage across exons and reads crossing splice junctions provide evidence about transcript structure. Different transcripts may share many exons, so assigning short reads to a specific isoform can be ambiguous. The course investigates gene/transcript discovery, abundance estimation and differences across conditions. Bulk RNA-seq measures a mixture of cells. In cancer genomics, expression changes may reflect cell-type composition as well as changes within a cell type; expression alone does not establish a spatial cell arrangement.

**Laboratory script:** [01_transcriptome.sh](01_transcriptome.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/01_transcriptome.sh
```

**Implementation:**

```bash
printf 'Two annotated transcript models of G01:\n'
awk -F '\t' '$1=="G01" {print $2,$7}' demo_data/toy.genes
printf 'Splice-junction read:\n'; awk -F '\t' '$0 !~ /^@/ && $6 ~ /N/ {print $1,$6}' demo_data/toy.sam
```

**Example output (synthetic data):**

```text
Two annotated transcript models of G01:
G01 (101-200,301-400)
G01.2 (101-150,301-400)
Splice-junction read:
r2 10M100N10M
```

**Independent exercise:** Explain how a splice-junction read gives information not available from an exon-only read.

### Lesson 4.02: RNA-seq analysis: assembly, quantification and comparison

RNA-seq begins with biological questions and sample design. Biological replicates represent independent biological samples; technical replicates measure repeated processing of the same sample. The course illustrates two conditions with three biological replicates per condition. Library preparation, sequencing depth, RNA quality and batch affect the observed data. A typical workflow: design -> FASTQ QC -> splice-aware alignment -> transcript assembly and/or feature quantification -> normalization -> differential expression or splicing -> visualization.

Transcript assembly infers exon chains that explain the alignments and splice junctions, sometimes with a reference annotation. Quantification estimates how much RNA belongs to each gene/transcript. Raw read counts are affected by library size and feature length. RPKM = 10^9 C/(N L), where C is mapped reads assigned to feature, N total mapped reads and L feature length in bases. FPKM is analogous but counts fragments rather than reads. TPM rescales length-normalized abundances so their sum is one million within a sample. These are descriptive abundances, not p-values; count-based differential methods require suitable raw/estimated counts, a design and normalization rather than naive FPKM fold changes.

The historic course uses TopHat, Cufflinks, Cuffmerge and Cuffdiff. The following sections preserve those conceptual steps and add modern, optional exercises.

**Laboratory script:** [02_rna_seq.sh](02_rna_seq.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/02_rna_seq.sh
```

**Implementation:**

```bash
printf 'Design table:\n'; cat demo_data/samples.tsv
printf 'Replicates by condition:\n'; cut -f2 demo_data/samples.tsv | sort | uniq -c
awk 'BEGIN {C=200;N=1000000;L=1000; print "Illustrative RPKM:",10^9*C/(N*L)}'
```

**Example output (synthetic data):**

```text
Design table:
S1	control	1
S2	control	2
S3	control	3
S4	treated	1
S5	treated	2
S6	treated	3
Replicates by condition:
      3 control
      3 treated
Illustrative RPKM: 200
```

**Independent exercise:** Why is three biological replicates different from one sample sequenced three times?

### Lesson 4.03a: TopHat I: splice-aware alignment (historical)

TopHat/TopHat2 is the historical spliced aligner shown in the course. It uses Bowtie-family genome indexing and splice-junction evidence to map reads crossing introns. The command pattern is `tophat2 -p 4 -G annotation.gtf -o sample_out genome_index reads.fq` (paired-end data supply two read files). `-G` provides known transcript structures; `-o` gives the output directory; `-p` threads. TopHat outputs accepted_hits.bam, junction files and mapping summaries. Its dependencies and options are version-specific; these are historical teaching templates, not tested installation commands.

Modern supplementary practice: HISAT2 or STAR performs splice-aware alignment. HISAT2 can build a reference index, take known splice sites and align reads to SAM. Our toy reference has GT/AG splice boundaries at the artificial intron, and reads span the junction. Known splice-site files use HISAT2-specific coordinates; generating them from a compatible GTF is preferable to guessing. This script uses the simple discovery mode on toy reads; the tiny sample does not guarantee every read or isoform is recovered. The goal is to understand `-x` (index), `-U` (unpaired reads), `-S` (SAM output) and BAM creation. In real paired-end data use `-1` and `-2`; set library-strand options only when the experimental protocol is known.

**Laboratory script:** [03a_splice_mapping.sh](03a_splice_mapping.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/03a_splice_mapping.sh
```

**Optional — required tools:** hisat2-build, hisat2, samtools. Install these first.

**Implementation:**

```bash
mkdir -p results/rna
hisat2-build demo_data/reference.fa results/rna/ref > results/rna/build.log 2>&1
hisat2 --dta -x results/rna/ref -U demo_data/rna.fq -S results/rna/rna.sam 2> results/rna/map.log
samtools sort -o results/rna/rna.bam results/rna/rna.sam
samtools index results/rna/rna.bam
cat results/rna/map.log
samtools view results/rna/rna.bam | awk '$6 ~ /N/ {print $1,$4,$6}' | head -n 5
```

**Expected output (tool-dependent):**

RNA alignment SAM, BAM and index. Inspect reported junction alignments; exact recovery is version/settings dependent.

**Independent exercise:** Compare a CIGAR containing N with a contiguous M-only alignment. Why would a genomic DNA aligner be inappropriate for many splice-junction reads?

### Lesson 4.03b: TopHat II: shell scripts, output directories and logging

The second TopHat lecture emphasizes putting long commands into reusable shell scripts, creating sample-specific output directories, and running/logging jobs. Variables make paths reusable: `reads="data/sample.fq"`; double quotes preserve spaces while expanding variables; single quotes prevent expansion. `mkdir -p` creates output directories. `2> logfile` captures stderr, `> logfile 2>&1` captures both streams. `nohup bash script.sh > run.log 2>&1 &` can launch a long job on a suitably configured shell, and `jobs`, `ps` and `tail -f run.log` monitor it. On shared computing infrastructure prefer the approved scheduler, respect resource limits and do not assume nohup is a job-management system.

Historically a TopHat script might set FASTQ, reference index and output paths for each sample. Here we demonstrate sample iteration and logging without calling a legacy program. A real pipeline should stop on errors (`set -euo pipefail`), validate inputs, keep reference and annotation versions, save logs, avoid overwriting completed analyses and use one output directory per sample.

**Laboratory script:** [03b_workflow_scripts.sh](03b_workflow_scripts.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/03b_workflow_scripts.sh
```

**Implementation:**

```bash
mkdir -p results/runs
while IFS=$'\t' read -r sample condition replicate; do
    outdir="results/runs/$sample"
    mkdir -p "$outdir"
    printf 'sample=%s condition=%s replicate=%s\n' "$sample" "$condition" "$replicate" > "$outdir/run.log"
    cat "$outdir/run.log"
done < demo_data/samples.tsv
```

**Example output (synthetic data):**

```text
sample=S1 condition=control replicate=1
sample=S2 condition=control replicate=2
sample=S3 condition=control replicate=3
sample=S4 condition=treated replicate=1
sample=S5 condition=treated replicate=2
sample=S6 condition=treated replicate=3
```

**Independent exercise:** Modify the script to print one command per sample using its own input/output paths, without executing alignment.

### Lesson 4.04: Cufflinks: transcript assembly and quantification (historical)

Cufflinks reconstructs transcript models from RNA read alignments, using compatible overlapping alignments and splice connections to infer exon chains, and estimates expression. Historical usage: `cufflinks -p 4 -o sample_cufflinks sample_tophat/accepted_hits.bam`; `-g annotation.gtf` guides discovery and `-G` restricts to supplied transcript models in the historic suite. Outputs include transcripts.gtf plus gene/isoform FPKM tracking tables, and confidence/status information. A GTF records genomic features, not the raw expression matrix. Read abundance estimates are affected by overlapping isoforms and incomplete coverage; discovery is not proof of a functional transcript.

Modern supplementary practice uses StringTie, which takes coordinate-sorted RNA alignments, optionally a reference annotation (`-G`) and writes GTF (`-o`). Without `-e`, it may infer additional models; `-e -G` estimates expression of supplied models only. For a self-contained toy exercise, the manually constructed SAM contains one spliced read and one exon read; this is enough to illustrate input/output mechanics, but not adequate for robust biological expression estimation. Do not expect a credible inferred transcript from just two mapped reads.

**Laboratory script:** [04_assembly.sh](04_assembly.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/04_assembly.sh
```

**Optional — required tools:** samtools, stringtie. Install these first.

**Implementation:**

```bash
mkdir -p results/stringtie
samtools sort -o results/stringtie/toy.bam demo_data/toy.sam
stringtie results/stringtie/toy.bam -G demo_data/annotation.gtf -o results/stringtie/transcripts.gtf -p 1
head -n 8 results/stringtie/transcripts.gtf
```

**Expected output (tool-dependent):**

GTF output (possibly sparse or empty of models with this tiny example); do not interpret it as expression evidence.

**Independent exercise:** Inspect the output GTF features and gene/transcript attributes. Try the RNA BAM from the HISAT2 lesson if available.

### Lesson 4.05: Cuffmerge and Cuffdiff: comparing conditions (historical)

Cuffmerge reconciles transcript models assembled from multiple samples into a common annotation, allowing expression to be estimated against a consistent feature set. Historical pattern: place the paths to per-sample transcripts.gtf in assemblies.txt, then `cuffmerge -g annotation.gtf -s reference.fa -o merged assemblies.txt`. Cuffdiff compares expression and splicing across conditions using the common GTF and replicate BAM groups; historically comma-separated BAMs identify replicates within each group. Example: `cuffdiff -o diff -L control,treated merged/merged.gtf c1.bam,c2.bam,c3.bam t1.bam,t2.bam,t3.bam`. Its output includes gene/isoform differential tables with expression estimates, test status, p-values and adjusted q-values. A fold change is an effect-size measure, while a p-value measures evidence under the assumed null model; an FDR-adjusted q-value addresses multiple testing. These commands describe the original workflow, not a recommended new installation.

Modern options: quantify gene counts (e.g. featureCounts on aligned BAMs) or transcript abundances (e.g. Salmon with a transcript reference); use appropriate downstream methods such as DESeq2/edgeR for count-based differential analysis, and methods specifically designed for differential splicing when that is the question. A count-based method models library sizes, biological variation and experimental covariates. The following toy table computes descriptive means only, not significance. Gene G01 has control mean 10 and treated mean 30, giving raw mean ratio 3. This is deliberately not a statistical differential expression result.

**Laboratory script:** [05_differential.sh](05_differential.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/05_differential.sh
```

**Implementation:**

```bash
awk -F '\t' 'BEGIN{OFS="\t";print "gene","control_mean","treated_mean","raw_ratio"} NR>1 {a=($2+$3+$4)/3;b=($5+$6+$7)/3;if(a==0)r="NA";else r=b/a;print $1,a,b,r}' demo_data/counts.tsv
```

**Example output (synthetic data):**

```text
gene	control_mean	treated_mean	raw_ratio
G01	10	30	3
G02	20	20	1
G03	0.333333	2	6
```

**Independent exercise:** Calculate the raw mean ratio of G02. Why should the ratio for a low-count gene not be interpreted as statistically significant without a model?

### Lesson 4.06a: IGV I: preparing reference, annotation and alignment tracks

IGV (Integrative Genomics Viewer) lets you inspect alignments and annotation tracks interactively. The course shows sorting/indexing using igvtools. Modern BAM preparation can use `samtools sort` and `samtools index`. Load a reference FASTA with its .fai, a coordinate-sorted BAM with BAI/CSI, and matching GTF/BED annotation. VCF tracks may also be loaded (large files usually need compressed/indexed formats). Chromosome names and assembly must agree. BAM and BAI should remain together. IGV can display spliced reads as aligned blocks with connectors, rather than as continuous intron coverage. A GTF/BED may be loaded directly for small data; indexed tracks improve large-file random access.

The following optional script builds the tiny files needed to open the artificial genome and inspect a known exon junction. It does not launch IGV or require an internet connection. Use the desktop application after installing it from its official site.

**Laboratory script:** [06a_igv_prepare.sh](06a_igv_prepare.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/06a_igv_prepare.sh
```

**Optional — required tools:** samtools. Install these first.

**Implementation:**

```bash
mkdir -p results/igv
samtools faidx demo_data/reference.fa
samtools sort -o results/igv/toy.bam demo_data/toy.sam
samtools index results/igv/toy.bam
cp demo_data/annotation.gtf results/igv/annotation.gtf
cp demo_data/reference.fa results/igv/reference.fa
cp demo_data/reference.fa.fai results/igv/reference.fa.fai
ls -1 results/igv
```

**Expected output (tool-dependent):**

reference.fa, reference.fa.fai, annotation.gtf, toy.bam, toy.bam.bai in results/igv/.

**Independent exercise:** Locate the BAM index and FASTA index; explain why they serve different purposes.

### Lesson 4.06b: IGV II: visual interpretation and validation

In IGV Desktop, load the artificial genome from `results/igv/reference.fa` (the exact menu varies by release, normally Genomes > Load Genome from File). Load `annotation.gtf` and `toy.bam` using File > Load from File. Search `chrToy1:90-420`. The exon tracks mark 101–200 and 301–400. Read r1 maps within the first exon; read r2 crosses from 191–200 to 301–310. Its CIGAR `10M100N10M` encodes the skipped intron. Zoom in to inspect individual bases and zoom out to see junction structure. The coverage track counts alignments across genomic positions; check the scale before comparing different samples. For real treatment/control studies load replicates separately, use appropriate scales, and look for agreement across biological replicates. Visual inspection supports QC and interpretation; it does not replace statistical inference. With two synthetic mapped reads you cannot make a claim about disease biology.

IGV can relate differential-expression results to the underlying alignment and transcript structure. In research applications, inspect the evidence underlying numerical results, verify reference consistency and report uncertainty. The IGV procedure is an illustrative laboratory protocol.

**Laboratory script:** [06b_igv_inspect.sh](06b_igv_inspect.sh)

Run from the course directory:

```bash
bash 04-tools-for-transcriptomics/06b_igv_inspect.sh
```

**Implementation:**

```bash
printf 'Expected genomic blocks for the artificial splice read:\n'
printf 'chrToy1:191-200 and chrToy1:301-310\n'
printf 'Find the evidence in the original SAM:\n'
awk -F '\t' '$1=="r2" {print $1,$3,$4,$6}' demo_data/toy.sam
```

**Example output (synthetic data):**

```text
Expected genomic blocks for the artificial splice read:
chrToy1:191-200 and chrToy1:301-310
Find the evidence in the original SAM:
r2 chrToy1 191 10M100N10M
```

**Independent exercise:** Open IGV locally and inspect the junction. Explain why the absence of reads in an intron is compatible with splicing.


[Return to the complete study guide](../README.md).
