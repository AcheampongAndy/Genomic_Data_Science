# Sequences and Genomic Features

[Course overview](../README.md) · [Command reference](../CHEAT_SHEET.md) · [Worked laboratory exercises](../WORKED_PRACTICE.md)

**Laboratory setup:** Run commands from the course root after generating synthetic inputs with `python3 generate_demo_data.py`.

**Learning objectives:** Understand genomic file formats, coordinate systems, alignment records and interval comparisons before using analysis tools.

### Lesson 2.01: Molecular biology primer

The genome is the complete DNA sequence of an organism. A chromosome is one long DNA molecule (with associated proteins); a gene is a locus with a functional product. DNA has two complementary antiparallel strands, A pairs with T and C with G. Transcription uses one DNA strand as a template to make RNA; RNA uses U instead of T. In a protein-coding gene, mature mRNA is translated into amino acids in triplets called codons. The untranslated regions (UTRs) are exonic but not translated; not all transcripts encode proteins.

A reference genome describes the sequence; an annotation tells where genes, exons and other features are. A transcript can span many genomic bases but contain fewer bases after introns are removed. On the negative strand, the transcription order is decreasing genomic coordinate, and the sequence must be reverse-complemented. The toy G01 model has two exons of 100 bases separated by a 100-base intron. Its genomic span is 300 bases and its spliced transcript is 200 bases. The genome itself does not change when a cell expresses a different transcript.

**Laboratory script:** [01_biology.sh](01_biology.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/01_biology.sh
```

**Implementation:**

```bash
awk -F '\t' '$2=="G01" {print "Gene:", $1, "strand:", $4, "span:", $6-$5+1, "exons:", $7}' demo_data/toy.genes
```

**Example output (synthetic data):**

```text
Gene: G01 strand: + span: 300 exons: (101-200,301-400)
```

**Independent exercise:** Sketch G01 before and after splicing. Repeat for a negative-strand gene and label the transcription direction.

### Lesson 2.02: Sequence representation and generation: FASTA, FASTQ and quality

Sequencing does not simply print an entire chromosome: instruments observe signals from molecules, base calling converts signals to nucleotide letters, and reads are output with estimates of uncertainty. The course discusses traditional sequencing and high-throughput read generation. Paired-end sequencing reads both ends of one fragment; the intervening DNA may not be sequenced. Read length is the number of bases in a read, not necessarily fragment length. Reads may come from either strand; the file naming convention R1/R2 labels mates, not forward/reverse genomic orientations.

FASTA starts each record with `>identifier` and stores sequence on one or more lines. FASTQ commonly uses four lines: `@identifier`, sequence, `+`, quality characters. Sequence and quality lengths must agree. A Phred score Q describes the estimated error probability p: Q = -10 log10(p). Q20 means 1% error, Q30 0.1%, Q40 0.01%. In Phred+33 encoding `I` has ASCII 73, hence Q40. Older files can use different encodings. Quality is an estimate, not an assurance that a particular base is correct.

Use `grep -c '^>'` for FASTA record counts. For a guaranteed four-line FASTQ, `awk 'NR%4==2'` selects sequence lines; do not count `@` indiscriminately because qualities can contain that symbol. Use `gzip -dc` for compressed files. Do not discard FASTQ qualities when later alignment or variant calling needs them.

**Laboratory script:** [02_sequence_formats.sh](02_sequence_formats.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/02_sequence_formats.sh
```

**Implementation:**

```bash
printf 'FASTA headers:\n'; grep '^>' demo_data/reference.fa
printf 'One FASTQ record:\n'; head -n 4 demo_data/dna.fq
awk 'END {print "Reads:", NR/4}' demo_data/dna.fq
awk 'NR%4==2 {n+=length($0);r++} END {print "Mean read length:",n/r}' demo_data/dna.fq
python3 -c 'q=ord("I")-33; print("Q:", q, "error probability:", 10**(-q/10))'
```

**Example output (synthetic data):**

```text
FASTA headers:
>chrToy1
>chrToy2
One FASTQ record:
@dna1
GTTGGATGGTACCAGCACGTTTATACCACTTGCCCTCCGTAGGGCCACCCGCCTTCTCTTGGAGAGTGGGAGTGCGTCAGACCTATGAGC
+
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
Reads: 46
Mean read length: 90
Q: 40 error probability: 0.0001
```

**Independent exercise:** Calculate p for Q10 and Q30. Explain why a read with Q40 at every base can still contain errors.

### Lesson 2.03: Genome annotation: GFF, GTF and BED

Annotation assigns coordinates and biological meaning to genomic features. GFF3 and GTF are normally nine tab-separated fields: seqname, source, feature type, start, end, score, strand, phase/frame, attributes. GFF3 attributes use key=value pairs and link child features through Parent; GTF commonly uses `gene_id "..."; transcript_id "...";`. A gene, transcript, exon and CDS are different feature types. CDS is the coding portion; its phase is needed to interpret codon boundaries, not merely the strand. GFF/GTF coordinates are one-based inclusive. BED uses chromosome, zero-based start and exclusive end, optionally name, score, strand and additional fields. BED12 encodes multiple blocks.

For example GTF exon chrToy1:101-200 becomes BED `chrToy1 100 200`. Length = 200-101+1 = 100 in GTF or 200-100 = 100 in BED. Subtract 1 from the GTF start, leave end unchanged. Mixing the coordinate conventions shifts intervals by one base. Chromosome naming and assembly version must also match. A file extension does not prove the content is valid. The custom seven-column toy gene file from module 1 is not a GTF or BED file.

**Laboratory script:** [03_annotation.sh](03_annotation.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/03_annotation.sh
```

**Implementation:**

```bash
printf 'GFF3 annotation:\n'; cat demo_data/annotation.gff3
printf 'GTF exons converted to BED:\n'
awk -F '\t' 'BEGIN{OFS="\t"} $3=="exon" {print $1,$4-1,$5}' demo_data/annotation.gtf
```

**Example output (synthetic data):**

```text
GFF3 annotation:
##gff-version 3
chrToy1	demo	gene	101	400	.	+	.	ID=G01
chrToy1	demo	mRNA	101	400	.	+	.	ID=T01;Parent=G01
chrToy1	demo	exon	101	200	.	+	.	ID=E1;Parent=T01
chrToy1	demo	exon	301	400	.	+	.	ID=E2;Parent=T01
GTF exons converted to BED:
chrToy1	100	200
chrToy1	300	400
```

**Independent exercise:** Convert GTF interval 301-400 to BED; convert BED 500-550 back to GTF.

### Lesson 2.04a: Alignment I: SAM and BAM

Read alignment maps a read onto a reference to infer its genomic origin. Sequence differences may be errors or real variation. SAM is a text representation; BAM is its compressed binary counterpart. Headers begin with `@`; `@SQ` describes reference sequences and lengths, `@HD` format/sort information, `@RG` read groups. Each alignment record has eleven mandatory fields and optional tags. QNAME is read name; FLAG encodes properties; RNAME is chromosome; POS is the leftmost one-based alignment coordinate; MAPQ is mapping confidence (255 means unavailable); CIGAR describes how it aligns; RNEXT and PNEXT identify the mate; TLEN gives signed template length; SEQ and QUAL hold sequence and quality. Optional tags such as NM and MD can provide mismatch information. `*` is used for unavailable fields, not a literal DNA sequence.

One read can have several alignment records (secondary or supplementary). Count reads carefully rather than treating every line as a unique molecule. MAPQ is about alignment location, while base quality is about an individual nucleotide call. A BAM file should be viewed through SAMtools, not `cat`. The reference name `chrToy1` in a SAM header must match the FASTA and annotation.

**Laboratory script:** [04a_alignment_sam.sh](04a_alignment_sam.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/04a_alignment_sam.sh
```

**Implementation:**

```bash
printf 'SAM headers:\n'; grep '^@' demo_data/toy.sam
printf 'Read, flag, chromosome, position, MAPQ, CIGAR:\n'
grep -v '^@' demo_data/toy.sam | cut -f1-6
```

**Example output (synthetic data):**

```text
SAM headers:
@HD	VN:1.6	SO:unsorted
@SQ	SN:chrToy1	LN:1200
@SQ	SN:chrToy2	LN:400
Read, flag, chromosome, position, MAPQ, CIGAR:
r2	0	chrToy1	191	60	10M100N10M
r1	0	chrToy1	101	60	20M
r3	4	*	0	0	*
```

**Independent exercise:** Which toy read is unmapped? Which alignment has a splice junction? Which column gives its position?

### Lesson 2.04b: Alignment II: SAM flags and CIGAR strings

FLAG is a sum of independent powers of two (bitmask). Common flags are 1 paired, 2 properly paired, 4 read unmapped, 8 mate unmapped, 16 read reverse strand, 32 mate reverse, 64 first mate, 128 second mate, 256 secondary, 512 QC fail, 1024 duplicate and 2048 supplementary. For example 99 = 64+32+2+1. A flag of 0 means none of these bits are set, not automatically a perfect match. Test bits rather than checking equality with 4: an unmapped read may also be paired.

CIGAR gives counts and operations: M aligns bases (match or mismatch), = exact match, X mismatch, I insertion relative to reference, D deletion relative to reference, N skipped reference interval (often intron in RNA-seq), S soft clipping (read bases retained), H hard clipping (bases not in SEQ), P padding. `10M100N10M` consumes 20 read bases and 120 reference bases. A read at POS 191 with this CIGAR covers positions 191–200 and 301–310, not every base between. Spliced read evidence is key to exon junctions. `5S45M2I10M3D20M` consumes 82 query bases and 78 reference bases; soft clipping/insertion consume query only; deletion consumes reference only.

**Laboratory script:** [04b_flag_cigar.sh](04b_flag_cigar.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/04b_flag_cigar.sh
```

**Implementation:**

```bash
python3 - <<'EOF'
flag = 99
for bit, name in [(1,'paired'),(2,'properly paired'),(4,'unmapped'),(16,'reverse'),(32,'mate reverse'),(64,'first mate')]:
    if flag & bit:
        print(name)
EOF
printf '\nSpliced alignments:\n'
awk -F '\t' '$0 !~ /^@/ && $6 ~ /N/ {print $1,$4,$6}' demo_data/toy.sam
```

**Example output (synthetic data):**

```text
paired
properly paired
mate reverse
first mate

Spliced alignments:
r2 191 10M100N10M
```

**Independent exercise:** Decode flag 147 and determine the query and reference lengths consumed by `8M2I7M1D`.

### Lesson 2.05: Recreating sequences and genomic features

Given a reference FASTA and annotation coordinates, one can retrieve the DNA sequence of a feature. First ensure the assembly versions and chromosome names match. Use `samtools faidx reference.fa` to build an index, then `samtools faidx reference.fa chrToy1:101-200` to obtain an inclusive region. The `.fai` stores sequence lengths and byte offsets for fast access. Alternatively use BEDTools `getfasta` with zero-based BED intervals. For negative-strand features use a strand-aware extraction or reverse complement; for an RNA transcript, join exons in genomic order and reverse-complement the joined sequence for the minus strand. The course also discusses recovering features from alignments; the CIGAR string and reference coordinates are required to reconstruct alignment blocks correctly.

The script below implements the simplest FASTA retrieval using Python, so it can run without external tools. It is not a replacement for an indexed genome reader on large genomes. A spliced transcript excludes introns; a genomic span includes them.

**Laboratory script:** [05_extract_sequence.sh](05_extract_sequence.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/05_extract_sequence.sh
```

**Implementation:**

```bash
python3 - <<'EOF'
genome = {}
with open('demo_data/reference.fa') as f:
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            genome[name] = ''
        else:
            genome[name] += line
seq = genome['chrToy1']
exon1 = seq[100:200]
exon2 = seq[300:400]
print('Genomic span:',len(seq[100:400]))
print('Spliced transcript:',len(exon1+exon2))
print('First 10 bases:',exon1[:10])
EOF
```

**Example output (synthetic data):**

```text
Genomic span: 300
Spliced transcript: 200
First 10 bases: TAGGCGCCTT
```

**Independent exercise:** Extract G02 exons from the negative strand. Verify the transcript length, then reverse-complement the joined exons.

### Lesson 2.06: Genomic feature retrieval from reference resources

Genome browsers and genomic databases provide sequences, annotations and features. The main practical principle is provenance: identify the organism, genome assembly, chromosome naming convention, annotation release and the feature type before downloading. UCSC Genome Browser/Table Browser can select tracks and export intervals; Ensembl provides genome/annotation browsing and downloads, and NCBI offers assembly/sequence records. A gene symbol is not a stable coordinate, and an older annotation cannot automatically be overlaid on a new genome. For real analyses document accession or release, source URL, download date, and checksums if supplied. If an assembly changes, use a compatible coordinate conversion or remap; do not merely rename chromosomes.

Supplementary exercise: generate a checksum for the local training reference and record its chromosome names. This demonstrates data provenance without downloading data or requiring an account. For actual data check access and license terms; never commit patient-level or controlled-access files.

**Laboratory script:** [06_resources.sh](06_resources.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/06_resources.sh
```

**Implementation:**

```bash
printf 'Reference checksum:\n'; sha256sum demo_data/reference.fa
printf 'Reference names:\n'; grep '^>' demo_data/reference.fa
printf 'Annotated chromosomes:\n'; cut -f3 demo_data/toy.genes | sort -u
```

**Example output (synthetic data):**

```text
Reference checksum:
f1a6c510944532111db251f9865ab1935e1791096c2ce6c7ec09ec68597a2e8d  demo_data/reference.fa
Reference names:
>chrToy1
>chrToy2
Annotated chromosomes:
chrToy1
chrToy2
```

**Independent exercise:** Visit the linked official genome browser resources in the course README and find the assembly name and annotation release of an organism, without downloading restricted data.

### Lesson 2.07: SAMtools I: format conversion, sorting and indexing

SAMtools operates on read alignments. `view -b` creates BAM from SAM; `sort -o` orders alignments by coordinate by default; `index` produces a random-access index for coordinate-sorted BAM. `sort -n` instead orders by read name and is unsuitable for ordinary coordinate-based BAM indexing. `flagstat` summarizes alignment flags; `idxstats` reports counts by reference for indexed BAM; `quickcheck` checks basic structural validity, not biological correctness. A BAI index allows region queries without scanning the whole file. Sorting does not change genomic positions; it changes record order. An index is not an alignment, and neither BAM nor BAI contains a substitute for the reference FASTA. `samtools faidx` indexes a FASTA, not a BAM.

Run the optional lab after installation. It converts our three synthetic SAM records to BAM and checks the coordinate-sorted result. You should see two mapped records and one unmapped record. Exact flagstat formatting can differ by version.

**Laboratory script:** [07_samtools_basics.sh](07_samtools_basics.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/07_samtools_basics.sh
```

**Optional — required tools:** samtools. Install these first.

**Implementation:**

```bash
mkdir -p results
samtools view -b -o results/toy.bam demo_data/toy.sam
samtools sort -o results/toy.sorted.bam results/toy.bam
samtools index results/toy.sorted.bam
samtools quickcheck results/toy.sorted.bam
samtools flagstat results/toy.sorted.bam
samtools idxstats results/toy.sorted.bam
```

**Expected output (tool-dependent):**

Three records total; two mapped, one unmapped. Files: toy.bam, toy.sorted.bam, toy.sorted.bam.bai.

**Independent exercise:** Compare the order of SAM records before and after sorting.

### Lesson 2.08: SAMtools II: view, filter and count alignments

`samtools view` without `-b` writes SAM alignment records, by default without headers. `-h` includes headers; `-H` prints headers only; `-c` counts records; `-q 20` keeps MAPQ at least 20. `-f MASK` requires every requested bit; `-F MASK` excludes records carrying any requested bit. For example `-F 4` selects mapped alignments, `-f 4` selects unmapped alignments, `-F 2308` excludes unmapped, secondary and supplementary records (4+256+2048). These are alignment counts, not necessarily fragment or cell counts. Region syntax `chrToy1:101-120` uses one-based inclusive coordinates and needs a sorted indexed BAM. An RNA read can overlap a region through a skipped reference interval; use split-aware tools for exon-level coverage when needed.

Older course examples sometimes require explicit `-S` for SAM input; current samtools detects formats. Use `samtools view --help` and verify your installed version.

**Laboratory script:** [08_samtools_view.sh](08_samtools_view.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/08_samtools_view.sh
```

**Optional — required tools:** samtools. Install these first.

**Implementation:**

```bash
mkdir -p results
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
samtools index results/toy.sorted.bam
printf 'Mapped: '; samtools view -c -F 4 results/toy.sorted.bam
printf 'Unmapped: '; samtools view -c -f 4 results/toy.sorted.bam
printf 'Region query:\n'; samtools view results/toy.sorted.bam chrToy1:101-120
```

**Expected output (tool-dependent):**

Mapped: 2; Unmapped: 1; region query returns r1.

**Independent exercise:** Find primary mapped reads with MAPQ >=20. Explain why the flag mask is not a simple number equality.

### Lesson 2.09: BEDTools I: interval arithmetic

BEDTools compares genomic intervals. Two intervals overlap if they share at least one base on the same reference. For half-open intervals [a,b), [c,d), overlap length = max(0,min(b,d)-max(a,c)). A touching boundary is not an overlap. `intersect -a A -b B` returns overlapping portions for BED inputs by default; `-wa -wb` gives full A and B records; `-u` reports A once if any B overlaps, and `-v` reports A with no overlap. `-s` additionally requires matching strands when valid strand fields exist; `-f 0.5` requires at least half of A covered by a single B feature. `-r` makes the fraction reciprocal. `merge` combines overlapping or book-ended intervals after sorting; `closest` finds nearest features (and can report overlap). Check chromosome names and coordinate conventions before using any of these commands.

Our E1 interval is [100,200), R1 [150,180), so overlap is 30 bases. R2 [190,310) overlaps E1 by 10 and E2 [300,400) by 10. E3 has no overlap. `-wa -wb` may return multiple lines for the same A interval; use `-u` to count unique A features.

**Laboratory script:** [09_bedtools_intersect.sh](09_bedtools_intersect.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/09_bedtools_intersect.sh
```

**Optional — required tools:** bedtools. Install these first.

**Implementation:**

```bash
printf 'Intersecting pairs:\n'
bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -wa -wb
printf 'Unique overlapping exons:\n'; bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -u
printf 'Non-overlapping exons:\n'; bedtools intersect -a demo_data/exons.bed -b demo_data/regions.bed -v
printf 'Merged intervals:\n'; sort -k1,1 -k2,2n demo_data/merge.bed | bedtools merge -i -
```

**Expected output (tool-dependent):**

Three overlapping pairs; E1 and E2 overlap at least one region; E3 has no overlap. Merge: [100,210), [300,400).

**Independent exercise:** Predict the three pairwise overlaps and the two unique overlapping exons. Change A and B and explain how the result changes.

### Lesson 2.10: BEDTools II: sequence extraction, coverage and conversions

`bedtools getfasta -fi reference.fa -bed intervals.bed` extracts sequence; use `-name` for feature names and `-s` with BED6 for strand-aware extraction. `bamtobed -i sorted.bam` converts alignment intervals to BED6; `-split` separates spliced blocks so introns are not treated as covered; `-bed12` encodes the blocks in one record. `coverage -a exons -b reads` summarizes how B covers A; after the A fields it reports number of overlapping B features, number of A bases covered, length of A, and fraction covered. Depth (number of overlapping reads per base) differs from breadth (proportion of bases covered). `genomecov` can report per-base coverage (`-d`) or bedGraph (`-bg`); `-split` respects spliced blocks for BAM. In contemporary BEDTools, A is the feature set being measured; older tutorials may use a different argument convention.

For a real experiment, filter alignments appropriately before coverage, record whether split reads and paired fragments are counted, and distinguish read coverage from gene expression estimates.

**Laboratory script:** [10_bedtools_conversion.sh](10_bedtools_conversion.sh)

Run from the course directory:

```bash
bash 02-sequences-and-genomic-features/10_bedtools_conversion.sh
```

**Optional — required tools:** bedtools, samtools. Install these first.

**Implementation:**

```bash
mkdir -p results
bedtools getfasta -fi demo_data/reference.fa -bed demo_data/exons.bed -name > results/exons.fa
printf 'Extracted headers:\n'; grep '^>' results/exons.fa
printf 'Coverage by artificial regions:\n'; bedtools coverage -a demo_data/exons.bed -b demo_data/regions.bed
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
printf 'Split alignments in BED:\n'; bedtools bamtobed -split -i results/toy.sorted.bam
```

**Expected output (tool-dependent):**

Three FASTA records. E1: 2 overlaps, 40/100 bases; E2: 1 overlap, 10/100; E3: 0. Split r2 into two blocks.

**Independent exercise:** Explain why E1 has 40 covered bases and 0.4 breadth in the artificial interval coverage. Compare split and unsplit BAM conversion.


[Return to the complete study guide](../README.md).
