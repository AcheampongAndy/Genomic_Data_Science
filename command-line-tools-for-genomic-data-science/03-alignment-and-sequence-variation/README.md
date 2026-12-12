# Alignment and Sequence Variation

[Course overview](../README.md) · [Command reference](../CHEAT_SHEET.md) · [Worked laboratory exercises](../WORKED_PRACTICE.md)

**Laboratory setup:** Run commands from the course root after generating synthetic inputs with `python3 generate_demo_data.py`.

**Learning objectives:** Trace a DNA read from FASTQ through reference mapping to a candidate variant record and interpret the supporting evidence.

### Lesson 3.01: Sequence variation and the alignment workflow

Sequence variation means that DNA in a sample differs from the reference. A substitution replaces a base; an insertion or deletion changes sequence length (indel). A SNP is a single-nucleotide polymorphism; not every newly observed SNV is established as a polymorphism. Larger events include copy-number changes and rearrangements. A reference allele is the base in the chosen reference, not necessarily the most common or healthy allele. Multiple reads supporting an alternative allele can be evidence of a variant, but sequencing error, mapping ambiguity, systematic bias and contamination must be considered.

Depth is the number of usable reads covering a position; alternate allele fraction is the count supporting ALT divided by usable depth. In an ideal diploid heterozygote one may expect roughly half the reads to support the alternate allele, but sampling and bias change that fraction. A small fraction is not automatically an error, especially in cancer or mixed samples. Germline and somatic analyses require different assumptions and often different tools. Basic germline calling in this course is not a validated cancer somatic pipeline.

Workflow: FASTQ -> reference index -> alignment SAM/BAM -> coordinate sorting/indexing -> pileup/genotype likelihoods -> variant calling VCF/BCF -> filtering and interpretation.

**Laboratory script:** [01_variation.sh](01_variation.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/01_variation.sh
```

**Implementation:**

```bash
awk 'BEGIN {alt=16; depth=24; print "Alternative observations:",alt; print "Depth:",depth; printf "Alternate fraction: %.3f\n",alt/depth}'
```

**Example output (synthetic data):**

```text
Alternative observations: 16
Depth: 24
Alternate fraction: 0.667
```

**Independent exercise:** If 4 of 20 usable reads support ALT, calculate the fraction. Why is this not enough to establish a real variant?

### Lesson 3.02: Alignment and variant detection formats

Pileup is a per-position summary of reads aligned to the reference. Standard six-column single-sample text mpileup: chromosome, one-based position, reference base, depth, read bases, base qualities. A dot or comma represents a reference match on forward/reverse strand; uppercase/lowercase letters represent non-reference bases on forward/reverse strand. `^` followed by one character marks the start of an alignment and encodes mapping quality; `$` ends an alignment. `+nSEQ` or `-nSEQ` encodes an insertion or deletion after the current base; `*` commonly represents a deletion placeholder. RNA skipped reference positions may have different markers. These characters are not all independent base observations. Do not use the length of the pileup base string as depth.

For a teaching row `chrToy1 251 A 5 .,GG, IIIII`, the five observed bases are three reference A matches and two alternative G observations. Its allele fraction is 2/5 = 0.4. This is an illustrative row, not actual chromosome evidence. The VCF format summarizes variant sites and sample genotypes rather than every pileup position.

**Laboratory script:** [02_pileup_format.sh](02_pileup_format.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/02_pileup_format.sh
```

**Implementation:**

```bash
printf 'chrToy1\t251\tA\t5\t.,GG,\tIIIII\n' | awk -F '\t' '{print "Chromosome:",$1; print "Position:",$2; print "Reference:",$3; print "Depth:",$4; print "Read bases:",$5; print "Qualities:",$6}'
```

**Example output (synthetic data):**

```text
Chromosome: chrToy1
Position: 251
Reference: A
Depth: 5
Read bases: .,GG,
Qualities: IIIII
```

**Independent exercise:** Decode `.,Tt.` at a reference A site. What do uppercase and lowercase alternatives indicate?

### Lesson 3.03: VCF: variants and genotypes

VCF starts with metadata lines beginning `##`; the `#CHROM` header describes columns. Eight mandatory columns: CHROM, POS (one-based), ID, REF, ALT, QUAL, FILTER, INFO. FORMAT and per-sample columns follow when genotypes are present. ALT can contain several comma-separated alternatives. `0/0` is homozygous reference, `0/1` heterozygous for the first ALT, `1/1` homozygous first ALT, `1/2` two distinct alternative alleles, `./.` missing diploid genotype. `|` denotes phased ordering; `/` unphased. INFO DP usually describes site depth according to its header, whereas sample DP describes a sample-specific depth. QUAL is a site-level Phred-scaled confidence in the variant call as defined by the caller, distinct from per-base quality and genotype GQ. PASS means the record passed applied filters; `.` may mean filters have not been applied. For indels, REF/ALT generally include an anchoring base.

Text VCF can be inspected with grep/awk; use BCFtools for structured genotype queries and transformations. Binary BCF is not plain text. Block-gzipped VCF and BCF can be indexed when sorted. Never confuse VCF record counts with the number of alternative alleles or sample genotypes.

**Laboratory script:** [03_vcf.sh](03_vcf.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/03_vcf.sh
```

**Implementation:**

```bash
printf 'Variant rows (without headers):\n'; grep -v '^#' demo_data/toy.vcf
printf 'PASS records: '; awk -F '\t' '$0 !~ /^#/ && $7=="PASS" {n++} END {print n+0}' demo_data/toy.vcf
printf 'Position, REF, ALT, genotype:\n'; awk -F '\t' '$0 !~ /^#/ {print $2,$4,$5,$10}' demo_data/toy.vcf
```

**Example output (synthetic data):**

```text
Variant rows (without headers):
chrToy1	251	.	A	C	50	PASS	DP=24	GT	0/1
chrToy1	520	.	A	C	12	LowQual	DP=4	GT	1/1
PASS records: 1
Position, REF, ALT, genotype:
251 A C 0/1
520 A C 1/1
```

**Independent exercise:** Explain why counting `grep -v "^#"` gives records, not necessarily unique genes or individual variants in each person.

### Lesson 3.04: Bowtie and Bowtie 2

The lecture uses Bowtie-family aligners to map large numbers of short reads against a reference. An index is a data structure built from the reference, reducing repeated work during searches (related to your algorithms course). Bowtie 1 and Bowtie 2 have different indexes and command syntax. Bowtie 2 supports gapped alignments; `bowtie2-build ref.fa prefix` builds the index, and `bowtie2 -x prefix -U reads.fq -S reads.sam` maps single-end FASTQ. For paired reads use `-1 R1.fq -2 R2.fq` rather than `-U`. `-p` controls threads, `--end-to-end` aligns the full read and `--local` allows clipping. The index prefix is not a FASTA filename. Use the correct assembly index for your reference; do not mix Bowtie 1 indexes with Bowtie 2. Diagnostic alignment rates are not automatically a measure of biological accuracy.

This optional exercise maps the synthetic DNA reads. All files are artificial, and exact mapping summaries may vary by version/settings. Bowtie 2 is not a general splice-aware genomic RNA-seq aligner.

**Laboratory script:** [04_bowtie2.sh](04_bowtie2.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/04_bowtie2.sh
```

**Optional — required tools:** bowtie2-build, bowtie2. Install these first.

**Implementation:**

```bash
mkdir -p results/bowtie
bowtie2-build demo_data/reference.fa results/bowtie/toy > results/bowtie/build.log 2>&1
bowtie2 -x results/bowtie/toy -U demo_data/dna.fq -S results/bowtie/dna.sam 2> results/bowtie/align.log
cat results/bowtie/align.log
```

**Expected output (tool-dependent):**

Index files under results/bowtie/ and dna.sam with alignment records; summary in align.log.

**Independent exercise:** Find the SAM output and examine the first alignment. Why is indexing done before mapping?

### Lesson 3.05: BWA: an alternative DNA aligner

BWA indexes the genome and uses the index to search for read locations. The course describes BWA commands including `index`, `aln`, `samse`/`sampe`, and `mem`. BWA-MEM is a seed-and-extend aligner used for many short DNA read applications; command syntax differs from Bowtie 2. Build an index using `bwa index -p prefix ref.fa`, then use `bwa mem prefix reads.fq` for single-end data. For paired reads append both FASTQ filenames, in mate order. `-t` chooses threads; `-R` can attach a read-group header specifying an ID and sample name. Send SAM stdout to a file or directly to samtools sort. Inspect flags, CIGAR, MAPQ and alignment summary. Index creation is normally done once per reference, then reused for multiple samples. Choice of aligner depends on data type, read lengths and study goals.

**Laboratory script:** [05_bwa.sh](05_bwa.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/05_bwa.sh
```

**Optional — required tools:** bwa, samtools. Install these first.

**Implementation:**

```bash
mkdir -p results/bwa
bwa index -p results/bwa/toy demo_data/reference.fa 2> results/bwa/build.log
bwa mem -t 1 -R '@RG\tID:toy\tSM:Toy' results/bwa/toy demo_data/dna.fq > results/bwa/dna.sam 2> results/bwa/align.log
samtools sort -o results/bwa/dna.sorted.bam results/bwa/dna.sam
samtools index results/bwa/dna.sorted.bam
samtools flagstat results/bwa/dna.sorted.bam
```

**Expected output (tool-dependent):**

Sorted, indexed DNA BAM and flagstat summary; inspect log files.

**Independent exercise:** Compare the BWA and Bowtie 2 summaries, if both are installed. Explain why different aligners might produce different results.

### Lesson 3.06: SAMtools mpileup: inspect read evidence

The mpileup command summarizes aligned bases at reference positions. `samtools mpileup -f reference.fa sorted.bam` produces human-readable pileup. A reference FASTA index (`samtools faidx`) facilitates reference lookup. `-r chrToy1:101-110` restricts the region and requires an indexed BAM. `-q` is a mapping-quality cutoff; `-Q` is a base-quality cutoff in samtools mpileup. BAQ (base alignment quality) adjusts base qualities near likely misalignments; overlapping mate handling and depth limits also affect counted evidence. A pileup is not itself a final call: a caller considers genotype likelihoods, error estimates and other assumptions. A zero coverage site does not prove the absence of variation.

This exercise uses the hand-created SAM rather than relying on alignment software. Read r1 spans 101–120 with 20 matches. The other read is spliced and does not contribute at that region. Text pileup is useful for learning and inspecting evidence; modern variant calling uses `bcftools mpileup` for likelihood input.

**Laboratory script:** [06_mpileup.sh](06_mpileup.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/06_mpileup.sh
```

**Optional — required tools:** samtools. Install these first.

**Implementation:**

```bash
mkdir -p results
samtools faidx demo_data/reference.fa
samtools sort -o results/toy.sorted.bam demo_data/toy.sam
samtools index results/toy.sorted.bam
samtools mpileup -f demo_data/reference.fa -r chrToy1:101-110 results/toy.sorted.bam > results/toy.pileup
head -n 3 results/toy.pileup
```

**Expected output (tool-dependent):**

A few text pileup rows, normally one covering read per displayed position; quality strings may vary.

**Independent exercise:** Change the region to chrToy1:191-200. Explain the pileup bases and why intron-skipping is not an ordinary deletion.

### Lesson 3.07: BCFtools: call, view, filter and query variants

The course teaches BCFtools for converting evidence from alignments into variant calls. Historical workflows passed binary likelihoods from SAMtools mpileup to BCFtools. Current versions use `bcftools mpileup -Ou -f ref.fa sample.bam | bcftools call -mv -Ov -o calls.vcf`. `-Ou` streams uncompressed BCF, `-m` uses the multiallelic caller, `-v` outputs variants only, `-Ov` writes plain VCF. This distinction is important because current SAMtools text mpileup cannot be piped to BCFtools call as if it were BCF.

`bcftools view -H file.vcf` shows records without header, `view -f PASS` selects PASS records, `query -f` extracts structured fields and `filter` applies expressions such as `QUAL<20` to mark or exclude records. `view -Oz` produces compressed VCF (BGZF); `index` builds an index for sorted compressed VCF/BCF. A fixed threshold is a teaching choice, not a universal reliable biological filter. Read the header to interpret tag definitions and the caller's ploidy model.

**Laboratory script:** [07_bcftools.sh](07_bcftools.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/07_bcftools.sh
```

**Optional — required tools:** bcftools. Install these first.

**Implementation:**

```bash
mkdir -p results
printf 'PASS records:\n'; bcftools view -H -f PASS demo_data/toy.vcf
printf 'Extract fields:\n'; bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' demo_data/toy.vcf
bcftools view -Oz -o results/toy.vcf.gz demo_data/toy.vcf
bcftools index -f results/toy.vcf.gz
```

**Expected output (tool-dependent):**

Two queried records, one PASS record; compressed VCF and CSI index created.

**Independent exercise:** Change the output format to include QUAL. Explain how FILTER differs from QUAL.

### Lesson 3.08: A complete introductory variant-calling workflow

Here the tools are connected end to end. The generator creates a random 1,200-base chromosome and an artificial substitution at position 251, supported by many synthetic DNA reads. There is no real human sample or clinical interpretation. The pipeline indexes the reference with BWA and SAMtools, aligns the FASTQ, attaches a sample read group, sorts and indexes the BAM, computes likelihoods using BCFtools mpileup, calls variants, and prints candidate sites. The raw VCF is deliberately named raw; high-quality production studies need study-specific QC, variant normalization/filtering, adequate coverage, duplicates handling, validated caller settings, reference metadata and independent validation. Small toy coverage is highly uneven and cannot validate the accuracy of a general variant calling pipeline.

The target artificial substitution is known to the generator, but whether a default caller reports it and its genotype depends on version, filtering and ploidy assumptions. Inspect the pileup and VCF rather than assuming an exact number of calls. Do not use this workflow to make clinical or somatic cancer calls.

**Laboratory script:** [08_variant_pipeline.sh](08_variant_pipeline.sh)

Run from the course directory:

```bash
bash 03-alignment-and-sequence-variation/08_variant_pipeline.sh
```

**Optional — required tools:** bwa, samtools, bcftools. Install these first.

**Implementation:**

```bash
mkdir -p results/variant
bwa index -p results/variant/ref demo_data/reference.fa 2> results/variant/index.log
samtools faidx demo_data/reference.fa
bwa mem -R '@RG\tID:toy\tSM:Toy' results/variant/ref demo_data/dna.fq 2> results/variant/map.log | samtools sort -o results/variant/aln.bam -
samtools index results/variant/aln.bam
bcftools mpileup -Ou -f demo_data/reference.fa results/variant/aln.bam | bcftools call -mv -Ov -o results/variant/raw.vcf
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' results/variant/raw.vcf
samtools mpileup -f demo_data/reference.fa -r chrToy1:251-251 results/variant/aln.bam
```

**Expected output (tool-dependent):**

Creates raw.vcf, sorted BAM and index; compare observed evidence at position 251. No exact call count claimed.

**Independent exercise:** Inspect position 251 in the pileup and VCF. If no call appears, investigate depth, MAPQ, base quality and caller options rather than forcing a result.


[Return to the complete study guide](../README.md).
