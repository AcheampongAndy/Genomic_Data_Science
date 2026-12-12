# Worked Laboratory Exercises

These worked examples use synthetic data to demonstrate reproducible analytical procedures. Run `python3 generate_demo_data.py` from the course directory before beginning. Each exercise presents intermediate results and their interpretation.

## A. From annotation to a gene and transcript count

The seven-column teaching annotation uses a gene ID, transcript ID, chromosome, strand, start, end and exon list. The same gene can occur on separated lines. First inspect the two ID fields:

```bash
cut -f1,2 demo_data/toy.genes
```

```text
G01    G01
G02    G02
G01    G01.2
G03    G03
G04    G04
G02    G02.2
G05    G05
```

The tab between fields is displayed as spaces here for readability. There are seven rows, but only five genes. If you run `cut -f1 ... | uniq`, the repeated G01 and G02 are not adjacent, so you get the wrong answer. Sort first:

```bash
cut -f1 demo_data/toy.genes | sort
```

```text
G01
G01
G02
G02
G03
G04
G05
```

Then append `| uniq -c`:

```text
      2 G01
      2 G02
      1 G03
      1 G04
      1 G05
```

The first column is a count and the second is the ID. For a real file first use `cut -f1,2 ... | sort -u | cut -f1` to remove repeated gene/transcript pairs. Append `| awk '$1==1'` to retain single-variant genes, or `| awk '$1>1'` for multiple variants, and then `| wc -l` to count them. There are three single-variant genes and two multi-variant genes in this example. This is about annotation multiplicity, not whether these isoforms are expressed in a tissue.

## B. Comparing three gene sets one step at a time

Begin by inspecting `head demo_data/conditionA.tsv`. It contains two fields separated by a tab; the second field is an invented measurement. Only the first field is relevant to set membership. We do not count repeated records twice.

```bash
mkdir -p results
cut -f1 demo_data/conditionA.tsv | LC_ALL=C sort -u > results/A.ids
cut -f1 demo_data/conditionB.tsv | LC_ALL=C sort -u > results/B.ids
cut -f1 demo_data/conditionC.tsv | LC_ALL=C sort -u > results/C.ids
```

| A | B | C |
|---|---|---|
| G01 | G01 | G01 |
| G02 | G02 | G02 |
| G03 | G04 | G03 |
| G05 | G05 | G04 |

First compare just A and B:

```bash
LC_ALL=C comm -12 results/A.ids results/B.ids
```

```text
G01
G02
G05
```

Now take that intermediate list and compare it with C:

```bash
LC_ALL=C comm -12 results/A.ids results/B.ids > results/AB.ids
LC_ALL=C comm -12 results/AB.ids results/C.ids
```

```text
G01
G02
```

Therefore the intersection has two genes. If you need the number rather than IDs, append `| wc -l`. `comm -23 A.ids B.ids` would give G03 (A but not B); however G03 is in C, so it is not exclusive to A across all three. To get the latter, take the A-only result and subtract C as well.

```bash
LC_ALL=C comm -23 results/A.ids results/B.ids | LC_ALL=C comm -23 - results/C.ids | wc -l
```

Output: `0`. Exactly two conditions? Concatenate the three individually deduplicated lists, sort them and count runs:

```bash
cat results/{A,B,C}.ids | LC_ALL=C sort | uniq -c | awk '$1==2 {print $2}'
```

Output: G03, G04 and G05. There are five genes in the union. Check that each ID is counted at most once per condition. The values in the second column have not been used at all, so none of these operations establishes differential expression.

## C. Coordinates and biological interpretation

The first exon of G01 occupies positions 101 through 200 in an inclusive GTF. Draw a number line: the first included base has zero-based index 100 and the last index 199. The BED representation is `chrToy1 100 200` and the Python slice is `seq[100:200]`. All give 100 bases. The second exon is 301–400, which has another 100 bases. The transcript is 200 bases after joining, but its genomic span is 300. The missing 100-base intron occupies 201–300.

For an interval overlap, E1 [100,200) and R2 [190,310) share [190,200), length 10. A read with `POS=191` and `CIGAR=10M100N10M` maps 10 bases in the first exon and 10 in the second. It consumes 120 reference positions but only 20 query bases. It provides splice-junction evidence, not evidence of 100 deleted bases in the DNA.

## D. From sequencing to a variant record

1. A FASTQ record contains sequence and base-quality estimates; it has no genomic location yet.
2. Bowtie 2 or BWA maps it to an indexed reference and returns a SAM alignment. One read may have several alignments; examine FLAG, MAPQ and CIGAR.
3. SAMtools sorts and indexes BAM; a coordinate index permits fast region access.
4. A pileup summarizes evidence from reads at a site. The artificial pileup `.,GG,` at reference A has 3 reference observations and 2 alternate G observations: alternate fraction 2/5 = 40%.
5. A variant caller estimates likelihoods and emits a VCF. `0/1` means reference and first alternate allele in an unphased diploid genotype. It does not mean two reads.
6. Apply justified filters and check coverage and evidence in IGV. A raw candidate is not a proven mutation.

You can run the full optional variant lab in Section 3 after installing its tools. The toy generator introduces a known alternate at position 251 but the exact caller output is not guaranteed. Check the reference base and pileup rather than treating missing calls as zero errors.

## E. From RNA-seq to a biological question

The invented count table contains six sample columns, three controls and three treated samples. For G01, control counts 10, 12, 8 have mean (10+12+8)/3 = 10; treated counts 30, 36, 24 have mean 30. The raw mean ratio is 30/10 = 3 and log2 ratio is approximately 1.585. This does not account for library size or biological variation, and is not a significance test. For G02, control mean 20 and treated mean 20 give ratio 1. For G03, mean control 1/3 and mean treated 2 yield ratio 6, illustrating why low-count ratios can be unstable. With real RNA-seq use suitable count data, sample design, normalization, an appropriate statistical model and multiple-testing correction.

The legacy course workflow is TopHat -> Cufflinks -> Cuffmerge -> Cuffdiff -> IGV. A modern learning workflow may be HISAT2 -> SAMtools -> StringTie or gene-count quantification -> statistical analysis -> IGV. These are not interchangeable in every setting: choose tools based on whether the goal is gene-level expression, transcript structure or isoform expression.

## F. Self-assessment checkpoints (with answers)

| Question | Check your understanding |
|---|---|
| Why quote a regex? | The shell should pass it to grep unchanged. |
| What does `grep '\.2$'` do? | Selects lines ending in a literal dot followed by 2. |
| Why sort before uniq? | uniq removes only adjacent equal lines. |
| Why is `sort a > a` unsafe? | The shell truncates a before sort can read it. |
| How many bases in GTF 10–20? | 11; corresponding BED is [9,20). |
| What does flag 16 indicate? | Alignment on the reverse strand (bit 16). |
| What does flag 147 encode? | 128+16+2+1: second mate, reverse strand, proper pair, paired. |
| Query/reference consumption of 8M2I7M1D? | 17 query bases, 16 reference bases. |
| What does an unmapped record mean? | No mapped location was reported for that alignment. |
| MAPQ vs base quality? | Mapping confidence vs nucleotide-call confidence. |
| What is Q30 error probability? | 0.001, or 0.1%. |
| Does 0 coverage prove no variation? | No; it means the site has no usable observations in the chosen analysis. |
| What does VCF 1/2 mean? | Two distinct alternate alleles in an unphased diploid genotype. |
| Why use spliced alignment for RNA? | Mature RNA can join exons separated by introns in the genome. |
| Does expression alone establish spatial localization? | No; spatial measurements or suitable complementary evidence are needed. |

[Return to the complete study guide](README.md).
