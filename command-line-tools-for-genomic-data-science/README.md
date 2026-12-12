# Command Line Tools for Genomic Data Science

**Academic tutorials and reproducible laboratory exercises**  
**Scope:** Unix/Linux, genomic data formats, sequence alignment, variant analysis and transcriptomics

## Overview

This educational resource introduces command-line methods for genomic data analysis, progressing from fundamental Unix operations to reference-based DNA and RNA sequencing workflows. It is designed for students and researchers with introductory knowledge of molecular biology and programming. No previous experience with bioinformatics software is required for the introductory sections.

Each lesson integrates conceptual foundations, command syntax, a reproducible laboratory script, interpretation of results and an independent exercise. Small synthetic datasets allow the computational principles to be examined without requiring access to large sequencing files.

## Contents

- [Learning outcomes](#learning-outcomes)
- [Genomic analysis workflows](#overview-of-genomic-analysis-workflows)
- [Laboratory setup](#laboratory-setup-and-execution)
- [Section 1: Basic Unix commands](#1-basic-unix-commands)
- [Section 2: Sequences and genomic features](#2-sequences-and-genomic-features)
- [Section 3: Alignment and sequence variation](#3-alignment-and-sequence-variation)
- [Section 4: Tools for transcriptomics](#4-tools-for-transcriptomics)
- [Research applications](#5-research-applications-and-methodological-limitations)
- [Attribution](#6-attribution-and-responsible-use)
- [References and resources](#7-resources)

## Learning outcomes

Upon completing the tutorials, readers should be able to:

- Navigate a Unix environment and construct reproducible shell pipelines.
- Extract, compare and summarise genomic annotation records using standard text-processing utilities.
- Interpret FASTA, FASTQ, GFF/GTF, BED, SAM/BAM and VCF representations.
- Explain reference indexing, read alignment, sequence variation and variant calling.
- Describe splice-aware alignment, transcript reconstruction and expression quantification.
- Evaluate genomic evidence through quality control, visual inspection and appropriate statistical reasoning.

## Overview of genomic analysis workflows

Command-line bioinformatics combines specialised programs through a common shell interface. Sequence files, reference assemblies and annotation records are processed to obtain alignments, candidate variants or transcript abundance estimates. The following schematic illustrates two reference-based analysis workflows.

```text
Reference FASTA + annotation GTF/GFF/BED   +   sequencing FASTQ
                    |                              |
                    +---------- alignment ---------+
                                   |
                               SAM / BAM
                         /                    \
                  DNA variant analysis        RNA-seq analysis
                   pileup -> VCF              spliced BAM -> GTF / counts
                         \                    /
                          QC and visualization (IGV)
```

Do not confuse a gene annotation with an expression measurement, an alignment with an assembled genome, or a variant call with a confirmed biological finding. These are different data objects.

## Laboratory setup and execution

1. Open a terminal in this course directory. Run `pwd` and `ls` to check that you see `generate_demo_data.py`.
2. Confirm you have Bash and Python 3: `bash --version` and `python3 --version`.
3. Generate the original artificial practice data (no downloads needed):

   ```bash
   python3 generate_demo_data.py
   ```

4. Open each lesson below, read the explanation, type the commands one at a time, and predict the output before checking it. You may also run the provided `.sh` file directly:

   ```bash
   bash 01-basic-unix-commands/01_shell.sh
   bash 01-basic-unix-commands/11_gene_variants.sh
   ```

5. After the first two sections, run `bash tests/test_basics.sh` to repeat all standard-library/shell demonstrations. The optional tool labs print a clear missing-tool message if a required program is unavailable. Legacy workflows are included for historical context; use the maintained alternatives for the supplementary laboratories.

### Optional bioinformatics software

The introductory exercises require only GNU/Linux commands, Bash and Python 3. The optional labs use SAMtools, BEDTools, Bowtie 2, BWA, BCFtools, HISAT2 and StringTie. For Ubuntu/Debian, first inspect packages and install only the tools you need if you are authorized to install them:

```bash
sudo apt update
sudo apt install samtools bedtools bowtie2 bwa bcftools hisat2 stringtie
```

Availability and package versions depend on your distribution. On a shared server use its supported modules or environments; do not run sudo without permission. Check versions with `samtools --version`, `bcftools --version`, `bedtools --version`, `bowtie2 --version`, `hisat2 --version`, `stringtie --version`; running `bwa` by itself prints its version/usage. IGV Desktop is a separate graphical program; see the official link in Resources.

### What the generated files contain

| File | What it represents |
|---|---|
| `demo_data/reference.fa` | Two entirely artificial reference sequences |
| `demo_data/toy.genes` | Seven-column headerless gene/transcript annotation; 1-based inclusive |
| `demo_data/conditionA.tsv`, `conditionB.tsv`, `conditionC.tsv` | Headerless gene lists and illustrative values; A intentionally repeats an ID |
| `demo_data/samples.tsv` | Six illustrative samples; condition and replicate |
| `demo_data/dna.fq`, `rna.fq` | Artificial single-end reads; four lines per record, Phred+33 |
| `demo_data/annotation.gtf`, `annotation.gff3` | Example feature structures in standard formats |
| `demo_data/exons.bed`, `regions.bed`, `merge.bed` | Artificial genomic intervals, zero-based half-open |
| `demo_data/toy.sam` | Hand-built alignment records: two mapped, one unmapped |
| `demo_data/toy.vcf` | Two constructed teaching variant records, not caller output |
| `demo_data/counts.tsv` | Illustrative gene count matrix with a header |

Generated inputs and outputs (`demo_data/`, `results/`) are ignored by Git. They are not distributed in this archive. Running the generator again overwrites the synthetic input files, so do not place your real data there. Commands use `LC_ALL=C` in the scripts for reproducible sorting. All exercises use new artificial data and are distinct from graded course questions.

## Curriculum and laboratory index

| Section | Lessons | Focus |
|---|---:|---|
| 1 | 12 | [Basic Unix Commands](#1-basic-unix-commands) |
| 2 | 11 | [Sequences and Genomic Features](#2-sequences-and-genomic-features) |
| 3 | 8 | [Alignment and Sequence Variation](#3-alignment-and-sequence-variation) |
| 4 | 8 | [Tools for Transcriptomics](#4-tools-for-transcriptomics) |

Supporting resources: [Command-line reference guide](CHEAT_SHEET.md) and [Worked laboratory exercises](WORKED_PRACTICE.md). Each section is also available as a standalone chapter: [Unix](01-basic-unix-commands/README.md), [Genomic features](02-sequences-and-genomic-features/README.md), [Alignment and variation](03-alignment-and-sequence-variation/README.md), and [Transcriptomics](04-tools-for-transcriptomics/README.md).

**Reproducibility and validation:** The standard shell and Python demonstrations are covered by the included test suite. External-tool protocols describe expected outputs; execution depends on the installed software and version. IGV exercises require a local graphical session. Synthetic results illustrate computational methods and should not be interpreted as biological findings.

## 1. Basic Unix Commands

**Learning objectives:** Become comfortable navigating the terminal, understanding files, selecting columns, sorting and counting unique records, and comparing sets of genes.

### Lesson 1.01: The terminal, the shell and commands

The terminal is a window for communicating with the operating system. Bash is the program that interprets the command you type. A command usually has a name, optional switches and arguments: `head -n 2 file.tsv` means run `head`, request two lines, and read `file.tsv`. Do not type the displayed shell prompt (`user@machine:~$`). Press Enter to execute. Command execution follows the supplied syntax; inspect arguments and paths before execution.

`echo` prints text; `pwd` gives your current directory; `date` displays the system clock; `man cut` opens the manual (press `q` to exit). `command -v cut` tells you where a command is installed. A shell error such as `command not found` means the executable was not found; `No such file or directory` usually means you are in the wrong directory or supplied a wrong path. Check `pwd` and `ls` first. In Bash, spaces divide arguments unless protected by quotation marks.

**Laboratory script:** [01_shell.sh](01-basic-unix-commands/01_shell.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/01_shell.sh
```

**Implementation:**

```bash
echo 'Hello, genomic data science'
printf '%s\n' 'Two words stay together when quoted.'
command -v cut | sed 's|.*/|Installed command: |'
```

**Example output (synthetic data):**

```text
Hello, genomic data science
Two words stay together when quoted.
Installed command: cut
```

**Independent exercise:** Try `echo ACGT` and `man grep`. Explain the difference between a terminal and Bash.

### Lesson 1.02: Files, directories and paths

A file contains information; a directory organizes files. `/` is the root, `~` is your home directory, `.` is your current directory and `..` is its parent. Absolute paths start at `/`; relative paths are interpreted relative to the current working directory. Use `cd` to move, `pwd` to confirm location and `ls` to see files. Use `ls -lh` for size and permissions, `ls -lt` to order by modification time, `ls -a` to show hidden files. Linux names are case-sensitive. Put a path such as `"My Course/file.txt"` in quotes when it contains spaces.

A listing starting with `d` represents a directory; `-` indicates a regular file. The next nine symbols represent owner/group/other read, write and execute permissions. Reading a genomic file and running a shell script are different actions: the script may need `chmod +x script.sh`, whereas `bash script.sh` does not require its executable bit.

**Laboratory script:** [02_paths.sh](01-basic-unix-commands/02_paths.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/02_paths.sh
```

**Implementation:**

```bash
mkdir -p results/path_demo/sub
cd results/path_demo/sub
printf 'Current directory name: '; basename "$PWD"
cd ..
printf 'Parent directory name: '; basename "$PWD"
ls -1
```

**Example output (synthetic data):**

```text
Current directory name: sub
Parent directory name: path_demo
sub
```

**Independent exercise:** From the course directory, enter `demo_data` and return using `cd ..`. Predict where `cd ~` takes you.

### Lesson 1.03: File naming and wildcards

Bash expands filename patterns before a command starts. `*` matches zero or more characters; `?` matches exactly one character; `[AB]` matches one of A or B. `condition{A,B}.tsv` uses brace expansion to construct two names; it is not a regular expression. `*.fa` selects files by name, not by their content. With no matching names Bash often passes the literal pattern; inspect what would match before applying any destructive action. Quoted glob patterns are not expanded by the shell. In contrast, `grep` uses a regular expression to search *inside* files, so quote its expression. In regex, `.` matches any one character; in a shell glob `.` is an ordinary dot.

**Laboratory script:** [03_wildcards.sh](01-basic-unix-commands/03_wildcards.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/03_wildcards.sh
```

**Implementation:**

```bash
cd demo_data
printf '%s\n' condition?.tsv
printf '%s\n' condition[AB].tsv
printf '%s\n' condition{A,C}.tsv
```

**Example output (synthetic data):**

```text
conditionA.tsv
conditionB.tsv
conditionC.tsv
conditionA.tsv
conditionB.tsv
conditionA.tsv
conditionC.tsv
```

**Independent exercise:** Predict the files selected by `condition[BC].tsv`. Why is `*.tsv` different from a grep expression?

### Lesson 1.04: Creating, copying, moving and removing content

`mkdir -p path` creates directories including missing parents. `touch file` creates an empty file if absent or updates its timestamp if present. `cp source destination` copies; `mv source destination` moves or renames; `rm` deletes. A directory copy normally needs `cp -r`; `rmdir` removes an empty directory. On the command line, deletion may bypass the trash, so practise only on disposable files. Never run `rm -rf` on an unverified path. `cp -i` and `mv -i` ask before overwriting. `nano filename` opens a simple editor; in Vim, `i` begins insertion and Esc followed by `:wq` saves and quits. Use `chmod +x` when you want `./script.sh` to execute a script. Do not change original data in place when a new result file will do.

**Laboratory script:** [04_file_operations.sh](01-basic-unix-commands/04_file_operations.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/04_file_operations.sh
```

**Implementation:**

```bash
mkdir -p results/file_demo
cp demo_data/samples.tsv results/file_demo/copy.tsv
mv results/file_demo/copy.tsv results/file_demo/renamed.tsv
touch results/file_demo/temporary.txt
rm results/file_demo/temporary.txt
ls -1 results/file_demo
```

**Example output (synthetic data):**

```text
renamed.tsv
```

**Independent exercise:** Create a disposable folder and copy an annotation into it. Rename the copy without changing the original.

### Lesson 1.05: Accessing content I: cat, more and less

`cat` writes file contents to standard output. It is convenient for short TSV tables but can flood the terminal with a long genome. `more` pages forward; `less` allows forward/backward movement, `/pattern` to search, `n` for the next hit and `q` to quit. Genome sequence files, gene annotations and sample metadata serve different purposes. Here `reference.fa` holds sequences; `toy.genes` holds gene locations; `samples.tsv` holds the experimental design. Inspect the file before assuming the first row is a header, or assuming tabs separate columns. `cat -T` shows tab characters as `^I` on GNU/Linux; `cat -A` also marks line ends. A wrapped display is not necessarily a newline in the file.

**Laboratory script:** [05_inspect.sh](01-basic-unix-commands/05_inspect.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/05_inspect.sh
```

**Implementation:**

```bash
cat demo_data/samples.tsv
printf '\nFirst annotation record with visible tabs:\n'
head -n 1 demo_data/toy.genes | cat -T
```

**Example output (synthetic data):**

```text
S1	control	1
S2	control	2
S3	control	3
S4	treated	1
S5	treated	2
S6	treated	3

First annotation record with visible tabs:
G01^IG01^IchrToy1^I+^I101^I400^I(101-200,301-400)
```

**Independent exercise:** Open `less demo_data/reference.fa`, search for `chrToy2` and exit with `q`.

### Lesson 1.06: Accessing content II: head, tail, wc

`head -n N` gives the first N lines; `tail -n N` the last N. `wc -l` counts newline characters, `wc -w` counts whitespace-separated words, and `wc -c` counts bytes. None automatically counts genes or reads. A conventional FASTQ record is four lines, but some FASTQ files are wrapped; use a real parser for arbitrary FASTQ. A FASTA record starts with `>` and can span many sequence lines, so count its headers with `grep -c '^>'`. A gene annotation may have multiple rows per gene. Always ask what a line represents before counting.

`wc -l file` prints the count and filename, but `wc -l < file` prints only the count. A missing final newline can make `wc -l` smaller than the number of logical records.

**Laboratory script:** [06_count.sh](01-basic-unix-commands/06_count.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/06_count.sh
```

**Implementation:**

```bash
head -n 2 demo_data/toy.genes
tail -n 1 demo_data/toy.genes
printf 'Annotation lines: '; wc -l < demo_data/toy.genes
printf 'FASTA records: '; grep -c '^>' demo_data/reference.fa
printf 'FASTQ lines: '; wc -l < demo_data/dna.fq
```

**Example output (synthetic data):**

```text
G01	G01	chrToy1	+	101	400	(101-200,301-400)
G02	G02	chrToy1	-	501	650	(501-550,601-650)
G05	G05	chrToy1	+	801	900	(801-900)
Annotation lines: 7
FASTA records: 2
FASTQ lines: 184
```

**Independent exercise:** Find the number of reads in the generated four-line FASTQ. Why cannot you divide the FASTA line count by two?

### Lesson 1.07: Redirecting content and connecting commands

Every command normally reads standard input (stdin), writes standard output (stdout), and sends diagnostics to standard error (stderr). `>` writes stdout to a file, overwriting it; `>>` appends; `<` reads stdin from a file; `2>` redirects errors. A pipe `|` connects stdout of one command directly to stdin of another. `tee file` saves and displays the same stream. `set -o pipefail` helps detect failures in earlier stages. These are shell operations, not commands that belong to a particular bioinformatics tool.

Important: `sort genes.txt > genes.txt` destroys the input before `sort` reads it, because Bash opens the output first. Use `sort -o genes.txt genes.txt` or write to a different file. A nonzero exit status signals that a command did not report success; `grep` uses status 1 for no matching lines. Do not assume a file was created correctly merely because it exists.

**Laboratory script:** [07_redirection.sh](01-basic-unix-commands/07_redirection.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/07_redirection.sh
```

**Implementation:**

```bash
mkdir -p results
cut -f1 demo_data/toy.genes > results/raw_genes.txt
sort -u results/raw_genes.txt -o results/unique_genes.txt
wc -l < results/unique_genes.txt
printf 'A\n' > results/append_demo.txt
printf 'B\n' >> results/append_demo.txt
cat results/append_demo.txt
```

**Example output (synthetic data):**

```text
5
A
B
```

**Independent exercise:** Save only the first two columns of the annotation. Check the new file using `head`.

### Lesson 1.08: Querying content: grep, cut, sort, uniq and awk

**grep** selects matching lines. `grep -i` ignores case, `-v` inverts, `-c` counts matching lines, `-n` prints line numbers, `-E` enables extended regular expressions, `-F` treats the pattern literally, and `-w` matches whole words (not necessarily a full TSV field). In a regex, `^` anchors the beginning, `$` the end, `.` matches one character, `\.` a literal dot, `[0-9]` one digit, `*` zero or more of the preceding pattern and `+` one or more with `-E`. Thus `grep '\.2$'` finds only IDs ending in `.2`; without `$`, `.21` is also a hit. Quote regex patterns to prevent Bash expanding them.

**cut** selects fields. `cut -f1,2` gets columns 1 and 2, `-f1-4` a range, `-f1,4` non-adjacent fields. The default separator is a tab; `cut -d',' -f2` uses a comma (not a full CSV parser). `cut -c1-5` selects characters instead of fields.

**sort** reorders lines. `sort -u` removes repeated identical lines; `sort -n` orders numbers numerically; `sort -k5,5n` orders by numeric field 5. `uniq` removes adjacent duplicates only; `uniq -c` prints counts for runs; sort first unless already grouped. `awk -F '\t' '$4=="-" {print $1}'` uses tab-separated fields and prints gene IDs from negative-strand records. `awk` is an additional practice tool for exact field tests and simple arithmetic.

**Laboratory script:** [08_query.sh](01-basic-unix-commands/08_query.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/08_query.sh
```

**Implementation:**

```bash
printf 'Columns 1 and 2:\n'
cut -f1,2 demo_data/toy.genes
printf '\nTranscript IDs ending in .2:\n'
cut -f2 demo_data/toy.genes | grep '\.2$'
printf '\nTranscript records per gene:\n'
cut -f1 demo_data/toy.genes | sort | uniq -c
printf '\nUnique negative-strand genes:\n'
awk -F '\t' '$4=="-" {print $1}' demo_data/toy.genes | sort -u
```

**Example output (synthetic data):**

```text
Columns 1 and 2:
G01	G01
G02	G02
G01	G01.2
G03	G03
G04	G04
G02	G02.2
G05	G05

Transcript IDs ending in .2:
G01.2
G02.2

Transcript records per gene:
      2 G01
      2 G02
      1 G03
      1 G04
      1 G05

Unique negative-strand genes:
G02
G04
```

**Independent exercise:** Use cut and grep to find transcript IDs with numeric suffixes, then use awk to select a chromosome by an exact field match.

### Lesson 1.09: Comparing files: diff and comm

`diff` compares lines in two files and describes changes that would turn the first into the second. In its normal output, `<` marks a line from the first and `>` one from the second. `diff -u` adds context, and `diff` returns status 1 for differences, not a program failure. It is useful for comparing versions of an annotation. For set comparisons, use `comm`: both inputs must be sorted under the same locale. Column 1 contains items only in A, column 2 items only in B, column 3 items common to both. `comm -12` hides columns 1 and 2; `-23` hides 2 and 3; `-13` hides 1 and 3. Deduplicate before using these commands to count unique genes. `LC_ALL=C` provides consistent lexical ordering in these demonstrations.

**Laboratory script:** [09_compare.sh](01-basic-unix-commands/09_compare.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/09_compare.sh
```

**Implementation:**

```bash
mkdir -p results
cut -f1 demo_data/conditionA.tsv | sort -u > results/A.ids
cut -f1 demo_data/conditionB.tsv | sort -u > results/B.ids
printf 'Common:\n'; comm -12 results/A.ids results/B.ids
printf 'A only:\n'; comm -23 results/A.ids results/B.ids
printf 'B only:\n'; comm -13 results/A.ids results/B.ids
printf 'diff changes:\n'; diff results/A.ids results/B.ids || test "$?" -eq 1
```

**Example output (synthetic data):**

```text
Common:
G01
G02
G05
A only:
G03
B only:
G04
diff changes:
3c3
< G03
---
> G04
```

**Independent exercise:** Predict the common and exclusive sets from the input tables; check using both `comm` and `diff`.

### Lesson 1.10: Archiving and compressing data

An archive gathers multiple files into one container; compression reduces byte size. `tar -cf archive.tar files` creates an archive, `tar -tf` lists it, and `tar -xf` extracts. Add `z` for gzip compression: `tar -czf` creates `.tar.gz`; `tar -tzf` lists; `tar -xzf` extracts. Inspect the member names first and extract into a new empty folder to avoid accidental overwrites. `gzip -c file > file.gz` compresses while keeping the input; `gzip -dc file.gz` decompresses to stdout; `zcat file.gz` on Linux is convenient for inspection. gzip by itself is not a multi-file archiver. A normal gzip file is not automatically a block-gzip file suitable for tabix indexing. Restricted genomic data must not be redistributed.

**Laboratory script:** [10_archive.sh](01-basic-unix-commands/10_archive.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/10_archive.sh
```

**Implementation:**

```bash
mkdir -p results/archive_demo
 tar -czf results/archive_demo/metadata.tar.gz -C demo_data samples.tsv toy.genes
 tar -tzf results/archive_demo/metadata.tar.gz
 gzip -c demo_data/samples.tsv > results/archive_demo/samples.tsv.gz
 gzip -dc results/archive_demo/samples.tsv.gz | wc -l
```

**Example output (synthetic data):**

```text
samples.tsv
toy.genes
6
```

**Independent exercise:** Extract the archive into a new directory using `tar -xzf ... -C directory`; compare the extracted metadata with the originals.

### Lesson 1.11: Practical I: chromosomes, genes and transcript variants

A gene is an annotated genomic locus. A transcript is an RNA product from it; alternative splicing can produce multiple transcript models with different exon structures. In our original seven-field format, column 1 is gene, 2 transcript, 3 chromosome, 4 strand, 5 genomic start, 6 genomic end and 7 exon list. Multiple rows may have the same gene ID. Count unique genes with `cut -f1 | sort -u | wc -l`, transcripts with `cut -f2 | sort -u | wc -l` when transcript IDs are globally unique. To count variants per gene, deduplicate gene/transcript pairs first, then count each gene ID. A single splice variant means one annotated transcript, not one exon. A transcript without `.2` can still have siblings: the suffix is not the way to decide if the gene has exactly one transcript.

`awk '$1 == 1'` selects count 1 from `uniq -c`, whereas `awk '$1 > 1'` selects multiple variants. `grep -E '^ *1 '` can also select the padded count 1. For inclusive coordinates a span is end minus start plus one; that includes introns, unlike the sum of non-overlapping exon lengths.

**Laboratory script:** [11_gene_variants.sh](01-basic-unix-commands/11_gene_variants.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/11_gene_variants.sh
```

**Implementation:**

```bash
printf 'Chromosomes: '; grep -c '^>' demo_data/reference.fa
printf 'Unique genes: '; cut -f1 demo_data/toy.genes | sort -u | wc -l
printf 'Unique transcripts: '; cut -f2 demo_data/toy.genes | sort -u | wc -l
printf 'Single-variant genes:\n'
cut -f1,2 demo_data/toy.genes | sort -u | cut -f1 | sort | uniq -c | awk '$1==1'
printf 'Multi-variant genes:\n'
cut -f1,2 demo_data/toy.genes | sort -u | cut -f1 | sort | uniq -c | awk '$1>1'
```

**Example output (synthetic data):**

```text
Chromosomes: 2
Unique genes: 5
Unique transcripts: 7
Single-variant genes:
      1 G03
      1 G04
      1 G05
Multi-variant genes:
      2 G01
      2 G02
```

**Independent exercise:** Count single-variant genes using grep instead of awk. Check that single-variant plus multi-variant genes equals all unique genes.

### Lesson 1.12: Practical II: compare three conditions

The same shell set operations work for gene lists from separate conditions or species. In the course, cross-species comparison is illustrated with simplified names; real cross-species analysis requires an orthology mapping rather than assuming identical identifiers mean the same gene. Our condition tables have two columns, gene and an illustrative measurement. Membership means a gene occurs in the supplied list, not that it is statistically differentially expressed. For a fair intersection, extract IDs and sort uniquely in each list before comparing.

For three conditions, intersect A with B, then intersect that result with C. `comm -12 - results/C.ids` reads the first input from the pipe. To find genes exclusively in A across all three, remove both B and C from A. To get the union, concatenate the three unique lists and sort uniquely. Alternatively, a gene that appears three times after concatenating individually deduplicated lists is in all three. The same operation on raw rows can overcount duplicated transcript records.

**Laboratory script:** [12_condition_sets.sh](01-basic-unix-commands/12_condition_sets.sh)

Run from the course directory:

```bash
bash 01-basic-unix-commands/12_condition_sets.sh
```

**Implementation:**

```bash
mkdir -p results
for condition in A B C; do
    cut -f1 "demo_data/condition${condition}.tsv" | sort -u > "results/${condition}.ids"
done
printf 'A and B: '; comm -12 results/A.ids results/B.ids | wc -l
printf 'A but not B: '; comm -23 results/A.ids results/B.ids | wc -l
printf 'All three:\n'; comm -12 results/A.ids results/B.ids | comm -12 - results/C.ids
printf 'All three count: '; comm -12 results/A.ids results/B.ids | comm -12 - results/C.ids | wc -l
printf 'Only A across three:\n'; comm -23 results/A.ids results/B.ids | comm -23 - results/C.ids
printf 'Union count: '; cat results/{A,B,C}.ids | sort -u | wc -l
```

**Example output (synthetic data):**

```text
A and B: 3
A but not B: 1
All three:
G01
G02
All three count: 2
Only A across three:
Union count: 5
```

**Independent exercise:** Find genes present in exactly two of the three conditions using `cat`, `sort`, `uniq -c` and `awk`. Expected: G03, G04, G05.


## 2. Sequences and Genomic Features

**Learning objectives:** Understand genomic file formats, coordinate systems, alignment records and interval comparisons before using analysis tools.

### Lesson 2.01: Molecular biology primer

The genome is the complete DNA sequence of an organism. A chromosome is one long DNA molecule (with associated proteins); a gene is a locus with a functional product. DNA has two complementary antiparallel strands, A pairs with T and C with G. Transcription uses one DNA strand as a template to make RNA; RNA uses U instead of T. In a protein-coding gene, mature mRNA is translated into amino acids in triplets called codons. The untranslated regions (UTRs) are exonic but not translated; not all transcripts encode proteins.

A reference genome describes the sequence; an annotation tells where genes, exons and other features are. A transcript can span many genomic bases but contain fewer bases after introns are removed. On the negative strand, the transcription order is decreasing genomic coordinate, and the sequence must be reverse-complemented. The toy G01 model has two exons of 100 bases separated by a 100-base intron. Its genomic span is 300 bases and its spliced transcript is 200 bases. The genome itself does not change when a cell expresses a different transcript.

**Laboratory script:** [01_biology.sh](02-sequences-and-genomic-features/01_biology.sh)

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

**Laboratory script:** [02_sequence_formats.sh](02-sequences-and-genomic-features/02_sequence_formats.sh)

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

**Laboratory script:** [03_annotation.sh](02-sequences-and-genomic-features/03_annotation.sh)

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

**Laboratory script:** [04a_alignment_sam.sh](02-sequences-and-genomic-features/04a_alignment_sam.sh)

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

**Laboratory script:** [04b_flag_cigar.sh](02-sequences-and-genomic-features/04b_flag_cigar.sh)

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

**Laboratory script:** [05_extract_sequence.sh](02-sequences-and-genomic-features/05_extract_sequence.sh)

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

**Laboratory script:** [06_resources.sh](02-sequences-and-genomic-features/06_resources.sh)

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

**Laboratory script:** [07_samtools_basics.sh](02-sequences-and-genomic-features/07_samtools_basics.sh)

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

**Laboratory script:** [08_samtools_view.sh](02-sequences-and-genomic-features/08_samtools_view.sh)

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

**Laboratory script:** [09_bedtools_intersect.sh](02-sequences-and-genomic-features/09_bedtools_intersect.sh)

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

**Laboratory script:** [10_bedtools_conversion.sh](02-sequences-and-genomic-features/10_bedtools_conversion.sh)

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


## 3. Alignment and Sequence Variation

**Learning objectives:** Trace a DNA read from FASTQ through reference mapping to a candidate variant record and interpret the supporting evidence.

### Lesson 3.01: Sequence variation and the alignment workflow

Sequence variation means that DNA in a sample differs from the reference. A substitution replaces a base; an insertion or deletion changes sequence length (indel). A SNP is a single-nucleotide polymorphism; not every newly observed SNV is established as a polymorphism. Larger events include copy-number changes and rearrangements. A reference allele is the base in the chosen reference, not necessarily the most common or healthy allele. Multiple reads supporting an alternative allele can be evidence of a variant, but sequencing error, mapping ambiguity, systematic bias and contamination must be considered.

Depth is the number of usable reads covering a position; alternate allele fraction is the count supporting ALT divided by usable depth. In an ideal diploid heterozygote one may expect roughly half the reads to support the alternate allele, but sampling and bias change that fraction. A small fraction is not automatically an error, especially in cancer or mixed samples. Germline and somatic analyses require different assumptions and often different tools. Basic germline calling in this course is not a validated cancer somatic pipeline.

Workflow: FASTQ -> reference index -> alignment SAM/BAM -> coordinate sorting/indexing -> pileup/genotype likelihoods -> variant calling VCF/BCF -> filtering and interpretation.

**Laboratory script:** [01_variation.sh](03-alignment-and-sequence-variation/01_variation.sh)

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

**Laboratory script:** [02_pileup_format.sh](03-alignment-and-sequence-variation/02_pileup_format.sh)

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

**Laboratory script:** [03_vcf.sh](03-alignment-and-sequence-variation/03_vcf.sh)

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

**Laboratory script:** [04_bowtie2.sh](03-alignment-and-sequence-variation/04_bowtie2.sh)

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

**Laboratory script:** [05_bwa.sh](03-alignment-and-sequence-variation/05_bwa.sh)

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

**Laboratory script:** [06_mpileup.sh](03-alignment-and-sequence-variation/06_mpileup.sh)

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

**Laboratory script:** [07_bcftools.sh](03-alignment-and-sequence-variation/07_bcftools.sh)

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

**Laboratory script:** [08_variant_pipeline.sh](03-alignment-and-sequence-variation/08_variant_pipeline.sh)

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


## 4. Tools for Transcriptomics

**Learning objectives:** Understand the purpose of splice-aware alignment, assembly, abundance estimation, differential analysis and visual validation, including the legacy tools used in the course.

### Lesson 4.01: Transcriptomics overview and alternative splicing

The genome is the inherited DNA reference; the transcriptome is the set of RNA molecules expressed in a biological sample at a particular time. Cells with nearly identical DNA can differ in RNA abundance. A gene may have several isoforms because of different splice junctions, transcription starts or ends. Exon skipping, alternative donor/acceptor sites and intron retention can change transcript structures. The number of annotated transcripts in a GTF is not expression level. Likewise, a gene absent from an observed read list may be below detection rather than truly absent.

RNA-seq reads originate from RNA-derived cDNA fragments; coverage across exons and reads crossing splice junctions provide evidence about transcript structure. Different transcripts may share many exons, so assigning short reads to a specific isoform can be ambiguous. The course investigates gene/transcript discovery, abundance estimation and differences across conditions. Bulk RNA-seq measures a mixture of cells. In cancer genomics, expression changes may reflect cell-type composition as well as changes within a cell type; expression alone does not establish a spatial cell arrangement.

**Laboratory script:** [01_transcriptome.sh](04-tools-for-transcriptomics/01_transcriptome.sh)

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

**Laboratory script:** [02_rna_seq.sh](04-tools-for-transcriptomics/02_rna_seq.sh)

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

**Laboratory script:** [03a_splice_mapping.sh](04-tools-for-transcriptomics/03a_splice_mapping.sh)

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

**Laboratory script:** [03b_workflow_scripts.sh](04-tools-for-transcriptomics/03b_workflow_scripts.sh)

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

**Laboratory script:** [04_assembly.sh](04-tools-for-transcriptomics/04_assembly.sh)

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

**Laboratory script:** [05_differential.sh](04-tools-for-transcriptomics/05_differential.sh)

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

**Laboratory script:** [06a_igv_prepare.sh](04-tools-for-transcriptomics/06a_igv_prepare.sh)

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

**Laboratory script:** [06b_igv_inspect.sh](04-tools-for-transcriptomics/06b_igv_inspect.sh)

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


## 5. Research applications and methodological limitations

These tools form the starting point for larger bioinformatics analyses. For genomic studies, record exact reference assembly, annotation release, sample metadata, software version, parameters and QC. For transcriptomics, a count matrix and metadata are inputs to statistical models; differential expression requires a justified design, normalization and multiple-testing control. For spatial or single-cell data, additional preprocessing and specialized methods are necessary. Bulk RNA expression does not directly measure spatial cell locations or biological interactions. The tiny artificial examples in this guide teach computational mechanics; they do not support biological conclusions.

## 6. Attribution and responsible use

The curriculum is informed by [Command Line Tools for Genomic Data Science](https://www.coursera.org/learn/genomic-tools), taught by Liliana Florea at Johns Hopkins University through Coursera. This is an independent educational resource, not an official course publication. The supplementary explanations and laboratory examples were prepared with AI assistance using synthetic data. Original course materials, graded assessment solutions and restricted datasets are not redistributed. Third-party software and documentation remain subject to their respective licences. See the [Coursera Terms of Use and Honor Code](https://www.coursera.org/about/terms).

## 7. Resources

The following references provide authoritative specifications, software manuals and additional technical guidance for the laboratory exercises.

- [GNU Coreutils manual](https://www.gnu.org/software/coreutils/manual/coreutils.html) and [GNU grep manual](https://www.gnu.org/software/grep/manual/grep.html)
- [SAMtools / HTSlib documentation](https://www.htslib.org/doc/), [SAM/BAM and VCF specifications](https://samtools.github.io/hts-specs/), [BCFtools manual](https://samtools.github.io/bcftools/bcftools.html)
- [BEDTools manual](https://bedtools.readthedocs.io/en/latest/), including [intersect](https://bedtools.readthedocs.io/en/stable/content/tools/intersect.html), [coverage](https://bedtools.readthedocs.io/en/stable/content/tools/coverage.html), [getfasta](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html)
- [Bowtie](https://bowtie-bio.sourceforge.net/manual.shtml), [Bowtie 2 manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml), [BWA manual](https://bio-bwa.sourceforge.net/bwa.shtml)
- [HISAT2 manual](https://daehwankimlab.github.io/hisat2/manual/), [StringTie manual](https://www.ccb.jhu.edu/software/stringtie/index.shtml?t=manual), [IGV](https://igv.org/)
- [UCSC Table Browser](https://genome.ucsc.edu/cgi-bin/hgTables), [Ensembl](https://www.ensembl.org/), [NCBI](https://www.ncbi.nlm.nih.gov/)
- [Bioconductor](https://bioconductor.org/) for later statistical genomic analysis.
