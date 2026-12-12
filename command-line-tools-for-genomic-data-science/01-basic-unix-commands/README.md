# Basic Unix Commands

[Course overview](../README.md) · [Command reference](../CHEAT_SHEET.md) · [Worked laboratory exercises](../WORKED_PRACTICE.md)

**Laboratory setup:** Run commands from the course root after generating synthetic inputs with `python3 generate_demo_data.py`.

**Learning objectives:** Become comfortable navigating the terminal, understanding files, selecting columns, sorting and counting unique records, and comparing sets of genes.

### Lesson 1.01: The terminal, the shell and commands

The terminal is a window for communicating with the operating system. Bash is the program that interprets the command you type. A command usually has a name, optional switches and arguments: `head -n 2 file.tsv` means run `head`, request two lines, and read `file.tsv`. Do not type the displayed shell prompt (`user@machine:~$`). Press Enter to execute. Command execution follows the supplied syntax; inspect arguments and paths before execution.

`echo` prints text; `pwd` gives your current directory; `date` displays the system clock; `man cut` opens the manual (press `q` to exit). `command -v cut` tells you where a command is installed. A shell error such as `command not found` means the executable was not found; `No such file or directory` usually means you are in the wrong directory or supplied a wrong path. Check `pwd` and `ls` first. In Bash, spaces divide arguments unless protected by quotation marks.

**Laboratory script:** [01_shell.sh](01_shell.sh)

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

**Laboratory script:** [02_paths.sh](02_paths.sh)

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

**Laboratory script:** [03_wildcards.sh](03_wildcards.sh)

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

**Laboratory script:** [04_file_operations.sh](04_file_operations.sh)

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

**Laboratory script:** [05_inspect.sh](05_inspect.sh)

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

**Laboratory script:** [06_count.sh](06_count.sh)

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

**Laboratory script:** [07_redirection.sh](07_redirection.sh)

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

**Laboratory script:** [08_query.sh](08_query.sh)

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

**Laboratory script:** [09_compare.sh](09_compare.sh)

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

**Laboratory script:** [10_archive.sh](10_archive.sh)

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

**Laboratory script:** [11_gene_variants.sh](11_gene_variants.sh)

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

**Laboratory script:** [12_condition_sets.sh](12_condition_sets.sh)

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


[Return to the complete study guide](../README.md).
