# Command-Line Bioinformatics: Reference Guide

Run the commands in the course directory after `python3 generate_demo_data.py`.

| Task | Command |
|---|---|
| Where am I? | `pwd` |
| List files and sizes | `ls -lh` |
| Move up one directory | `cd ..` |
| View a large file | `less demo_data/reference.fa` (q to exit) |
| First two rows | `head -n 2 demo_data/toy.genes` |
| Last row | `tail -n 1 demo_data/toy.genes` |
| Extract gene and chromosome | `cut -f1,3 demo_data/toy.genes` |
| Extract columns 1 through 4 | `cut -f1-4 demo_data/toy.genes` |
| Count lines | `wc -l < demo_data/toy.genes` |
| Unique IDs | `cut -f1 demo_data/toy.genes \| sort -u` |
| Count IDs per gene | `cut -f1,2 demo_data/toy.genes \| sort -u \| cut -f1 \| sort \| uniq -c` |
| Single-variant genes | append `\| awk '$1==1'` to the previous pipeline |
| Multi-variant genes | append `\| awk '$1>1'` to the same counts |
| Transcript IDs ending in .2 | `cut -f2 demo_data/toy.genes \| grep '\.2$'` |
| Select the minus strand | `awk -F '\t' '$4=="-"' demo_data/toy.genes` |
| Count FASTA entries | `grep -c '^>' demo_data/reference.fa` |
| Count FASTQ records (4 lines only) | `awk 'END{print NR/4}' demo_data/dna.fq` |
| Show common sorted unique IDs | `comm -12 A.ids B.ids` |
| Show A only | `comm -23 A.ids B.ids` |
| Show B only | `comm -13 A.ids B.ids` |
| Show all changes | `diff -u A.ids B.ids` |
| Sort safely to same file | `sort -u A.ids -o A.ids` |
| Save stdout | `command > output.txt` (overwrites) |
| Append stdout | `command >> output.txt` |
| Log errors | `command 2> errors.log` |
| Inspect compressed data | `gzip -dc file.gz` |
| Create compressed archive | `tar -czf files.tar.gz file1 file2` |
| Inspect archive | `tar -tzf files.tar.gz` |

## File formats and coordinate systems

| Format | What it contains | Coordinate convention |
|---|---|---|
| FASTA | Sequence and header | no coordinate fields |
| FASTQ | Reads and base qualities | no coordinate fields |
| GTF / GFF3 | Feature coordinates and annotation | 1-based inclusive |
| BED | Intervals / blocks | 0-based half-open |
| SAM / BAM | Alignment records | SAM POS 1-based |
| VCF / BCF | Variant records and genotypes | VCF POS 1-based |
| Pileup | Evidence at reference sites | 1-based |

**Common mistakes:** sorting a file into itself with `>` destroys it; `uniq` only removes adjacent duplicates; a `grep` dot must be escaped for a literal dot; quote paths containing spaces; remember that grep counts lines, not distinct genes. A BED end is exclusive. An exon is not necessarily protein-coding. A BAM record is not necessarily a unique read.

## Tool selection

| Goal | Tool |
|---|---|
| Map DNA reads | Bowtie 2 / BWA |
| View, sort, index alignments | SAMtools |
| Compare genomic intervals | BEDTools |
| Inspect per-base evidence | SAMtools mpileup |
| Call DNA variants | BCFtools mpileup + call |
| Map spliced RNA reads | HISAT2 (historical course: TopHat) |
| Assemble RNA transcripts | StringTie (historical course: Cufflinks) |
| Statistical differential expression | appropriate count-based methods, e.g. DESeq2/edgeR (historical course: Cuffdiff) |
| Visually inspect evidence | IGV |

[Return to the complete study guide](README.md).
