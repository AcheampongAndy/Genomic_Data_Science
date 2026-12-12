# Algorithms for DNA Sequencing

**Academic tutorials and reproducible computational laboratories**

DNA sequence representation · string matching · indexing · dynamic programming · genome assembly

| Course background | Details |
|---|---|
| Institution | Johns Hopkins University |
| Platform | Coursera |
| Specialization | Genomic Data Science |
| Instructors | Ben Langmead and Jacob Pritt |
| Course | [Algorithms for DNA Sequencing](https://www.coursera.org/learn/dna-sequencing) |
| Completion | December 8, 2026 |
| Certificate | [Verify certificate](https://www.coursera.org/account/accomplishments/verify/9MKQTKFBR93N) |

## Overview

This educational resource introduces algorithmic and mathematical methods for analysing DNA sequencing data. It is designed for students in bioinformatics, computational biology, genomics and related quantitative disciplines who have elementary familiarity with Python. The tutorials progress from sequence representation and exact matching to indexed approximate searches, dynamic programming and graph-based genome assembly.

Each computational laboratory integrates an objective, conceptual foundations, a worked methodological explanation, an executable Python implementation, reproducible output, interpretation and an independent exercise. The examples use small synthetic sequences so that algorithmic behaviour can be examined manually before extending the computation to larger datasets. The principal aim is to establish both implementation skills and an understanding of correctness, complexity and biological assumptions.

## Learning outcomes

Upon completing the tutorials, readers should be able to:

- Represent, parse and summarise DNA sequence records and per-base quality information.
- Implement exact string matching and compare preprocessing strategies using operation counts.
- Construct reference indexes and verify approximate matches under a substitution budget.
- Derive and implement dynamic-programming recurrences for edit distance and sequence alignment.
- Calculate coverage and construct directional read-overlap graphs.
- Explain and implement introductory superstring and de Bruijn graph reconstruction algorithms.
- Evaluate limitations related to sequencing errors, repeats, ambiguity, computational complexity and identifiability.

## Computational laboratory setup

Python 3.9 or newer is recommended. All implementations use only the Python standard library. The examples require no network access, third-party packages or downloaded genomic data. From the course directory, execute:

```bash
python3 --version
python3 generate_demo_data.py
python3 01-dna-sequencing-strings-and-matching/01_string_basics.py
python3 tests/test_algorithms.py
```

The [data generator](generate_demo_data.py) creates two small synthetic files in `data/`: a multi-record FASTA reference and a four-record FASTQ sample. The generator will not overwrite different existing data. Generated data are excluded from version control. The numbered modules use `importlib.import_module()` when reusing a filename that begins with a digit. The numbered scripts can be executed independently from the course directory after generating the required fixtures.

### Notation and conventions

| Symbol | Meaning |
|---|---|
| $P$, $T$ | Query pattern and reference text |
| $m$, $n$ | Pattern and reference lengths, respectively |
| $k$ | k-mer length, or seed weight where specified |
| $e$ | Permitted substitution count or error probability, as defined locally |
| $D_{ij}$ | Edit or alignment cost for prefixes of lengths i and j |
| $H_{ij}$ | Local alignment score for prefixes ending at i and j |
| $o(A,B)$ | Maximum directional suffix–prefix overlap |

Python offsets are zero-based and intervals are half-open unless stated otherwise. For an interval `[a,b)`, the equivalent one-based inclusive coordinates are `a+1` through `b` for a nonempty interval. The scripts compare nucleotide symbols literally: `N` is not a wildcard. Distinct FASTA records are never joined for matching. All algorithmic results concern synthetic educational examples, not experimental findings.

## Curriculum

| Section | Topic | Laboratories |
|---|---|---:|
| 1 | [DNA sequencing, strings and matching](01-dna-sequencing-strings-and-matching/README.md) | 9 |
| 2 | [Preprocessing, indexing and approximate matching](02-preprocessing-indexing-and-approximate-matching/README.md) | 9 |
| 3 | [Edit distance, alignment and overlaps](03-edit-distance-alignment-and-overlaps/README.md) | 8 |
| 4 | [Algorithms for genome assembly](04-genome-assembly/README.md) | 6 |
| | **Total** | **32** |

The complete laboratory notes follow. Each section is also available as a separate guide in the corresponding directory.

## 1. DNA sequencing, strings and matching

[Section guide](01-dna-sequencing-strings-and-matching/README.md)

DNA sequencing produces observations of molecular sequences rather than a perfect copy of an entire genome. Sanger sequencing uses chain termination; short-read sequencing by synthesis uses repeated cycles of base incorporation and detection on many DNA templates. DNA copying and the physical limits of sequencing motivate computational reconstruction from fragments. Reference-based alignment asks where a read originated in a known genome, whereas de novo assembly attempts to reconstruct sequence from the reads themselves. Both require an understanding of sequence orientation, errors, repeats and data representation.

A **reference** is a collection of known sequences; a **read** is a sequence observation from a sequencing experiment. FASTA represents reference sequences and FASTQ additionally encodes per-base quality. Exact matching offers a transparent starting point but fails at true positions containing sequencing errors or biological differences. The following laboratories connect string operations and file parsing to controlled simulations and exact read placement.

**Section learning outcomes**

- Represent DNA strings and interpret zero-based half-open coordinates.
- Decode quality values and compute per-position summaries.
- Implement exact matching and assess its sensitivity in simulated reads.
- Distinguish unique placements, ambiguous placements and unmatched reads.

### Laboratory 1.1: DNA strings and coordinate conventions

**Objective.** Use `TACGGTACA` to retrieve individual bases, a prefix, a suffix and a substring. Join two fragments and check for a motif.

**Conceptual foundations**

A nucleotide sequence can be represented as an ordered string over the alphabet $\Sigma=\{A,C,G,T\}$. Unlike a set, a string preserves the order and multiplicity of its elements. This distinction is fundamental because a motif is defined by both its composition and arrangement. Python uses zero-based indexing and half-open intervals: `S[a:b]` contains positions $a$ through $b-1$ and has length $b-a$ when both bounds are valid.

**Worked methodology**

For `TACGGTACA`, write the indices 0 through 8 above the bases. The interval `[2:6]` includes indices 2, 3, 4 and 5, yielding `CGGT`. Negative indices count backwards from the end; `S[-3:]` gives `ACA`. Concatenating `S[:3]` and `S[3:]` reconstructs the original string because the two intervals partition it without overlap.

**Implementation:** [01_string_basics.py](01-dna-sequencing-strings-and-matching/01_string_basics.py)

```python
#!/usr/bin/env python3
"""Work with DNA as a string. Independent practice example."""

seq = "TACGGTACA"
print("Length:", len(seq))
print("First and last:", seq[0], seq[-1])
print("Prefix:", seq[:3])
print("Suffix:", seq[-3:])
print("Substring:", seq[2:6])
print("Join:", seq[:3] + seq[3:])
print("Contains GGT:", "GGT" in seq)
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/01_string_basics.py
```

**Example output**

```text
Length: 9
First and last: T A
Prefix: TAC
Suffix: ACA
Substring: CGGT
Join: TACGGTACA
Contains GGT: True
```

**Interpretation and limitations**

The output confirms a sequence length of nine and demonstrates a motif membership test. Membership reports existence, not the number or coordinates of occurrences.

**Independent exercise**

Extract positions 3–7 using one-based inclusive biological coordinates. Convert the interval to a Python slice and verify the resulting length.

### Laboratory 1.2: Prefix matching and strand orientation

**Objective.** Find the common prefix of `CGTAC` and `CGTAG`. Reverse-complement `TACGN`.

**Conceptual foundations**

Two sequences have a common prefix if they agree at their initial positions. Its maximum length is the first index where a mismatch occurs, or the length of the shorter sequence if neither has a mismatch. DNA strands are antiparallel; to represent the opposite strand in the conventional 5′ to 3′ direction, apply the complement map $A\leftrightarrow T$ and $C\leftrightarrow G$ and reverse the order. `N` is retained as an unknown base in this implementation.

**Worked methodology**

Compare `CGTAC` and `CGTAG` from the left: C, G, T and A agree, while C and G differ at index 4. For `TACGN`, the complement is `ATGCN`; reversing it yields `NCGTA`. The code compares paired characters using `zip`, then stops at the first mismatch. The reverse-complement function visits bases in reverse order and looks up each complement in a dictionary.

**Implementation:** [02_dna_string_functions.py](01-dna-sequencing-strings-and-matching/02_dna_string_functions.py)

```python
#!/usr/bin/env python3
"""Compare prefixes and reverse-complement DNA. Independent practice example."""

def common_prefix(first, second):
    result = ""
    for a, b in zip(first, second):
        if a != b:
            break
        result += a
    return result


def reverse_complement(dna):
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(pairs[base] for base in reversed(dna.upper()))


if __name__ == "__main__":
    print("Common prefix:", common_prefix("CGTAC", "CGTAG"))
    print("Reverse complement:", reverse_complement("TACGN"))
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/02_dna_string_functions.py
```

**Example output**

```text
Common prefix: CGTA
Reverse complement: NCGTA
```

**Interpretation and limitations**

The common prefix is `CGTA`. The reverse complement is not merely the reversed string. Applying the reverse complement twice restores the uppercase original for the supported alphabet.

**Independent exercise**

Calculate the reverse complement of `AGTCCN` manually and check the double-reversal property. Explain how the function would need to change for other IUPAC ambiguity symbols.

### Laboratory 1.3: Parsing reference sequences in FASTA format

**Objective.** Read the locally generated synthetic reference file and report each identifier, sequence length and nucleotide counts.

**Conceptual foundations**

A FASTA record begins with a header line marked by `>` and is followed by one or more sequence lines. Reference genomes may have many records representing chromosomes or contigs. Their boundaries are biologically meaningful: concatenating distinct records without a separator can create artificial matches. The parser uses the first whitespace-delimited token after `>` as the record identifier and stores a list of sequence fragments for each identifier.

**Worked methodology**

Generate the synthetic fixtures before running the script. In `data/reference.fasta`, the first record has two sequence lines of lengths 12 and 13. The parser strips whitespace, recognises headers, appends uppercase fragments and finally joins each list of fragments. `Counter` records the nucleotide frequencies. The sum of the four displayed counts is $5+5+7+8=25$ for the first record.

**Implementation:** [03_parse_fasta.py](01-dna-sequencing-strings-and-matching/03_parse_fasta.py)

```python
#!/usr/bin/env python3
"""Read a reference FASTA file. Independent practice example."""

from collections import Counter
from pathlib import Path
import sys


def read_fasta(filename):
    records = {}
    name = None
    with open(filename) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in records:
                    raise ValueError("Missing or duplicate FASTA identifier")
                name = fields[0]
                records[name] = []
            else:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                records[name].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reference.fasta"
    records = read_fasta(sys.argv[1] if len(sys.argv) > 1 else default)
    for name, dna in records.items():
        print(name, len(dna), dict(sorted(Counter(dna).items())))
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/03_parse_fasta.py
```

**Example output**

```text
toy_ref_A 25 {'A': 5, 'C': 5, 'G': 7, 'T': 8}
toy_ref_B 12 {'A': 3, 'C': 3, 'G': 3, 'T': 3}
```

**Interpretation and limitations**

The two records have lengths 25 and 12. They must be searched separately. The parser rejects duplicate identifiers and sequence data preceding a header, but does not validate the complete biological alphabet or support compressed input.

**Independent exercise**

Create an additional synthetic record with a wrapped sequence and an `N`. Check the identifier, total length and frequency of each symbol. Explain why total length need not equal the sum of A, C, G and T counts alone.

### Laboratory 1.4: Phred quality scores and error probabilities

**Objective.** Convert quality characters `I5!` using Phred+33 and calculate their estimated error probabilities.

**Conceptual foundations**

A base call is an inferred nucleotide, and its quality score expresses the estimated probability $p$ that the call is incorrect. The Phred scale is logarithmic:

$$Q=-10\log_{10}(p),\qquad p=10^{-Q/10}.$$

Under Phred+33 encoding, the integer score is `ord(character) - 33`. This encoding must be known before decoding historical FASTQ files.

**Worked methodology**

The ASCII code of `I` is 73, giving $Q=73-33=40$ and $p=10^{-4}=0.0001$ (0.01%). Character `5` has code 53, yielding $Q=20$ and $p=0.01$ (1%). Character `!` yields $Q=0$ and $p=1$. A ten-unit increase divides the estimated error probability by ten.

**Implementation:** [04_phred_quality.py](01-dna-sequencing-strings-and-matching/04_phred_quality.py)

```python
#!/usr/bin/env python3
"""Interpret base quality scores. Independent practice example."""

def phred33(character):
    if len(character) != 1 or not 33 <= ord(character) <= 126:
        raise ValueError("Invalid Phred+33 character")
    return ord(character) - 33


def error_probability(q):
    return 10 ** (-q / 10)


if __name__ == "__main__":
    for character in "I5!":
        q = phred33(character)
        print(f"{character}: Q={q}, error probability={error_probability(q):.4g}")
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/04_phred_quality.py
```

**Example output**

```text
I: Q=40, error probability=0.0001
5: Q=20, error probability=0.01
!: Q=0, error probability=1
```

**Interpretation and limitations**

The displayed values are estimated error probabilities, not observed error counts. A quality score is different from mapping quality, which describes uncertainty in a read's placement.

**Independent exercise**

Calculate the error probabilities for Q=10, 30 and 50. For a read of 100 bases all at Q30, calculate the expected number of incorrect calls using linearity of expectation.

### Laboratory 1.5: Reading sequencing records from FASTQ

**Objective.** Read the locally generated synthetic FASTQ file and display read names, sequences and decoded quality values.

**Conceptual foundations**

FASTQ stores a sequence and a corresponding quality character for every nucleotide. In the conventional unwrapped representation, each record consists of four lines: an `@` header, a sequence, a `+` separator and an encoded quality string. The sequence and quality lengths must agree. A quality line can itself contain characters such as `@`, so counting lines beginning with `@` is not a reliable general-purpose record parser.

**Worked methodology**

The implementation reads exactly four lines at a time and detects incomplete records. It checks the header and separator, removes line terminators, converts sequence letters to uppercase and decodes each quality character with the previous laboratory's function. The first synthetic read has sequence `TACGTG` and quality string `IIIIII`; all six scores are 40.

**Implementation:** [05_read_fastq.py](01-dna-sequencing-strings-and-matching/05_read_fastq.py)

```python
#!/usr/bin/env python3
"""Parse sequencing reads. Independent practice example."""

from pathlib import Path
import sys
from importlib import import_module
phred33 = import_module("04_phred_quality").phred33


def read_fastq(filename):
    records = []
    with open(filename) as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError("Incomplete FASTQ record")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("Invalid FASTQ record")
            seq = seq.rstrip("\r\n").upper()
            qual = qual.rstrip("\r\n")
            if not seq or len(seq) != len(qual):
                raise ValueError("Sequence and quality lengths differ or are empty")
            records.append((header[1:].strip(), seq, [phred33(c) for c in qual]))
    return records


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reads.fastq"
    for record in read_fastq(sys.argv[1] if len(sys.argv) > 1 else default):
        print(*record)
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/05_read_fastq.py
```

**Example output**

```text
read_01 TACGTG [40, 40, 40, 40, 40, 40]
read_02 GCTAGC [40, 40, 40, 20, 20, 20]
read_03 TACGA [40, 40, 20, 0, 0]
read_04 TTTTTT [20, 20, 20, 20, 20, 20]
```

**Interpretation and limitations**

The results contain four records, including one shorter read. The third read has two bases at Q0. The toy parser assumes uncompressed, four-line FASTQ and does not implement all possible FASTQ conventions.

**Independent exercise**

Construct a synthetic record of length four with qualities `I5I!`. Predict the decoded quality array. Then remove one quality character and verify that the parser rejects it.

### Laboratory 1.6: Position-specific read quality and nucleotide composition

**Objective.** Compute a histogram of quality scores, mean quality and GC fraction at every read position.

**Conceptual foundations**

Quality-control summaries can identify systematic patterns across sequencing cycles. Let $n_i$ be the number of reads covering read position $i$, $q_{ri}$ the quality for read $r$ at that position, and $g_i$ the number of G or C calls. The summaries are

$$\overline Q_i=\frac{\sum_r q_{ri}}{n_i},\qquad f_{GC,i}=\frac{g_i}{n_i}.$$

These positions are relative to read starts, not reference genome coordinates. Different read lengths require position-specific denominators.

**Worked methodology**

The script counts all observed quality scores in a histogram. At index 0 the four calls are T, G, T and T, so the GC fraction is $1/4=0.25$. Scores 40, 40, 40 and 20 give a mean of 35. At index 5 only three reads contribute; the denominator becomes three rather than four. The histogram totals 23 base calls across the four records.

**Implementation:** [06_read_quality_by_position.py](01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py)

```python
#!/usr/bin/env python3
"""Summarize sequencing reads by position. Independent practice example."""

from collections import Counter
from pathlib import Path
from importlib import import_module
import sys
read_fastq = import_module("05_read_fastq").read_fastq


def position_summary(records):
    depth, gc, quality = Counter(), Counter(), Counter()
    histogram = Counter()
    for name, seq, scores in records:
        for i, (base, q) in enumerate(zip(seq, scores)):
            depth[i] += 1
            gc[i] += base in "GC"
            quality[i] += q
            histogram[q] += 1
    return histogram, [(i, depth[i], gc[i] / depth[i], quality[i] / depth[i])
                       for i in sorted(depth)]


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reads.fastq"
    hist, rows = position_summary(read_fastq(sys.argv[1] if len(sys.argv) > 1 else default))
    print("Quality histogram:", dict(sorted(hist.items())))
    print("Index depth GC_fraction mean_Q")
    for i, depth, gc, mean in rows:
        print(f"{i:5d} {depth:5d} {gc:11.3f} {mean:6.2f}")
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py
```

**Example output**

```text
Quality histogram: {0: 2, 20: 10, 40: 11}
Index depth GC_fraction mean_Q
    0     4       0.250  35.00
    1     4       0.250  35.00
    2     4       0.500  30.00
    3     4       0.500  20.00
    4     4       0.250  20.00
    5     3       0.667  26.67
```

**Interpretation and limitations**

A drop in mean Q at later positions may motivate further quality assessment. Mean Q is not the same as the Phred score of mean error probability; transform individual scores to probabilities first if that quantity is required. The GC denominator here includes all observed calls, including any ambiguous bases.

**Independent exercise**

Calculate the fraction of observed calls with Q at least 20. Then extend the summary to report mean estimated error probability at each position.

### Laboratory 1.7: Naive exact string matching

**Objective.** Find every occurrence of `TGT` in `TGTGTACGTGT`, including overlapping occurrences. Count the alignments and character comparisons.

**Conceptual foundations**

For a pattern $P$ of length $m$ and reference text $T$ of length $n$, an exact occurrence at offset $s$ satisfies $P_j=T_{s+j}$ for every $0\le j<m$. The naive algorithm considers each of the $n-m+1$ legal offsets when $m\le n$. Its worst-case comparison count is $m(n-m+1)$, with auxiliary space proportional to the number of reported hits (excluding inputs).

**Worked methodology**

For `TGT` in `TGTGTACGTGT`, align the pattern at offsets 0 through 8. At offset 0 all three comparisons succeed. At offset 1 the first comparison fails (T versus G), so the algorithm moves immediately to the next offset. At offset 2 another full match occurs. The inner `for` loop's `else` executes only when no `break` occurs, recording a complete match including overlaps.

**Implementation:** [07_naive_exact_matching.py](01-dna-sequencing-strings-and-matching/07_naive_exact_matching.py)

```python
#!/usr/bin/env python3
"""Find exact pattern matches. Independent practice example."""

def naive_match(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    hits = []
    alignments = comparisons = 0
    for offset in range(len(text) - len(pattern) + 1):
        alignments += 1
        for j, base in enumerate(pattern):
            comparisons += 1
            if base != text[offset + j]:
                break
        else:
            hits.append(offset)
    return hits, alignments, comparisons


if __name__ == "__main__":
    hits, alignments, comparisons = naive_match("TGT", "TGTGTACGTGT")
    print("Matches:", hits)
    print("Alignments:", alignments, "Comparisons:", comparisons)
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/07_naive_exact_matching.py
```

**Example output**

```text
Matches: [0, 2, 8]
Alignments: 9 Comparisons: 16
```

**Interpretation and limitations**

Three occurrences are found at offsets 0, 2 and 8, using 9 alignments and 16 character comparisons. The counters measure distinct quantities: a tested alignment can require between one and three comparisons.

**Independent exercise**

Find all occurrences of `AAA` in `AAAAA` and predict both counters before running the program. Explain why shifting by the entire pattern length after a match would lose information.

### Laboratory 1.8: Simulation of sequencing errors and exact-match sensitivity

**Objective.** Generate short reads from a toy genome with a fixed random seed, add possible substitutions, then compare exact matching success.

**Conceptual foundations**

Simulation provides known ground truth, allowing a search algorithm to be evaluated against actual read origins. The model samples read start positions uniformly, then independently substitutes each base with probability $e$. For a read of length $L$, the probability of no substitutions is $(1-e)^L$. Real sequencers may exhibit position- and sequence-dependent errors, so this is an intentionally simplified model.

**Worked methodology**

The script uses a local pseudo-random generator with seed 17 to select starts and base substitutions. Each mutated base is drawn from the other three canonical bases. The read's original offset is retained. For length seven and $e=0.15$, the probability of an unchanged read is $0.85^7\approx0.321$. The evaluation checks whether the true origin occurs among the exact matches, not merely whether some match exists.

**Implementation:** [08_simulated_reads.py](01-dna-sequencing-strings-and-matching/08_simulated_reads.py)

```python
#!/usr/bin/env python3
"""Simulate reads and align them exactly. Independent practice example."""

import random
from importlib import import_module
naive_match = import_module("07_naive_exact_matching").naive_match


def simulate(genome, length, count, error_rate=0.0, seed=17):
    if not 0 < length <= len(genome) or not 0 <= error_rate <= 1 or count < 0:
        raise ValueError("Invalid simulation settings")
    rng = random.Random(seed)
    reads = []
    for _ in range(count):
        start = rng.randrange(len(genome) - length + 1)
        read = list(genome[start:start + length])
        for i, base in enumerate(read):
            if rng.random() < error_rate:
                read[i] = rng.choice([b for b in "ACGT" if b != base])
        reads.append((start, "".join(read)))
    return reads


if __name__ == "__main__":
    genome = "TACGTGCTAGCTTACGATGGCATGT"
    for rate in (0.0, 0.15):
        reads = simulate(genome, 7, 12, rate)
        found = sum(start in naive_match(read, genome)[0] for start, read in reads)
        print(f"Error rate {rate}: true position recovered for {found}/{len(reads)} reads")
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/08_simulated_reads.py
```

**Example output**

```text
Error rate 0.0: true position recovered for 12/12 reads
Error rate 0.15: true position recovered for 3/12 reads
```

**Interpretation and limitations**

The deterministic example recovers 12 of 12 true positions without error and 3 of 12 with substitutions. The latter is one simulated outcome, not a general performance estimate; repeated motifs can also create alternative placements.

**Independent exercise**

Increase the sample size and repeat for error rates 0, 0.05, 0.10 and 0.20. Compare observed recovery fractions with $(1-e)^L$ and discuss sampling variation.

### Laboratory 1.9: Reference-based exact matching on both strands

**Objective.** Match each toy FASTQ read against the locally generated FASTA reference in both orientations.

**Conceptual foundations**

Sequenced reads can originate from either DNA strand. A forward-strand match compares the read itself with the stored reference, while a reverse-strand match compares its reverse complement. The output records reference identifier, strand and zero-based start in the stored reference. A read may align to several locations or to neither strand.

**Worked methodology**

The script combines the FASTA parser, FASTQ parser, reverse-complement function and naive matcher. Each read is compared independently with each reference record in both orientations. For the second read `GCTAGC`, the reverse complement is also `GCTAGC`, so both strand labels are reported at the same start. The third read matches both reference records, demonstrating ambiguity caused by repeated sequence.

**Implementation:** [09_match_fastq_reads.py](01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py)

```python
#!/usr/bin/env python3
"""Search a reference for FASTQ reads. Independent practice example."""

from pathlib import Path
from importlib import import_module
import sys
read_fasta = import_module("03_parse_fasta").read_fasta
read_fastq = import_module("05_read_fastq").read_fastq
reverse_complement = import_module("02_dna_string_functions").reverse_complement
naive_match = import_module("07_naive_exact_matching").naive_match

if __name__ == "__main__":
    data = Path(__file__).resolve().parents[1] / "data"
    if len(sys.argv) not in (1, 3):
        sys.exit("Usage: python3 09_match_fastq_reads.py [reference.fasta reads.fastq]")
    ref, fq = sys.argv[1:] if len(sys.argv) == 3 else (data / "reference.fasta", data / "reads.fastq")
    genome = read_fasta(ref)
    for name, read, qualities in read_fastq(fq):
        hits = []
        for ref_id, seq in genome.items():
            for strand, pattern in [("+", read), ("-", reverse_complement(read))]:
                for start in naive_match(pattern, seq)[0]:
                    hits.append((ref_id, strand, start))
        print(name, hits if hits else "no exact match")
```

**Execution** (from the course directory)

```bash
python3 01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py
```

**Example output**

```text
read_01 [('toy_ref_A', '+', 0)]
read_02 [('toy_ref_A', '+', 5), ('toy_ref_A', '-', 5)]
read_03 [('toy_ref_A', '+', 12), ('toy_ref_B', '+', 7)]
read_04 no exact match
```

**Interpretation and limitations**

The first read has one reported placement, while the fourth has no exact match. The absence of an exact match is not evidence that the read has no biological origin: substitutions, indels or missing reference sequence may explain it. The code ignores base qualities during matching and does not calculate mapping confidence.

**Independent exercise**

Add a synthetic reverse-strand-only read derived from a nonpalindromic reference interval. Predict its strand and offset, then run the script on the modified fixtures.

## 2. Preprocessing, indexing and approximate matching

[Section guide](02-preprocessing-indexing-and-approximate-matching/README.md)

Repeatedly scanning a long reference is inefficient when millions of reads must be aligned. Preprocessing reorganises information before searching. Boyer–Moore preprocesses the pattern to derive safe shifts; reference indexes preprocess the text to retrieve candidate positions efficiently. These strategies involve different trade-offs in memory, construction cost and query time. Sorted indexes, hash tables and spaced seeds provide accessible examples of this idea. Research-scale genome indexes may also use compressed representations, such as the Burrows–Wheeler transform and FM-index; their implementation lies outside these introductory laboratories.

Repetitive elements produce many plausible seed hits. Candidate generation must therefore be separated from full verification. For substitution-only matching, Hamming distance provides a natural cost, and the pigeonhole principle guarantees that at least one disjoint block survives within a fixed mismatch budget. The next section extends this model to insertions and deletions.

**Section learning outcomes**

- Derive safe bad-character and good-suffix shifts.
- Compare search work with consistent counters.
- Build and query contiguous and spaced-seed indexes.
- Prove and implement the substitution-only pigeonhole guarantee.

### Laboratory 2.1: Boyer–Moore bad-character rule

**Objective.** Search for `GATC` in `TGGATCGATCT` by comparing from the right.

**Conceptual foundations**

The bad-character rule skips alignments that cannot match. Compare the pattern from right to left. At mismatch index $j$, let $c=T_{s+j}$ be the conflicting text character and $L(c)$ its rightmost position in the pattern, or $-1$ if absent. A conservative safe shift is

$$\Delta_{BC}=\max(1,j-L(c)).$$

This implementation uses a single rightmost-occurrence table rather than an extended table indexed by mismatch position.

**Worked methodology**

With pattern `GATC` and text `TGGATCGATCT`, the first alignment compares pattern C against text A at index 3. A occurs at pattern index 1, so the algorithm shifts by $3-1=2$, reaching the occurrence at offset 2. After a full match it shifts by one, retaining overlapping matches. The table is constructed once using a dictionary comprehension.

**Implementation:** [01_bad_character_rule.py](02-preprocessing-indexing-and-approximate-matching/01_bad_character_rule.py)

```python
#!/usr/bin/env python3
"""Implement the bad-character rule. Independent practice example."""

def bad_character_search(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    last = {base: i for i, base in enumerate(pattern)}
    hits = []
    offset = comparisons = alignments = 0
    while offset <= len(text) - len(pattern):
        alignments += 1
        for j in range(len(pattern) - 1, -1, -1):
            comparisons += 1
            base = text[offset + j]
            if pattern[j] != base:
                offset += max(1, j - last.get(base, -1))
                break
        else:
            hits.append(offset)
            offset += 1
    return hits, alignments, comparisons


if __name__ == "__main__":
    print("Matches, alignments, comparisons:", bad_character_search("GATC", "TGGATCGATCT"))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/01_bad_character_rule.py
```

**Example output**

```text
Matches, alignments, comparisons: ([2, 6], 5, 11)
```

**Interpretation and limitations**

The search finds offsets 2 and 6 after five tested alignments and eleven character comparisons. A shift is justified by the mismatch, rather than arbitrarily skipping positions. The algorithm is still exact and does not allow substitutions.

**Independent exercise**

Trace the alignments for `ACG` in `TTTACGACG`. List the mismatch character and safe shift at each failed alignment, then compare the reported offsets with naive matching.

### Laboratory 2.2: Boyer–Moore good-suffix preprocessing

**Objective.** Implement a small Boyer–Moore search and compare its output with the naive method for a repeated motif.

**Conceptual foundations**

The good-suffix rule uses information from a suffix already matched before a mismatch. When shifting the pattern, overlapping characters of that suffix must remain consistent; a suffix occurrence preceded by the same mismatching pattern character cannot resolve that mismatch. A full match permits shifting to the next compatible border (a prefix that is also a suffix), preserving overlapping occurrences. Combine the two independent lower bounds using $\Delta=\max(\Delta_{BC},\Delta_{GS})$.

**Worked methodology**

For `ACGAC`, the border `AC` has length two. A complete match can therefore shift by $5-2=3$ without losing a possible overlapping occurrence. The helper `suffix_shifts` enumerates candidate shifts from one to the pattern length for each mismatch position; index 0 stores the full-match shift and index `j+1` stores the shift after mismatch at j. The nested loops test compatibility explicitly rather than using an optimized preprocessing table.

**Implementation:** [02_boyer_moore.py](02-preprocessing-indexing-and-approximate-matching/02_boyer_moore.py)

```python
#!/usr/bin/env python3
"""Combine bad-character and good-suffix shifts. Independent practice example."""

def suffix_shifts(pattern):
    m = len(pattern)
    shifts = []
    # j is the index at which the comparison failed; -1 means full match.
    for j in range(-1, m):
        for shift in range(1, m + 1):
            consistent = True
            for old in range(max(j + 1, shift), m):
                if pattern[old] != pattern[old - shift]:
                    consistent = False
                    break
            if j >= shift and pattern[j - shift] == pattern[j]:
                consistent = False
            if consistent:
                shifts.append(shift)
                break
    return shifts


def boyer_moore(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    last = {base: i for i, base in enumerate(pattern)}
    good = suffix_shifts(pattern)
    hits = []
    offset = comparisons = alignments = 0
    while offset <= len(text) - len(pattern):
        alignments += 1
        for j in range(len(pattern) - 1, -1, -1):
            comparisons += 1
            base = text[offset + j]
            if pattern[j] != base:
                bad = max(1, j - last.get(base, -1))
                offset += max(bad, good[j + 1])
                break
        else:
            hits.append(offset)
            offset += good[0]
    return hits, alignments, comparisons


if __name__ == "__main__":
    print("Matches, alignments, comparisons:", boyer_moore("ACGAC", "TTACGACGACGGACGAC"))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/02_boyer_moore.py
```

**Example output**

```text
Matches, alignments, comparisons: ([2, 5, 12], 6, 21)
```

**Interpretation and limitations**

The three hits at 2, 5 and 12 include an overlap between the first two. The implementation uses six alignments and 21 comparisons. The preprocessing routine has a worst-case cubic bound in pattern length; these comparison counts exclude that work. It illustrates correctness, not the fastest production Boyer–Moore variant.

**Independent exercise**

Compute the suffix-shift table for `ACAC` and trace a search in `ACACACAC`. Explain why the full-match shift must allow overlapping occurrences.

### Laboratory 2.3: Comparative analysis of search operations

**Objective.** Compare naive, bad-character and two-rule Boyer–Moore searches on the same synthetic text.

**Conceptual foundations**

An algorithm comparison should use the same input, output definition and operation-counting convention. Alignment count measures how many offsets are tested; comparison count measures character checks within them. Both are implementation-level metrics, not elapsed time. Preprocessing cost, interpreter overhead and memory use also affect performance.

**Worked methodology**

The text is assembled from 35 T bases, `ACGACGAC`, 20 G bases and `ACGAC`. All methods search for `ACGAC`. Its length is five and the text length is 68, so naive search tests $68-5+1=64$ offsets. The assertion compares the complete ordered hit lists, ensuring a method does not appear faster merely because it missed matches.

**Implementation:** [03_compare_search_algorithms.py](02-preprocessing-indexing-and-approximate-matching/03_compare_search_algorithms.py)

```python
#!/usr/bin/env python3
"""Measure matching work. Independent practice example."""

from pathlib import Path
import sys
from importlib import import_module
sys.path.append(str(Path(__file__).resolve().parents[1] / "01-dna-sequencing-strings-and-matching"))
naive = import_module("07_naive_exact_matching").naive_match
bad = import_module("01_bad_character_rule").bad_character_search
bm = import_module("02_boyer_moore").boyer_moore

if __name__ == "__main__":
    text = "T" * 35 + "ACGACGAC" + "G" * 20 + "ACGAC"
    pattern = "ACGAC"
    expected = naive(pattern, text)[0]
    for name, search in [("Naive", naive), ("Bad character", bad), ("Boyer-Moore", bm)]:
        hits, alignments, comparisons = search(pattern, text)
        assert hits == expected
        print(name, hits, "alignments:", alignments, "comparisons:", comparisons)
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/03_compare_search_algorithms.py
```

**Example output**

```text
Naive [35, 38, 63] alignments: 64 comparisons: 79
Bad character [35, 38, 63] alignments: 24 comparisons: 39
Boyer-Moore [35, 38, 63] alignments: 21 comparisons: 36
```

**Interpretation and limitations**

Naive search uses 79 comparisons and the combined Boyer–Moore implementation uses 36. The reduction is $(79-36)/79\times100\approx54.4\%$ for this input. This is a reduction in search comparisons, not a demonstrated 54.4% reduction in runtime. The repetitive input and its pattern determine the benefit.

**Independent exercise**

Compare all three algorithms on a homopolymer and on a reproducibly generated random reference. Record alignment and comparison counts separately, including a note on preprocessing.

### Laboratory 2.4: Contiguous k-mer indexing with hash tables

**Objective.** Index all 3-mers in `GATGATCGAT` and retrieve the positions of `GAT`.

**Conceptual foundations**

A k-mer is a contiguous substring of length $k$. For a reference of length $n$, there are $n-k+1$ possible starting positions if $k\le n$. A hash index maps each distinct k-mer to every occurrence offset. This shifts work from repeated scanning to an up-front preprocessing stage. Python dictionaries offer expected constant-time lookup in the number of stored keys, excluding string hashing and output cost.

**Worked methodology**

Slide a window of size three over `GATGATCGAT`. The successive words are `GAT`, `ATG`, `TGA`, `GAT`, `ATC`, `TCG`, `CGA` and `GAT`. The index creates a list for a word the first time it is encountered, then appends the current position. The key `GAT` therefore maps to `[0, 3, 7]`. The index stores all eight positional entries, not only six distinct keys.

**Implementation:** [04_kmer_hash_index.py](02-preprocessing-indexing-and-approximate-matching/04_kmer_hash_index.py)

```python
#!/usr/bin/env python3
"""Build a dictionary-based k-mer index. Independent practice example."""

def kmer_index(text, k):
    if k < 1:
        raise ValueError("k must be positive")
    index = {}
    for i in range(len(text) - k + 1):
        word = text[i:i + k]
        if word not in index:
            index[word] = []
        index[word].append(i)
    return index


if __name__ == "__main__":
    index = kmer_index("GATGATCGAT", 3)
    print("Index:", dict(sorted(index.items())))
    print("GAT offsets:", index.get("GAT", []))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/04_kmer_hash_index.py
```

**Example output**

```text
Index: {'ATC': [4], 'ATG': [1], 'CGA': [6], 'GAT': [0, 3, 7], 'TCG': [5], 'TGA': [2]}
GAT offsets: [0, 3, 7]
```

**Interpretation and limitations**

Repeated k-mers yield larger candidate lists, which can reduce the efficiency of subsequent searches. Construction copies length-k substrings and therefore requires roughly $O(nk)$ character work in this simple representation; position storage is $O(n)$ plus the distinct key strings.

**Independent exercise**

Build the index for the same text using k=2 and k=4. Compare the number of distinct words and the maximum length of a position list.

### Laboratory 2.5: Ordered k-mer indexes and binary search

**Objective.** Construct sorted (k-mer, position) pairs and retrieve the offsets of a chosen 3-mer using binary search.

**Conceptual foundations**

An ordered index stores `(word, offset)` pairs in lexicographic order. Equal words then occupy a contiguous region of the index. Binary search finds the first pair not smaller than the query key; a sequential scan retrieves all entries sharing that word. For $N$ indexed entries and $h$ hits, lookup uses $O(\log N+h)$ tuple comparisons, with string comparison costs dependent on k.

**Worked methodology**

The same eight 3-mer occurrences from the previous laboratory are sorted. `bisect_left(index, (word, -1))` selects the beginning of the matching group because all legal offsets are nonnegative. The following loop reads each pair while its word equals the query. For `GAT`, the three positions occur consecutively and in ascending numerical order.

**Implementation:** [05_sorted_kmer_index.py](02-preprocessing-indexing-and-approximate-matching/05_sorted_kmer_index.py)

```python
#!/usr/bin/env python3
"""Search an ordered k-mer index. Independent practice example."""

from bisect import bisect_left


def build_index(text, k):
    if k < 1:
        raise ValueError("k must be positive")
    return sorted((text[i:i + k], i) for i in range(len(text) - k + 1))


def lookup(index, word):
    start = bisect_left(index, (word, -1))
    hits = []
    while start < len(index) and index[start][0] == word:
        hits.append(index[start][1])
        start += 1
    return hits


if __name__ == "__main__":
    index = build_index("GATGATCGAT", 3)
    print("Sorted index:", index)
    print("GAT offsets:", lookup(index, "GAT"))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/05_sorted_kmer_index.py
```

**Example output**

```text
Sorted index: [('ATC', 4), ('ATG', 1), ('CGA', 6), ('GAT', 0), ('GAT', 3), ('GAT', 7), ('TCG', 5), ('TGA', 2)]
GAT offsets: [0, 3, 7]
```

**Interpretation and limitations**

The output agrees with the dictionary-based index, despite a different internal representation. Sorting requires preprocessing time, and ordered structures can support lexicographic range operations that a plain hash table does not naturally provide.

**Independent exercise**

Query an absent k-mer and verify that an empty list is returned. Compare the practical strengths of a sorted index and a hash index for repeated exact queries.

### Laboratory 2.6: Seed-and-verify exact matching

**Objective.** Find `GATCG` in `GATGATCGATCG` using its first three bases as a seed.

**Conceptual foundations**

An exact match of a full pattern must include an exact match of any selected seed within that pattern. The reverse implication is false: a short seed can match even when the remaining pattern differs. Candidate generation therefore must be followed by verification. With the prefix seed $P[0:k]$, a seed hit at position $h$ proposes full-pattern start $s=h$.

**Worked methodology**

For `GATCG` and text `GATGATCGATCG`, choose k=3, giving seed `GAT`. Candidate starts are 0, 3 and 7. At offset 0 the reference window is `GATGA`, which fails verification. Offsets 3 and 7 contain `GATCG` and are accepted. Python slicing safely returns a shorter string near the end, which cannot equal the full pattern.

**Implementation:** [06_indexed_exact_matching.py](02-preprocessing-indexing-and-approximate-matching/06_indexed_exact_matching.py)

```python
#!/usr/bin/env python3
"""Verify an indexed seed match. Independent practice example."""

from importlib import import_module
kmer_index = import_module("04_kmer_hash_index").kmer_index


def indexed_match(pattern, text, k):
    if not 1 <= k <= len(pattern):
        raise ValueError("Choose 1 <= k <= pattern length")
    index = kmer_index(text, k)
    candidates = index.get(pattern[:k], [])
    hits = []
    for start in candidates:
        if text[start:start + len(pattern)] == pattern:
            hits.append(start)
    return hits


if __name__ == "__main__":
    print("Exact matches:", indexed_match("GATCG", "GATGATCGATCG", 3))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/06_indexed_exact_matching.py
```

**Example output**

```text
Exact matches: [3, 7]
```

**Interpretation and limitations**

The resulting offsets are 3 and 7. The method is exact and complete under literal character equality. This teaching implementation constructs its index inside each search; a large multi-query workflow would normally build the reference index once and reuse it.

**Independent exercise**

Repeat the search with k=1 and k=5. Count the candidate positions in each case and verify that the final match list is unchanged.

### Laboratory 2.7: Spaced seeds and candidate sensitivity

**Objective.** Create an index that samples positions 0, 2 and 4 from a five-base window. Query the seed from `ACGTA`.

**Conceptual foundations**

A spaced seed selects specified offsets rather than a continuous interval. For offsets $a_1,\ldots,a_k$, its weight is k and its span is $a_k+1$ when indexing begins at zero. The seed key is the concatenation of the selected characters. A mismatch at an unselected position does not destroy the seed, but a mismatch at a selected position does.

**Worked methodology**

With selected positions `[0, 2, 4]`, pattern `ACGTA` yields the key `AGA`. Its weight is three and span five. The index scans every legal five-base window of `ACGTATCGGACGTA`, extracting just those three positions. The seed appears at offsets 0 and 9. Unlike a contiguous prefix, the selected bases are distributed across the window.

**Implementation:** [07_spaced_seed_index.py](02-preprocessing-indexing-and-approximate-matching/07_spaced_seed_index.py)

```python
#!/usr/bin/env python3
"""Explore a spaced seed. Independent practice example."""

def spaced_index(text, positions):
    if not positions or sorted(set(positions)) != list(positions) or positions[0] < 0:
        raise ValueError("Use increasing nonnegative seed positions")
    span = positions[-1] + 1
    index = {}
    for i in range(len(text) - span + 1):
        seed = "".join(text[i + p] for p in positions)
        index.setdefault(seed, []).append(i)
    return index


if __name__ == "__main__":
    positions = [0, 2, 4]
    text = "ACGTATCGGACGTA"
    pattern = "ACGTA"
    seed = "".join(pattern[p] for p in positions)
    print("Seed:", seed)
    print("Candidates:", spaced_index(text, positions).get(seed, []))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/07_spaced_seed_index.py
```

**Example output**

```text
Seed: AGA
Candidates: [0, 9]
```

**Interpretation and limitations**

The reported offsets are candidates, not verified approximate matches. A single spaced seed does not guarantee detection under an arbitrary mismatch budget. The pattern of selected positions, multiple seeds and subsequent verification determine sensitivity.

**Independent exercise**

Change the pattern's character at index 1 and recompute its seed; repeat at index 2. Explain which substitution preserves the seed and which destroys it.

### Laboratory 2.8: Hamming distance and substitution-limited matching

**Objective.** Calculate Hamming distance between `TCGATA` and `TCCACA`, and find windows within one mismatch of `GCTA`.

**Conceptual foundations**

Hamming distance measures the number of unequal positions in equal-length strings:

$$d_H(P,Q)=\sum_{j=0}^{m-1}\mathbf{1}(P_j\ne Q_j).$$

It represents substitutions only; it does not accommodate insertions or deletions. A substitution-limited search accepts reference windows whose distance from the pattern does not exceed a specified threshold.

**Worked methodology**

Compare `TCGATA` and `TCCACA`. Positions 2 and 4 differ, so the distance is two. For pattern `GCTA` in `GCTAGCTTACCTA`, examine each length-four window. `GCTA` at 0 has distance zero, `GCTT` at 4 has distance one, and `CCTA` at 9 has distance one. The remaining windows exceed the chosen limit.

**Implementation:** [08_hamming_distance.py](02-preprocessing-indexing-and-approximate-matching/08_hamming_distance.py)

```python
#!/usr/bin/env python3
"""Count substitutions. Independent practice example."""

def hamming(first, second):
    if len(first) != len(second):
        raise ValueError("Hamming distance requires equal lengths")
    return sum(a != b for a, b in zip(first, second))


def approximate_scan(pattern, text, limit):
    if not pattern or limit < 0:
        raise ValueError("Invalid pattern or mismatch limit")
    hits = []
    for i in range(len(text) - len(pattern) + 1):
        if hamming(pattern, text[i:i + len(pattern)]) <= limit:
            hits.append(i)
    return hits


if __name__ == "__main__":
    print("Distance:", hamming("TCGATA", "TCCACA"))
    print("Approximate hits:", approximate_scan("GCTA", "GCTAGCTTACCTA", 1))
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/08_hamming_distance.py
```

**Example output**

```text
Distance: 2
Approximate hits: [0, 4, 9]
```

**Interpretation and limitations**

Three hits are returned. The scan has $O(nm)$ worst-case character work because each reference window is compared completely. Unequal input lengths are rejected by the distance function.

**Independent exercise**

Find the accepted offsets under mismatch limits 0, 1 and 2. Then compare Hamming distance and edit distance for a string with a single inserted base.

### Laboratory 2.9: Pigeonhole principle for approximate matching

**Objective.** Find matches of `GCTACG` with at most two substitutions in `GCTTCGTTGCTACA`. Compare with a full scan.

**Conceptual foundations**

Partition a pattern into $e+1$ nonempty, disjoint blocks when permitting at most e substitutions. If every block contained at least one substitution, there would be at least $e+1$ mismatches, a contradiction. Therefore at least one block must match exactly. For a block beginning at pattern offset b and a seed hit at text offset h, the proposed alignment start is $s=h-b$.

**Worked methodology**

With `GCTACG` and e=2, the three blocks are `GC`, `TA` and `CG`, beginning at 0, 2 and 4. The algorithm indexes each required block length and retrieves exact seed hits. Subtracting block offsets converts seed coordinates into full-pattern coordinates. It rejects starts outside the reference, deduplicates candidates with a set, then uses Hamming distance to verify each complete window. An exhaustive approximate scan supplies an independent check.

**Implementation:** [09_pigeonhole_matching.py](02-preprocessing-indexing-and-approximate-matching/09_pigeonhole_matching.py)

```python
#!/usr/bin/env python3
"""Find approximate matches using exact seeds. Independent practice example."""

from importlib import import_module
hamming_module = import_module("08_hamming_distance")
kmer_index = import_module("04_kmer_hash_index").kmer_index


def seed_match(pattern, text, limit):
    if not 0 <= limit < len(pattern):
        raise ValueError("Require 0 <= limit < pattern length")
    blocks = limit + 1
    candidates = set()
    indexes = {}
    for block in range(blocks):
        left = block * len(pattern) // blocks
        right = (block + 1) * len(pattern) // blocks
        seed = pattern[left:right]
        k = len(seed)
        if k not in indexes:
            indexes[k] = kmer_index(text, k)
        for hit in indexes[k].get(seed, []):
            start = hit - left
            if 0 <= start <= len(text) - len(pattern):
                candidates.add(start)
    return sorted(start for start in candidates
                  if hamming_module.hamming(pattern, text[start:start + len(pattern)]) <= limit)


if __name__ == "__main__":
    p, t = "GCTACG", "GCTTCGTTGCTACA"
    hits = seed_match(p, t, 2)
    assert hits == hamming_module.approximate_scan(p, t, 2)
    print("Verified hits:", hits)
```

**Execution** (from the course directory)

```bash
python3 02-preprocessing-indexing-and-approximate-matching/09_pigeonhole_matching.py
```

**Example output**

```text
Verified hits: [0, 8]
```

**Interpretation and limitations**

Offsets 0 and 8 pass verification. This guarantee is limited to substitutions with fixed-length alignments; indels can change the relationship between a seed coordinate and an alignment start. Repetitive seeds may also produce many false candidates.

**Independent exercise**

For pattern `ACGTACGT` and e=2, compute the integer partition boundaries used by the code. Show why every block remains nonempty, and compare the verified hits with exhaustive scanning on a text of your choice.

## 3. Edit distance, alignment and overlaps

[Section guide](03-edit-distance-alignment-and-overlaps/README.md)

Sequencing reads may differ from a reference through substitutions, insertions or deletions. Hamming distance cannot model changes in length; dynamic programming provides a systematic way to optimise an edit or alignment objective across prefix pairs. Global alignment accounts for complete input strings, approximate substring matching allows free reference flanks, and local alignment identifies a high-scoring region of similarity. The initialisation, recurrence, optimisation direction and traceback conditions determine the biological question answered by each method.

Assembly introduces a different task: comparing reads with one another when no reference is assumed. Coverage matters because reads must represent the target sequence adequately, while directional overlaps provide possible adjacency information. The first assembly principles emphasise sufficient coverage and sufficient overlap; neither alone guarantees reconstruction. The laboratories here use explicit placements and error-free overlaps to isolate these ideas.

**Section learning outcomes**

- Construct edit-distance matrices and recover optimal alignments.
- Distinguish global, local and approximate substring objectives.
- Compute coverage depth and distinguish it from breadth.
- Construct directional weighted overlap graphs.

### Laboratory 3.1: Dynamic programming for edit distance

**Objective.** Build the edit-distance matrix for `GATCA` and `GTCCA`, with unit cost for insertions, deletions and substitutions.

**Conceptual foundations**

Levenshtein edit distance is the minimum number of substitutions, insertions and deletions required to transform one string into another. Let $D_{ij}$ represent the edit distance between prefixes $X[:i]$ and $Y[:j]$. Initialise $D_{i0}=i$ and $D_{0j}=j$. Then compute

$$D_{ij}=\min\{D_{i-1,j}+1,\ D_{i,j-1}+1,\ D_{i-1,j-1}+\mathbf{1}(X_{i-1}\ne Y_{j-1})\}.$$

The three candidates correspond to deleting, inserting or aligning a character (match or substitution).

**Worked methodology**

For `GATCA` and `GTCCA`, start at the empty-prefix cell D[0][0]=0. At D[1][1], G matches G, so the diagonal contribution is zero and the minimum is zero. At D[2][2], A differs from T; the diagonal contribution is $0+1=1$, while insertion and deletion cost more. Fill successive rows using previously computed cells. The final cell compares the complete strings.

**Implementation:** [01_edit_distance.py](03-edit-distance-alignment-and-overlaps/01_edit_distance.py)

```python
#!/usr/bin/env python3
"""Compute edit distance with dynamic programming. Independent practice example."""

def edit_matrix(first, second):
    rows, cols = len(first) + 1, len(second) + 1
    d = [[0] * cols for _ in range(rows)]
    for i in range(rows):
        d[i][0] = i
    for j in range(cols):
        d[0][j] = j
    for i in range(1, rows):
        for j in range(1, cols):
            deletion = d[i - 1][j] + 1
            insertion = d[i][j - 1] + 1
            substitution = d[i - 1][j - 1] + (first[i - 1] != second[j - 1])
            d[i][j] = min(deletion, insertion, substitution)
    return d


def edit_distance(first, second):
    return edit_matrix(first, second)[-1][-1]


if __name__ == "__main__":
    d = edit_matrix("GATCA", "GTCCA")
    for row in d:
        print(row)
    print("Edit distance:", d[-1][-1])
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/01_edit_distance.py
```

**Example output**

```text
[0, 1, 2, 3, 4, 5]
[1, 0, 1, 2, 3, 4]
[2, 1, 1, 2, 3, 3]
[3, 2, 1, 2, 3, 4]
[4, 3, 2, 1, 2, 3]
[5, 4, 3, 2, 2, 2]
Edit distance: 2
```

**Interpretation and limitations**

The matrix's bottom-right entry is two. The algorithm uses $O(mn)$ time and space. If only the score is required, retaining two rows can reduce auxiliary memory; the full matrix is useful for traceback.

**Independent exercise**

Construct the complete matrix for `AGT` and `AT`. Identify which recurrence term produces the optimal final score and explain the biological meaning of the edit.

### Laboratory 3.2: Traceback and reconstruction of an optimal alignment

**Objective.** Recover one optimal alignment of `ACGTCA` and `ACTCA` using the edit matrix.

**Conceptual foundations**

A dynamic-programming score gives the minimum cost but does not identify the corresponding sequence of operations. Traceback moves from the bottom-right matrix cell to the origin along predecessors satisfying the recurrence. A diagonal move consumes both characters, a vertical move consumes a character from the first string, and a horizontal move consumes one from the second. Gaps are represented by `-`.

**Worked methodology**

For `ACGTCA` and `ACTCA`, one optimal alignment is `ACGTCA` against `AC-TCA`. The G in the first string aligns with a gap in the second. The script visits cells backwards and appends symbols to two lists, then reverses them to recover the forward alignment. It tests diagonal, vertical and horizontal moves in that order, defining a deterministic tie-breaking rule.

**Implementation:** [02_edit_distance_traceback.py](03-edit-distance-alignment-and-overlaps/02_edit_distance_traceback.py)

```python
#!/usr/bin/env python3
"""Recover an edit alignment. Independent practice example."""

from importlib import import_module
edit_matrix = import_module("01_edit_distance").edit_matrix


def traceback(first, second):
    d = edit_matrix(first, second)
    i, j = len(first), len(second)
    a, b = [], []
    while i or j:
        if i and j and d[i][j] == d[i - 1][j - 1] + (first[i - 1] != second[j - 1]):
            a.append(first[i - 1]); b.append(second[j - 1])
            i -= 1; j -= 1
        elif i and d[i][j] == d[i - 1][j] + 1:
            a.append(first[i - 1]); b.append("-")
            i -= 1
        else:
            a.append("-"); b.append(second[j - 1])
            j -= 1
    return "".join(reversed(a)), "".join(reversed(b)), d[-1][-1]


if __name__ == "__main__":
    a, b, cost = traceback("ACGTCA", "ACTCA")
    print(a, b, sep="\n")
    print("Cost:", cost)
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/02_edit_distance_traceback.py
```

**Example output**

```text
ACGTCA
AC-TCA
Cost: 1
```

**Interpretation and limitations**

The alignment cost is one, and removing gaps reconstructs both original strings. Multiple distinct alignments can attain the same optimal score; the implementation returns one rather than enumerating every optimal path.

**Independent exercise**

Find an optimal alignment of `AAG` and `AG`. Identify another equally good alignment if possible, and explain why tie-breaking can change the displayed alignment without changing its score.

### Laboratory 3.3: Approximate substring matching with insertions and deletions

**Objective.** Find the minimum edit cost of matching `GACTA` to any substring of `TTGACCTAAG`.

**Conceptual foundations**

When matching a short pattern to a longer reference, global edit distance incorrectly penalises unrelated flanking sequence. Retain the unit-cost recurrence but initialise the entire first row to zero, so a reference prefix is free. Initialise the first column as $D_{i0}=i$ so deleting pattern bases still incurs a cost. The best score is $\min_{0\le j\le n}D_{mj}$, allowing the reference suffix to remain unaligned.

**Worked methodology**

For pattern `GACTA` in `TTGACCTAAG`, an approximate occurrence is the interval `[2:8]`, `GACCTA`. It differs by one inserted C. The implementation fills a matrix with the pattern on rows and reference on columns, then collects all column indices attaining the minimum on the last row. Those indices are exclusive end offsets, not alignment starts.

**Implementation:** [03_approximate_substring_edit.py](03-edit-distance-alignment-and-overlaps/03_approximate_substring_edit.py)

```python
#!/usr/bin/env python3
"""Match a pattern with gaps allowed. Independent practice example."""

def best_substring(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    d = [[0] * (len(text) + 1) for _ in range(len(pattern) + 1)]
    for i in range(1, len(pattern) + 1):
        d[i][0] = i
        for j in range(1, len(text) + 1):
            d[i][j] = min(d[i - 1][j] + 1, d[i][j - 1] + 1,
                          d[i - 1][j - 1] + (pattern[i - 1] != text[j - 1]))
    best = min(d[-1])
    ends = [j for j, cost in enumerate(d[-1]) if cost == best]
    return best, ends


if __name__ == "__main__":
    cost, ends = best_substring("GACTA", "TTGACCTAAG")
    print("Minimum edit cost:", cost)
    print("Exclusive end offsets:", ends)
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/03_approximate_substring_edit.py
```

**Example output**

```text
Minimum edit cost: 1
Exclusive end offsets: [8]
```

**Interpretation and limitations**

The best edit cost is one and the end is 8. The implementation does not trace back the corresponding start or enumerate every possible alignment; the displayed interval is a manually identifiable example. The zero first row permits free leading reference sequence, not free errors inside the aligned region.

**Independent exercise**

Modify the pattern or text to contain a second equally good occurrence. Examine the bottom row and extend the algorithm with traceback to recover a start coordinate for each reported end.

### Laboratory 3.4: Weighted global alignment and biological substitution costs

**Objective.** Compare `ACTG` with `AGTG`, `GCTG` and `ATG` using transition cost 2, transversion cost 4 and gap cost 5.

**Conceptual foundations**

Unit edit distance treats every substitution equally. A weighted model can assign different costs to transitions (A↔G or C↔T) and transversions (purine↔pyrimidine). This laboratory uses illustrative costs 0 for matches, 2 for transitions, 4 for transversions and 5 for each gap character. Replace the diagonal indicator by $c(x_i,y_j)$ and the insertion/deletion cost by g; boundary values become $ig$ and $jg$.

**Worked methodology**

Compare `ACTG` with `AGTG`: C↔G is a transversion and costs four. Comparing `ACTG` with `GCTG` changes A↔G, a transition costing two. Comparing `ACTG` with `ATG` can delete C for a cost of five. The recurrence chooses the least costly sequence of operations under the specified model rather than simply counting mismatches.

**Implementation:** [04_weighted_global_alignment.py](03-edit-distance-alignment-and-overlaps/04_weighted_global_alignment.py)

```python
#!/usr/bin/env python3
"""Use biological mismatch penalties. Independent practice example."""

def substitution_cost(a, b):
    if a == b:
        return 0
    if {a, b} in ({"A", "G"}, {"C", "T"}):
        return 2
    return 4


def global_cost(first, second, gap=5):
    if gap < 0 or set(first + second) - set("ACGT"):
        raise ValueError("Use uppercase ACGT and nonnegative gap cost")
    d = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    for i in range(len(first) + 1):
        d[i][0] = i * gap
    for j in range(len(second) + 1):
        d[0][j] = j * gap
    for i in range(1, len(first) + 1):
        for j in range(1, len(second) + 1):
            d[i][j] = min(d[i - 1][j] + gap, d[i][j - 1] + gap,
                          d[i - 1][j - 1] + substitution_cost(first[i - 1], second[j - 1]))
    return d[-1][-1]


if __name__ == "__main__":
    for second in ("AGTG", "GCTG", "ATG"):
        print("ACTG", second, "cost:", global_cost("ACTG", second))
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/04_weighted_global_alignment.py
```

**Example output**

```text
ACTG AGTG cost: 4
ACTG GCTG cost: 2
ACTG ATG cost: 5
```

**Interpretation and limitations**

These scores reflect the chosen teaching penalties, not estimated mutation probabilities or a calibrated biological scoring system. The alignment is global, so both input strings are fully accounted for. The gap penalty is linear and does not distinguish gap opening from extension.

**Independent exercise**

Change the gap cost to one and compare the scores. Explain why two gap characters may sometimes become cheaper than one transversion under this artificial scoring scheme.

### Laboratory 3.5: Local alignment with Smith–Waterman dynamic programming

**Objective.** Find an optimal local alignment between `TTACGTC` and `GGACGTAA` with match reward 2, mismatch penalty 1 and gap penalty 2.

**Conceptual foundations**

Local alignment identifies a high-scoring pair of subsequences rather than forcing complete strings to align. In a score-maximising formulation with substitution score $s$ and positive gap penalty g, use

$$H_{ij}=\max\{0,H_{i-1,j-1}+s(x_i,y_j),H_{i-1,j}-g,H_{i,j-1}-g\}.$$

The zero option resets an unproductive alignment. Initialise all boundary entries to zero, select the largest matrix value and trace back to a zero cell. The laboratory uses match +2, mismatch −1 and gap −2.

**Worked methodology**

The strings `TTACGTC` and `GGACGTAA` contain the common internal motif `ACGT`. Four consecutive matches yield $4\times2=8$. The algorithm records the first maximum encountered during row-wise traversal and reconstructs its alignment. The interval `(2, 6)` denotes bases at indices 2 through 5 in each input.

**Implementation:** [05_local_alignment.py](03-edit-distance-alignment-and-overlaps/05_local_alignment.py)

```python
#!/usr/bin/env python3
"""Find a high-scoring local match. Independent practice example."""

def local_alignment(first, second):
    d = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    best, end_i, end_j = 0, 0, 0
    for i in range(1, len(first) + 1):
        for j in range(1, len(second) + 1):
            score = 2 if first[i - 1] == second[j - 1] else -1
            d[i][j] = max(0, d[i - 1][j - 1] + score,
                          d[i - 1][j] - 2, d[i][j - 1] - 2)
            if d[i][j] > best:
                best, end_i, end_j = d[i][j], i, j
    i, j = end_i, end_j
    a, b = [], []
    while d[i][j] > 0:
        score = 2 if first[i - 1] == second[j - 1] else -1
        if d[i][j] == d[i - 1][j - 1] + score:
            a.append(first[i - 1]); b.append(second[j - 1]); i -= 1; j -= 1
        elif d[i][j] == d[i - 1][j] - 2:
            a.append(first[i - 1]); b.append("-"); i -= 1
        else:
            a.append("-"); b.append(second[j - 1]); j -= 1
    return best, "".join(reversed(a)), "".join(reversed(b)), (i, end_i), (j, end_j)


if __name__ == "__main__":
    score, a, b, x, y = local_alignment("TTACGTC", "GGACGTAA")
    print("Score:", score)
    print(a, b, sep="\n")
    print("Half-open intervals:", x, y)
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/05_local_alignment.py
```

**Example output**

```text
Score: 8
ACGT
ACGT
Half-open intervals: (2, 6) (2, 6)
```

**Interpretation and limitations**

The highest local score is eight. Local alignment can exclude dissimilar flanks, unlike global alignment. A score is not itself a statistical significance measure; its interpretation depends on sequence composition, scoring parameters and a suitable null model.

**Independent exercise**

Compare the output when both sequences are identical and when they share no characters. Predict the optimal score and the resulting intervals in both cases.

### Laboratory 3.6: Sequencing depth and coverage breadth

**Objective.** For a synthetic ten-base genome, place reads of lengths 4, 5 and 3 at offsets 0, 2 and 7. Compute per-base and average depth.

**Conceptual foundations**

Depth $d_i$ is the number of aligned reads covering reference base i. For reference length G, average depth is $\overline d=G^{-1}\sum_{i=0}^{G-1}d_i$. If every read placement is fully contained and has no gaps, this equals total aligned read length divided by G. Breadth is the fraction of reference positions covered at least once, a different statistic.

**Worked methodology**

The placements `(0,4)`, `(2,5)` and `(7,3)` cover `[0,4)`, `[2,7)` and `[7,10)`. Increment each position for every read that covers it. Positions 2 and 3 receive depth two; the others receive depth one. The total depth is $4+5+3=12$, so mean depth is $12/10=1.2$.

**Implementation:** [06_coverage.py](03-edit-distance-alignment-and-overlaps/06_coverage.py)

```python
#!/usr/bin/env python3
"""Calculate sequencing coverage. Independent practice example."""

def coverage(genome_length, placements):
    if genome_length <= 0:
        raise ValueError("Genome length must be positive")
    depth = [0] * genome_length
    for start, length in placements:
        if start < 0 or length < 0 or start + length > genome_length:
            raise ValueError("Read is outside reference")
        for i in range(start, start + length):
            depth[i] += 1
    return depth, sum(depth) / genome_length


if __name__ == "__main__":
    depth, mean = coverage(10, [(0, 4), (2, 5), (7, 3)])
    print("Depth:", depth)
    print("Mean coverage:", mean)
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/06_coverage.py
```

**Example output**

```text
Depth: [1, 1, 2, 2, 1, 1, 1, 1, 1, 1]
Mean coverage: 1.2
```

**Interpretation and limitations**

The mean is 1.2-fold and breadth is 100% in this toy example. Two samples with identical average depth can have very different breadth and depth distributions. This implementation assumes contiguous known placements; real alignments may require CIGAR-aware handling, base-quality filtering and duplicate policies.

**Independent exercise**

Construct a placement set with mean depth 1.2 but breadth below 100%. Report the depth vector, breadth and mean, and explain why these statistics should be reported separately.

### Laboratory 3.7: Directional suffix–prefix overlaps

**Objective.** Find the longest overlap from `TTCGAT` to `GATACC`, then reverse the direction.

**Conceptual foundations**

For reads A and B, define overlap length $o(A,B)$ as the largest positive k such that the length-k suffix of A equals the length-k prefix of B. If no qualifying k meets the minimum threshold, the overlap is zero. This relationship is directed: generally $o(A,B)\ne o(B,A)$. A consistent merge has length $|A|+|B|-o(A,B)$.

**Worked methodology**

For `TTCGAT` and `GATACC`, compare suffixes and prefixes from the largest possible length downward. The three-base suffix `GAT` equals B's prefix. Larger overlaps fail. In the reverse direction no suffix of B equals a nonempty prefix of A. Concatenate A with `B[3:]`, giving `TTCGATACC` with length $6+6-3=9$.

**Implementation:** [07_pairwise_overlap.py](03-edit-distance-alignment-and-overlaps/07_pairwise_overlap.py)

```python
#!/usr/bin/env python3
"""Measure a suffix-prefix overlap. Independent practice example."""

def overlap(first, second, minimum=1):
    if minimum < 1:
        raise ValueError("Minimum overlap must be positive")
    for size in range(min(len(first), len(second)), minimum - 1, -1):
        if first[-size:] == second[:size]:
            return size
    return 0


if __name__ == "__main__":
    a, b = "TTCGAT", "GATACC"
    print("A -> B:", overlap(a, b))
    print("B -> A:", overlap(b, a))
    print("Merged:", a + b[overlap(a, b):])
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/07_pairwise_overlap.py
```

**Example output**

```text
A -> B: 3
B -> A: 0
Merged: TTCGATACC
```

**Interpretation and limitations**

The output demonstrates that overlap direction determines the sequence of a proposed assembly. Exact overlaps can arise by chance in repetitive DNA, and an overlap alone does not establish that two reads are adjacent in the original genome.

**Independent exercise**

Calculate overlaps in both directions for `ACGTA` and `GTACC`. Repeat with minimum overlap four and describe the effect of the threshold.

### Laboratory 3.8: Directed overlap graphs

**Objective.** Compare all ordered pairs of four synthetic reads and retain edges with overlaps of at least three bases.

**Conceptual foundations**

An overlap graph represents each read occurrence as a vertex and each qualifying directional suffix–prefix overlap as an edge weighted by its length. For r reads, testing all ordered distinct pairs requires $r(r-1)$ overlap calculations. Increasing the minimum overlap suppresses some chance matches but may remove genuine low-overlap connections.

**Worked methodology**

The four reads are numbered 0 through 3. Compare every ordered pair except pairs with the same index. With threshold three, read 0 ends in `GAT`, read 1 begins in `GAT` and ends in `ACC`, read 2 begins in `ACC` and ends in `GTA`, and read 3 begins in `GTA`. The result is a directed chain `0 → 1 → 2 → 3`. Identical sequences at different indices would still represent different read occurrences.

**Implementation:** [08_overlap_graph.py](03-edit-distance-alignment-and-overlaps/08_overlap_graph.py)

```python
#!/usr/bin/env python3
"""Build a directed overlap graph. Independent practice example."""

from importlib import import_module
overlap = import_module("07_pairwise_overlap").overlap


def overlap_graph(reads, minimum):
    edges = []
    for i, first in enumerate(reads):
        for j, second in enumerate(reads):
            if i != j:
                weight = overlap(first, second, minimum)
                if weight:
                    edges.append((i, j, weight))
    return edges


if __name__ == "__main__":
    reads = ["TTCGAT", "GATACC", "ACCGTA", "GTATTT"]
    for i, read in enumerate(reads):
        print(f"Read {i}: {read}")
    for i, j, weight in overlap_graph(reads, 3):
        print(f"{i} -> {j}: {weight} bases")
```

**Execution** (from the course directory)

```bash
python3 03-edit-distance-alignment-and-overlaps/08_overlap_graph.py
```

**Example output**

```text
Read 0: TTCGAT
Read 1: GATACC
Read 2: ACCGTA
Read 3: GTATTT
0 -> 1: 3 bases
1 -> 2: 3 bases
2 -> 3: 3 bases
```

**Interpretation and limitations**

The graph contains three edges, each of weight three. A path suggests a possible assembly but is not proof of uniqueness. A more scalable candidate search indexes k-mers of reads and checks only reads containing the required suffix seed; exact overlap verification is still necessary. This script intentionally uses all pairs for transparency.

**Independent exercise**

Add a fifth read sharing the suffix seed of read 1. Draw the resulting graph, identify the branching vertex, and explain how a k-mer index could reduce the number of tested read pairs.

## 4. Algorithms for genome assembly

[Section guide](04-genome-assembly/README.md)

Genome assembly combines overlapping reads to infer longer sequences. The shortest common superstring formulation is mathematically intuitive but cannot in general be solved efficiently by exhaustive search. Greedy merging provides a heuristic alternative. The third assembly principle concerns repeats: repeated sequence can make different genomes compatible with the same observations, even when reads are accurate.

The de Bruijn graph formulation represents k-mers by directed edges between shorter contexts. In an ideal complete multiset of error-free k-mers, an Eulerian trail yields a compatible sequence. Real read data differ from this ideal through uneven coverage, sequencing error, diploidy and structural variation. Longer reads and paired-end or other linkage information may bridge repeats, while production assemblers incorporate error correction, graph simplification and validation. These laboratories establish the mathematical concepts rather than replace production software.

**Section learning outcomes**

- Explain exhaustive and greedy superstring methods and their trade-offs.
- Quantify information loss caused by repeats and distinct k-mer sets.
- Construct de Bruijn multigraphs and determine Eulerian feasibility.
- Explain why reconstruction may remain nonunique despite exact k-mer counts.

### Laboratory 4.1: Exhaustive shortest common superstring

**Objective.** Find one shortest string containing `TTCGA`, `CGATT`, `ATTGC` and `CGA` as substrings.

**Conceptual foundations**

The shortest common superstring (SCS) problem seeks a minimum-length string containing every input read as a substring. It is computationally hard in general. For tiny sets, remove duplicate and contained reads, enumerate all permutations and merge consecutive strings using maximum suffix–prefix overlap. For r remaining reads there are $r!$ orderings; the implementation caps r at eight.

**Worked methodology**

The input is `TTCGA`, `CGATT`, `ATTGC` and `CGA`. The last string is contained in the first two, so removing it does not alter the feasible solutions. One ordering is `TTCGA → CGATT → ATTGC`. The first merge uses the overlap `CGA` (length three), giving `TTCGATT`. The second uses `ATT` (length three), yielding `TTCGATTGC`. The resulting length is $5+5+5-3-3=9$.

**Implementation:** [01_shortest_superstring.py](04-genome-assembly/01_shortest_superstring.py)

```python
#!/usr/bin/env python3
"""Search for a shortest common superstring. Independent practice example."""

from itertools import permutations
from pathlib import Path
from importlib import import_module
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / "03-edit-distance-alignment-and-overlaps"))
overlap = import_module("07_pairwise_overlap").overlap


def remove_contained(reads):
    unique = sorted(set(reads) - {""})
    return [read for read in unique if not any(read != other and read in other for other in unique)]


def shortest_superstring(reads):
    reads = remove_contained(reads)
    if len(reads) > 8:
        raise ValueError("Use at most eight noncontained reads in brute force")
    best = None
    for order in permutations(reads):
        result = ""
        for read in order:
            if read not in result:
                result += read[overlap(result, read):]
        if best is None or (len(result), result) < (len(best), best):
            best = result
    return best


if __name__ == "__main__":
    reads = ["TTCGA", "CGATT", "ATTGC", "CGA"]
    result = shortest_superstring(reads)
    assert all(read in result for read in reads)
    print("Superstring:", result)
    print("Length:", len(result))
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/01_shortest_superstring.py
```

**Example output**

```text
Superstring: TTCGATTGC
Length: 9
```

**Interpretation and limitations**

The algorithm returns a shortest string of length nine after exploring all six orders of the three noncontained reads. Lexicographic ordering resolves equal-length results. The returned SCS need not be the true biological genome, particularly in the presence of repeats or sequencing errors.

**Independent exercise**

Construct three overlapping four-base reads and enumerate all six permutations manually. Compare their merged lengths and check that the selected superstring contains every original read.

### Laboratory 4.2: Greedy shortest-superstring approximation

**Objective.** Repeatedly merge the pair with the largest overlap. Compare the resulting length with the exact method for a tiny synthetic read set.

**Conceptual foundations**

A greedy algorithm chooses the pair with the greatest available overlap at each step. It reduces the read pool iteratively rather than enumerating every permutation. The local decision can be efficient but does not guarantee a globally shortest answer. Recomputing all ordered pairs each iteration entails roughly cubic pair-selection work in the number of reads, excluding the cost of the string-overlap operations.

**Worked methodology**

Using the previous example, remove contained reads and identify maximal directional overlaps. Both `TTCGA → CGATT` and `CGATT → ATTGC` have length three. The sorted pool and strict greater-than update make the chosen tie deterministic. Merge the selected pair, remove any newly contained strings and repeat until one string remains. When no positive overlaps are available, the code concatenates reads, which is a mathematical superstring operation rather than evidence of genomic adjacency.

**Implementation:** [02_greedy_superstring.py](04-genome-assembly/02_greedy_superstring.py)

```python
#!/usr/bin/env python3
"""Merge reads greedily. Independent practice example."""

from importlib import import_module
scs = import_module("01_shortest_superstring")
overlap = scs.overlap


def greedy_superstring(reads):
    pool = scs.remove_contained(reads)
    while len(pool) > 1:
        best, pair = -1, None
        for i, first in enumerate(pool):
            for j, second in enumerate(pool):
                if i != j:
                    size = overlap(first, second)
                    if size > best:
                        best, pair = size, (i, j)
        i, j = pair
        merged = pool[i] + pool[j][best:]
        pool = scs.remove_contained([read for k, read in enumerate(pool) if k not in (i, j)] + [merged])
    return pool[0] if pool else ""


if __name__ == "__main__":
    reads = ["TTCGA", "CGATT", "ATTGC", "CGA"]
    greedy = greedy_superstring(reads)
    exact = scs.shortest_superstring(reads)
    assert all(read in greedy for read in reads)
    print("Greedy:", greedy, len(greedy))
    print("Exact:", exact, len(exact))
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/02_greedy_superstring.py
```

**Example output**

```text
Greedy: TTCGATTGC 9
Exact: TTCGATTGC 9
```

**Interpretation and limitations**

Both exhaustive and greedy methods return `TTCGATTGC` in this example. Agreement on one input does not establish optimality of the greedy method for all inputs. The containment assertion checks feasibility, while the exhaustive result provides a small-scale comparator.

**Independent exercise**

Design several small read sets and compare greedy and exact output lengths. Examine ties and attempt to find an example where the greedy result is longer than the optimum.

### Laboratory 4.3: Repetitive DNA and information loss

**Objective.** Compare the 3-mer counts of `ACACAC` and `ACACACAC`. Observe what information is lost if only distinct k-mers are retained.

**Conceptual foundations**

A distinct k-mer set preserves whether a substring occurs, but discards occurrence counts. A multiset retains multiplicities. Repetitive regions can generate the same short substrings repeatedly, obscuring repeat length and ordering. Even empirical k-mer counts from reads depend on sequencing coverage and errors, not only genomic copy number.

**Worked methodology**

Slide a 3-mer window over `ACACAC`. Its four windows alternate `ACA` and `CAC`, with two of each. For `ACACACAC`, there are six windows, three of each. Both sets are exactly `{ACA, CAC}`, despite their different lengths. The `Counter` object retains counts, while converting it to a set retains keys only.

**Implementation:** [03_repeat_ambiguity.py](04-genome-assembly/03_repeat_ambiguity.py)

```python
#!/usr/bin/env python3
"""Explore why repeats complicate assembly. Independent practice example."""

from collections import Counter


def kmer_counts(seq, k):
    if k < 1:
        raise ValueError("k must be positive")
    return Counter(seq[i:i + k] for i in range(len(seq) - k + 1))


if __name__ == "__main__":
    a = kmer_counts("ACACAC", 3)
    b = kmer_counts("ACACACAC", 3)
    print("First counts:", dict(a))
    print("Second counts:", dict(b))
    print("Same distinct k-mers:", set(a) == set(b))
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/03_repeat_ambiguity.py
```

**Example output**

```text
First counts: {'ACA': 2, 'CAC': 2}
Second counts: {'ACA': 3, 'CAC': 3}
Same distinct k-mers: True
```

**Interpretation and limitations**

The output demonstrates a concrete loss of information under distinct-k-mer representation. Full multiplicity in idealised complete sequence-derived data distinguishes these two strings, but the next graph examples show that multiplicity itself does not always determine order.

**Independent exercise**

Compare `ATATAT` and `ATATATATAT` with k=2, 3 and 5. Identify when their distinct k-mer sets differ, and explain how longer reads could bridge repetitive regions.

### Laboratory 4.4: Construction of a de Bruijn multigraph

**Objective.** Split `TACGACGTT` into 3-mers and build edges between each k-mer prefix and suffix.

**Conceptual foundations**

For a k-mer of length k≥2, form a directed edge from its length-(k−1) prefix to its length-(k−1) suffix. Vertices represent distinct (k−1)-mers and every k-mer occurrence contributes an edge, including parallel edges. A de Bruijn graph compresses shared sequence context and converts idealised reconstruction into an edge-traversal problem.

**Worked methodology**

The sequence `TACGACGTT` yields seven 3-mers: `TAC`, `ACG`, `CGA`, `GAC`, `ACG`, `CGT`, `GTT`. For `ACG`, construct edge `AC → CG`; it occurs twice. The `set` stores unique vertices, while the edge list preserves multiplicity. The printed `Counter` summarises parallel edges rather than removing them.

**Implementation:** [04_debruijn_graph.py](04-genome-assembly/04_debruijn_graph.py)

```python
#!/usr/bin/env python3
"""Build a de Bruijn multigraph. Independent practice example."""

from collections import Counter


def debruijn(kmers):
    kmers = list(kmers)
    if not kmers:
        return set(), []
    k = len(kmers[0])
    if k < 2 or any(len(word) != k for word in kmers):
        raise ValueError("Use equal-length k-mers with k >= 2")
    nodes, edges = set(), []
    for word in kmers:
        start, end = word[:-1], word[1:]
        nodes.update((start, end))
        edges.append((start, end))
    return nodes, edges


if __name__ == "__main__":
    seq, k = "TACGACGTT", 3
    nodes, edges = debruijn(seq[i:i + k] for i in range(len(seq) - k + 1))
    print("Nodes:", sorted(nodes))
    for (a, b), count in sorted(Counter(edges).items()):
        print(f"{a} -> {b}: {count}")
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/04_debruijn_graph.py
```

**Example output**

```text
Nodes: ['AC', 'CG', 'GA', 'GT', 'TA', 'TT']
AC -> CG: 2
CG -> GA: 1
CG -> GT: 1
GA -> AC: 1
GT -> TT: 1
TA -> AC: 1
```

**Interpretation and limitations**

The graph contains six vertices and seven edge occurrences. The branch at `CG` permits different next edges, and the repeated `AC → CG` edge must be traversed twice in an Eulerian reconstruction. This demonstration assumes complete k-mer multiplicity from an error-free sequence, not the noisy and uneven coverage of real reads.

**Independent exercise**

Build the graph for `ACGTAC` using k=3. List all vertices and directed edge multiplicities, and determine each vertex's in-degree and out-degree.

### Laboratory 4.5: Eulerian walks and sequence reconstruction

**Objective.** Use the complete multiset of 3-mers from `TACGACGTT` and traverse each graph edge once.

**Conceptual foundations**

An Eulerian trail traverses each directed edge exactly once. For a directed multigraph, vertices of nonzero degree must belong to a single weakly connected component, and either all in/out degrees balance (a circuit) or one start has out-degree minus in-degree +1 and one end has −1. Other vertices must balance. A stack-based Hierholzer traversal consumes edges and assembles a route on backtracking.

**Worked methodology**

For the previous graph, `TA` has one excess outgoing edge and `TT` one excess incoming edge. Begin at `TA`, follow an available edge and remove that occurrence from the adjacency list. When a vertex has no unused outgoing edge, pop it onto the route. Reverse the accumulated route at the end. The implementation verifies that the traversed edge multiset equals the original, detecting disconnected components or incomplete traversal. To spell the sequence, take the first vertex then append the final character of each subsequent vertex.

**Implementation:** [05_eulerian_walk.py](04-genome-assembly/05_eulerian_walk.py)

```python
#!/usr/bin/env python3
"""Reconstruct a string using an Eulerian walk. Independent practice example."""

from collections import Counter, defaultdict
from importlib import import_module


debruijn = import_module("04_debruijn_graph").debruijn


def eulerian_walk(edges):
    if not edges:
        return []
    incoming, outgoing = Counter(), Counter()
    adjacency = defaultdict(list)
    for a, b in edges:
        adjacency[a].append(b)
        outgoing[a] += 1
        incoming[b] += 1
    nodes = set(incoming) | set(outgoing)
    delta = {v: outgoing[v] - incoming[v] for v in nodes}
    starts = [v for v in nodes if delta[v] == 1]
    ends = [v for v in nodes if delta[v] == -1]
    if any(abs(d) > 1 for d in delta.values()) or len(starts) != len(ends) or len(starts) > 1:
        raise ValueError("Graph has no Eulerian trail")
    start = starts[0] if starts else min(outgoing)
    for v in adjacency:
        adjacency[v].sort(reverse=True)
    stack, route = [start], []
    while stack:
        v = stack[-1]
        if adjacency[v]:
            stack.append(adjacency[v].pop())
        else:
            route.append(stack.pop())
    route.reverse()
    if Counter(zip(route, route[1:])) != Counter(edges):
        raise ValueError("Graph is disconnected or has no Eulerian trail")
    return route


def spell(route):
    return route[0] + "".join(node[-1] for node in route[1:]) if route else ""


if __name__ == "__main__":
    seq, k = "TACGACGTT", 3
    words = [seq[i:i + k] for i in range(len(seq) - k + 1)]
    nodes, edges = debruijn(words)
    route = eulerian_walk(edges)
    result = spell(route)
    assert Counter(words) == Counter(result[i:i + k] for i in range(len(result) - k + 1))
    print("Walk:", " -> ".join(route))
    print("Reconstruction:", result)
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/05_eulerian_walk.py
```

**Example output**

```text
Walk: TA -> AC -> CG -> GA -> AC -> CG -> GT -> TT
Reconstruction: TACGACGTT
```

**Interpretation and limitations**

The trail `TA → AC → CG → GA → AC → CG → GT → TT` spells `TACGACGTT`. With E edges from k-mers, the reconstructed length is $(k-1)+E=2+7=9$. Traversal itself is linear in graph size, but this implementation also sorts adjacency lists for deterministic results. A valid Eulerian trail need not be unique.

**Independent exercise**

Reconstruct the graph from the preceding independent exercise. Then supply two disconnected cycles with balanced degrees and explain why the final edge-multiset validation must reject them.

### Laboratory 4.6: Nonunique reconstruction and assembly identifiability

**Objective.** Show that `ACAGACA` and `AGACACA` have the same multiset of 2-mers.

**Conceptual foundations**

An assembly problem is nonidentifiable if distinct sequences generate the same observed data under the assumed observation model. Complete k-mer multiplicities need not specify a unique linear genome. In a de Bruijn graph, several Eulerian trails can traverse the same edge multiset but spell distinct strings. Longer-range evidence can disambiguate some of these trails.

**Worked methodology**

Compare `ACAGACA` and `AGACACA`. Their 2-mer multisets both contain `AC` twice, `CA` twice, `AG` once and `GA` once. Yet the strings differ in the order of the A-to-C and A-to-G excursions. Their 4-mer multisets are not equal. Increasing k preserves more context, though larger k also requires sufficiently long, accurate reads and adequate coverage.

**Implementation:** [06_ambiguous_reconstruction.py](04-genome-assembly/06_ambiguous_reconstruction.py)

```python
#!/usr/bin/env python3
"""Compare alternative assemblies. Independent practice example."""

from importlib import import_module
kmer_counts = import_module("03_repeat_ambiguity").kmer_counts

if __name__ == "__main__":
    a, b = "ACAGACA", "AGACACA"
    print("Assembly A:", a)
    print("Assembly B:", b)
    print("Same 2-mer multiset:", kmer_counts(a, 2) == kmer_counts(b, 2))
    print("Same 4-mer multiset:", kmer_counts(a, 4) == kmer_counts(b, 4))
```

**Execution** (from the course directory)

```bash
python3 04-genome-assembly/06_ambiguous_reconstruction.py
```

**Example output**

```text
Assembly A: ACAGACA
Assembly B: AGACACA
Same 2-mer multiset: True
Same 4-mer multiset: False
```

**Interpretation and limitations**

The program verifies equal 2-mer counts and unequal 4-mer counts. This example illustrates a fundamental information limitation rather than a programming defect. Production assemblers incorporate additional evidence, graph simplification and error models; a toy Eulerian traversal is not a validated genome assembly pipeline.

**Independent exercise**

Draw the shared 2-mer graph and trace two distinct Eulerian walks from A back to A. Verify that both walks use the same edges with the same multiplicities, then compare their 3-mer multisets.

## Extending the laboratories to other sequence data

File-based scripts accept paths to permitted, uncompressed FASTA and four-line FASTQ inputs:

```bash
python3 01-dna-sequencing-strings-and-matching/03_parse_fasta.py /path/to/reference.fasta
python3 01-dna-sequencing-strings-and-matching/05_read_fastq.py /path/to/reads.fastq
python3 01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py /path/to/reads.fastq
python3 01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py /path/to/reference.fasta /path/to/reads.fastq
```

Public sequences may be obtained from appropriate repositories, subject to their terms. The teaching parsers support a limited range of input conventions and are not replacements for validated genomic file libraries. The exhaustive algorithms are intended for small inputs. Before adapting an implementation to real data, specify the input alphabet, sequence orientation, coordinate convention, quality model and expected computational cost.

## Computational verification

The [test suite](tests/test_algorithms.py) checks exact and substitution-limited matching over 420 small pattern/reference combinations, selected edit-distance, coverage and superstring cases, FASTA/FASTQ parsing and execution of all 32 numbered demonstrations. The outputs in the laboratories were captured from actual Python executions on the synthetic examples. These checks establish reproducibility on the specified inputs; they do not establish clinical validity, production-scale performance or correctness for every conceivable input.

```bash
python3 tests/test_algorithms.py
```

```text
Exact and approximate matching cases: 420
Edit distance, coverage, assembly and parsing: passed
Numbered demonstrations passed: 32
All checks passed.
```

### Methodological scope

| Method | Key limitation |
|---|---|
| Naive matching and Boyer–Moore | Exact literal matching; search counters exclude preprocessing. |
| Hash and sorted indexes | Memory and construction costs; repetitive seeds produce many candidates. |
| Pigeonhole matching | Guarantee applies to substitutions, not arbitrary indels. |
| Dynamic programming | Full matrices require quadratic space in comparable sequence lengths. |
| Overlap graphs | All-pairs construction scales poorly; overlaps may be ambiguous. |
| Exhaustive superstring | Factorial search, restricted here to eight noncontained reads. |
| Greedy superstring | Locally maximal overlap need not yield the global optimum. |
| de Bruijn reconstruction | Exact k-mer multiset may admit multiple reconstructions; real read data require additional modelling. |

## Completed coursework overview

The four assessed programming assignments addressed sequence matching and read quality; search preprocessing and reference indexing; dynamic programming and directional read overlaps; and genome assembly and validation. The public computational laboratories provide separate, independently designed demonstrations of the underlying algorithms. Assessment prompts, assessment-specific inputs and outputs, and assessed implementations are outside the scope of this repository.

## Repository structure

```text
algorithms-for-dna-sequencing/
├── README.md
├── .gitignore
├── generate_demo_data.py
├── 01-dna-sequencing-strings-and-matching/
│   ├── README.md
│   └── 9 Python laboratories
├── 02-preprocessing-indexing-and-approximate-matching/
│   ├── README.md
│   └── 9 Python laboratories
├── 03-edit-distance-alignment-and-overlaps/
│   ├── README.md
│   └── 8 Python laboratories
├── 04-genome-assembly/
│   ├── README.md
│   └── 6 Python laboratories
└── tests/
    └── test_algorithms.py
```

The generated `data/` directory, private coursework, downloaded datasets and Python cache files are excluded by `.gitignore`. Ignore rules do not untrack files already committed to Git.

## References and attribution

The tutorials are supplementary educational materials aligned with the topics of the Johns Hopkins University course taught by Ben Langmead and Jacob Pritt. They are not official course materials or peer-reviewed research results. The explanations and independent synthetic examples were developed with AI assistance; the course and original teaching resources remain credited to their authors. Lecture slides, transcripts, instructor-supplied code, graded homework and course datasets are not redistributed.

- Langmead, B. and Pritt, J. [Algorithms for DNA Sequencing](https://www.coursera.org/learn/dna-sequencing). Johns Hopkins University, Coursera.
- Langmead, B. and Pritt, J. [Algorithms for DNA Sequencing: practical notebooks](https://github.com/BenLangmead/ads1-notebooks/tree/master). Supplementary reference; notebooks not redistributed.
- [Python 3 documentation](https://docs.python.org/3/).
- [NCBI](https://www.ncbi.nlm.nih.gov/). Reference sequence resources.
- [Coursera Terms of Use and Honor Code](https://www.coursera.org/about/terms).
