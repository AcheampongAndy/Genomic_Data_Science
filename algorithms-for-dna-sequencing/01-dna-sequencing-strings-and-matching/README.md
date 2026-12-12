# Section 1: DNA sequencing, strings and matching

[Return to course overview](../README.md)

## Conceptual overview

DNA sequencing produces observations of molecular sequences rather than a perfect copy of an entire genome. Sanger sequencing uses chain termination; short-read sequencing by synthesis uses repeated cycles of base incorporation and detection on many DNA templates. DNA copying and the physical limits of sequencing motivate computational reconstruction from fragments. Reference-based alignment asks where a read originated in a known genome, whereas de novo assembly attempts to reconstruct sequence from the reads themselves. Both require an understanding of sequence orientation, errors, repeats and data representation.

A **reference** is a collection of known sequences; a **read** is a sequence observation from a sequencing experiment. FASTA represents reference sequences and FASTQ additionally encodes per-base quality. Exact matching offers a transparent starting point but fails at true positions containing sequencing errors or biological differences. The following laboratories connect string operations and file parsing to controlled simulations and exact read placement.

## Section learning outcomes

- Represent DNA strings and interpret zero-based half-open coordinates.
- Decode quality values and compute per-position summaries.
- Implement exact matching and assess its sensitivity in simulated reads.
- Distinguish unique placements, ambiguous placements and unmatched reads.

## Computational laboratories

### Laboratory 1.1: DNA strings and coordinate conventions

**Objective.** Use `TACGGTACA` to retrieve individual bases, a prefix, a suffix and a substring. Join two fragments and check for a motif.

**Conceptual foundations**

A nucleotide sequence can be represented as an ordered string over the alphabet $\Sigma=\{A,C,G,T\}$. Unlike a set, a string preserves the order and multiplicity of its elements. This distinction is fundamental because a motif is defined by both its composition and arrangement. Python uses zero-based indexing and half-open intervals: `S[a:b]` contains positions $a$ through $b-1$ and has length $b-a$ when both bounds are valid.

**Worked methodology**

For `TACGGTACA`, write the indices 0 through 8 above the bases. The interval `[2:6]` includes indices 2, 3, 4 and 5, yielding `CGGT`. Negative indices count backwards from the end; `S[-3:]` gives `ACA`. Concatenating `S[:3]` and `S[3:]` reconstructs the original string because the two intervals partition it without overlap.

**Implementation:** [01_string_basics.py](01_string_basics.py)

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

**Implementation:** [02_dna_string_functions.py](02_dna_string_functions.py)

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

**Implementation:** [03_parse_fasta.py](03_parse_fasta.py)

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

**Implementation:** [04_phred_quality.py](04_phred_quality.py)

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

**Implementation:** [05_read_fastq.py](05_read_fastq.py)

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

**Implementation:** [06_read_quality_by_position.py](06_read_quality_by_position.py)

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

**Implementation:** [07_naive_exact_matching.py](07_naive_exact_matching.py)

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

**Implementation:** [08_simulated_reads.py](08_simulated_reads.py)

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

**Implementation:** [09_match_fastq_reads.py](09_match_fastq_reads.py)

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

