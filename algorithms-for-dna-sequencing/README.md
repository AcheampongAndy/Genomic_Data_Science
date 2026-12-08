# Algorithms for DNA Sequencing

**Institution:** Johns Hopkins University  
**Platform:** Coursera  
**Specialization:** Genomic Data Science  
**Instructors:** Ben Langmead and Jacob Pritt  
**Course:** [Algorithms for DNA Sequencing](https://www.coursera.org/learn/dna-sequencing)  
**Status:** Completed — December 8, 2026  
**Certificate:** [View course certificate](https://www.coursera.org/account/accomplishments/verify/9MKQTKFBR93N)

## About this course

This course introduces the computational methods used to work with DNA sequencing reads. It treats DNA as a string over a small alphabet and uses that representation to study two major problems: locating reads in a known reference genome (read alignment) and reconstructing a genome from its reads when no reference is assumed (de novo assembly).

This folder is an AI-assisted personal learning resource, following the four-module course outline. Each practical problem uses a newly written Python script and synthetic data. The instructors' public notebooks are linked as learning resources, not copied or converted verbatim. These exercises are supplementary practice, not answers to the course's graded homework or quizzes.

## How to use this folder

Python 3.9 or newer is recommended. All scripts use only the Python standard library. No Jupyter, external packages, internet downloads or real genomic datasets are required for the examples. No dataset files are distributed. Generate the tiny artificial FASTA and FASTQ fixtures locally with the script below before running file-based examples. Open a terminal in this directory and run the command below each practice problem. The numbered scripts are ordinary `.py` files; where a script reuses a numbered module, `importlib.import_module()` is used because names beginning with digits cannot appear in an ordinary `import` statement. All search offsets are zero-based unless specified otherwise.

```bash
python3 --version
python3 generate_demo_data.py
python3 01-dna-sequencing-strings-and-matching/01_string_basics.py
python3 tests/test_algorithms.py
```

## Course content

1. [DNA sequencing, strings and matching](#1-dna-sequencing-strings-and-matching)
2. [Preprocessing, indexing and approximate matching](#2-preprocessing-indexing-and-approximate-matching)
3. [Edit distance, alignment and overlaps](#3-edit-distance-alignment-and-overlaps)
4. [Algorithms for genome assembly](#4-algorithms-for-genome-assembly)


## 1. DNA sequencing, strings and matching

Sequencing technologies convert DNA molecules into collections of reads. The course introduces historical Sanger sequencing and sequencing by synthesis, where copying and imaging many DNA templates makes high-throughput sequencing possible. Sequencing errors and uncertainty motivate per-base Phred scores. FASTA holds reference sequences; FASTQ additionally holds per-base quality information. A reference and read can be represented as strings, but sequencing errors, biological variants and repetitive regions make exact matching insufficient in general. The first module starts with the simplest matching algorithm and read summaries.

**Key ideas:** DNA alphabet and string operations; reverse complements; sequencing and base calling; FASTA and FASTQ; Phred scores; per-position quality and GC; exact matching; artificial and file-based reads.

### Problem 1.1: Work with DNA as a string

Use `TACGGTACA` to retrieve individual bases, a prefix, a suffix and a substring. Join two fragments and check for a motif.

**Script:** [01_string_basics.py](01-dna-sequencing-strings-and-matching/01_string_basics.py)

Run: `python3 01-dna-sequencing-strings-and-matching/01_string_basics.py`

**How it works:** Python positions begin at zero. A slice excludes its right endpoint. A prefix starts at the first base; a suffix ends at the last base.

**Expected output:**

```text
Length: 9
First and last: T A
Prefix: TAC
Suffix: ACA
Substring: CGGT
Join: TACGGTACA
Contains GGT: True
```

### Problem 1.2: Compare prefixes and reverse-complement DNA

Find the common prefix of `CGTAC` and `CGTAG`. Reverse-complement `TACGN`.

**Script:** [02_dna_string_functions.py](01-dna-sequencing-strings-and-matching/02_dna_string_functions.py)

Run: `python3 01-dna-sequencing-strings-and-matching/02_dna_string_functions.py`

**How it works:** Compare one base at a time until the strings differ. Complement the bases before reversing to obtain the opposite strand in its 5-prime to 3-prime orientation.

**Expected output:**

```text
Common prefix: CGTA
Reverse complement: NCGTA
```

### Problem 1.3: Read a reference FASTA file

Read the locally generated synthetic reference file and report each identifier, sequence length and nucleotide counts.

**Script:** [03_parse_fasta.py](01-dna-sequencing-strings-and-matching/03_parse_fasta.py)

Run: `python3 01-dna-sequencing-strings-and-matching/03_parse_fasta.py`

**How it works:** Read line by line, joining sequence lines belonging to the same header. Keep separate records separate, so searches cannot cross a chromosome boundary.

**Expected output:**

```text
toy_ref_A 25 {'A': 5, 'C': 5, 'G': 7, 'T': 8}
toy_ref_B 12 {'A': 3, 'C': 3, 'G': 3, 'T': 3}
```

### Problem 1.4: Interpret base quality scores

Convert quality characters `I5!` using Phred+33 and calculate their estimated error probabilities.

**Script:** [04_phred_quality.py](01-dna-sequencing-strings-and-matching/04_phred_quality.py)

Run: `python3 01-dna-sequencing-strings-and-matching/04_phred_quality.py`

**How it works:** Q = -10 log10(p), so p = 10^(-Q/10). ASCII decoding uses ord(character) - 33. A large quality means a smaller estimated probability of error, not certainty.

**Expected output:**

```text
I: Q=40, error probability=0.0001
5: Q=20, error probability=0.01
!: Q=0, error probability=1
```

### Problem 1.5: Parse sequencing reads

Read the locally generated synthetic FASTQ file and display read names, sequences and decoded quality values.

**Script:** [05_read_fastq.py](01-dna-sequencing-strings-and-matching/05_read_fastq.py)

Run: `python3 01-dna-sequencing-strings-and-matching/05_read_fastq.py`

**How it works:** A conventional unwrapped FASTQ record has a header, sequence, separator and quality string. The sequence and quality lengths must agree. This parser handles four-line records, not wrapped FASTQ.

**Expected output:**

```text
read_01 TACGTG [40, 40, 40, 40, 40, 40]
read_02 GCTAGC [40, 40, 40, 20, 20, 20]
read_03 TACGA [40, 40, 20, 0, 0]
read_04 TTTTTT [20, 20, 20, 20, 20, 20]
```

### Problem 1.6: Summarize sequencing reads by position

Compute a histogram of quality scores, mean quality and GC fraction at every read position.

**Script:** [06_read_quality_by_position.py](01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py)

Run: `python3 01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py`

**How it works:** Read lengths may differ, so use the number of reads covering each position as the denominator. The GC fraction here counts all observed bases in its denominator, including N. Mean Phred quality is not the mean error probability.

**Expected output:**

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

### Problem 1.7: Find exact pattern matches

Find every occurrence of `TGT` in `TGTGTACGTGT`, including overlapping occurrences. Count the alignments and character comparisons.

**Script:** [07_naive_exact_matching.py](01-dna-sequencing-strings-and-matching/07_naive_exact_matching.py)

Run: `python3 01-dna-sequencing-strings-and-matching/07_naive_exact_matching.py`

**How it works:** Move the pattern one position at a time, stop checking a candidate when the first mismatch occurs, and keep full matches. The worst-case number of character comparisons is proportional to pattern length times text length.

**Expected output:**

```text
Matches: [0, 2, 8]
Alignments: 9 Comparisons: 16
```

### Problem 1.8: Simulate reads and align them exactly

Generate short reads from a toy genome with a fixed random seed, add possible substitutions, then compare exact matching success.

**Script:** [08_simulated_reads.py](01-dna-sequencing-strings-and-matching/08_simulated_reads.py)

Run: `python3 01-dna-sequencing-strings-and-matching/08_simulated_reads.py`

**How it works:** Synthetic reads allow the true origin to be known. A read with an error may fail to match its source; a repeated sequence may match several locations.

**Expected output:**

```text
Error rate 0.0: true position recovered for 12/12 reads
Error rate 0.15: true position recovered for 3/12 reads
```

### Problem 1.9: Search a reference for FASTQ reads

Match each toy FASTQ read against the locally generated FASTA reference in both orientations.

**Script:** [09_match_fastq_reads.py](01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py)

Run: `python3 01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py`

**How it works:** Search the original read and its reverse complement, and report all possible positions. This is exact matching, not a production aligner. Palindromic reads can be reported on both strands.

**Expected output:**

```text
read_01 [('toy_ref_A', '+', 0)]
read_02 [('toy_ref_A', '+', 5), ('toy_ref_A', '-', 5)]
read_03 [('toy_ref_A', '+', 12), ('toy_ref_B', '+', 7)]
read_04 no exact match
```

## 2. Preprocessing, indexing and approximate matching

A naive matcher examines each candidate position. Boyer–Moore compares characters from right to left and uses mismatch information to skip unnecessary alignments. Preprocessing stores information about the pattern or reference so repeated queries can be cheaper. A k-mer index records where fixed-length words occur; sorted arrays and dictionaries provide different ways to retrieve those positions. Real genomic indexes also use compact structures; the exercises here focus on transparent, small-scale indexes. Repetitive elements can make seed hits numerous. Approximate matching allows substitutions; the pigeonhole principle supports a seed-and-verify strategy when the mismatch budget is known. Insertions and deletions require other methods.

**Key ideas:** bad-character and good-suffix rules; preprocessing costs; hash and ordered indexes; spaced seeds; Hamming distance; the pigeonhole principle. The simple good-suffix preprocessing here prioritizes readability over efficiency.

### Problem 2.1: Implement the bad-character rule

Search for `GATC` in `TGGATCGATCT` by comparing from the right.

**Script:** [01_bad_character_rule.py](02-preprocessing-indexing-and-approximate-matching/01_bad_character_rule.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/01_bad_character_rule.py`

**How it works:** When a mismatch occurs, shift so that the mismatching text character aligns with its rightmost occurrence in the pattern, or move one step if that occurrence is too far right. This is a simplified Boyer–Moore variant, not the full two-rule algorithm.

**Expected output:**

```text
Matches, alignments, comparisons: ([2, 6], 5, 11)
```

### Problem 2.2: Combine bad-character and good-suffix shifts

Implement a small Boyer–Moore search and compare its output with the naive method for a repeated motif.

**Script:** [02_boyer_moore.py](02-preprocessing-indexing-and-approximate-matching/02_boyer_moore.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/02_boyer_moore.py`

**How it works:** The good-suffix rule keeps a shift consistent with the already matched suffix and the known mismatch. Precompute safe shifts by direct comparisons for clarity; this educational implementation uses slower preprocessing than optimized Boyer–Moore. Use the larger of the two safe shifts.

**Expected output:**

```text
Matches, alignments, comparisons: ([2, 5, 12], 6, 21)
```

### Problem 2.3: Measure matching work

Compare naive, bad-character and two-rule Boyer–Moore searches on the same synthetic text.

**Script:** [03_compare_search_algorithms.py](02-preprocessing-indexing-and-approximate-matching/03_compare_search_algorithms.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/03_compare_search_algorithms.py`

**How it works:** Count alignments and individual character comparisons, excluding preprocessing. Equal positions are a correctness check; work counts vary with sequence composition and pattern.

**Expected output:**

```text
Naive [35, 38, 63] alignments: 64 comparisons: 79
Bad character [35, 38, 63] alignments: 24 comparisons: 39
Boyer-Moore [35, 38, 63] alignments: 21 comparisons: 36
```

### Problem 2.4: Build a dictionary-based k-mer index

Index all 3-mers in `GATGATCGAT` and retrieve the positions of `GAT`.

**Script:** [04_kmer_hash_index.py](02-preprocessing-indexing-and-approximate-matching/04_kmer_hash_index.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/04_kmer_hash_index.py`

**How it works:** Preprocess the text once: each k-mer maps to all its starting offsets. Dictionary lookup is fast on average but storing the index requires memory. Repeated k-mers have several offsets.

**Expected output:**

```text
Index: {'ATC': [4], 'ATG': [1], 'CGA': [6], 'GAT': [0, 3, 7], 'TCG': [5], 'TGA': [2]}
GAT offsets: [0, 3, 7]
```

### Problem 2.5: Search an ordered k-mer index

Construct sorted (k-mer, position) pairs and retrieve the offsets of a chosen 3-mer using binary search.

**Script:** [05_sorted_kmer_index.py](02-preprocessing-indexing-and-approximate-matching/05_sorted_kmer_index.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/05_sorted_kmer_index.py`

**How it works:** Grouping with a hash table is one option; sorting makes binary search possible. After finding the left boundary, collect all consecutive pairs with that key.

**Expected output:**

```text
Sorted index: [('ATC', 4), ('ATG', 1), ('CGA', 6), ('GAT', 0), ('GAT', 3), ('GAT', 7), ('TCG', 5), ('TGA', 2)]
GAT offsets: [0, 3, 7]
```

### Problem 2.6: Verify an indexed seed match

Find `GATCG` in `GATGATCGATCG` using its first three bases as a seed.

**Script:** [06_indexed_exact_matching.py](02-preprocessing-indexing-and-approximate-matching/06_indexed_exact_matching.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/06_indexed_exact_matching.py`

**How it works:** A seed hit is only a candidate. Check the complete pattern at each candidate position; otherwise a matching prefix could cause a false hit.

**Expected output:**

```text
Exact matches: [3, 7]
```

### Problem 2.7: Explore a spaced seed

Create an index that samples positions 0, 2 and 4 from a five-base window. Query the seed from `ACGTA`.

**Script:** [07_spaced_seed_index.py](02-preprocessing-indexing-and-approximate-matching/07_spaced_seed_index.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/07_spaced_seed_index.py`

**How it works:** A spaced seed uses selected positions rather than a contiguous substring. Its candidates are not guaranteed full matches; it illustrates a variation on ordinary k-mer indexing.

**Expected output:**

```text
Seed: AGA
Candidates: [0, 9]
```

### Problem 2.8: Count substitutions

Calculate Hamming distance between `TCGATA` and `TCCACA`, and find windows within one mismatch of `GCTA`.

**Script:** [08_hamming_distance.py](02-preprocessing-indexing-and-approximate-matching/08_hamming_distance.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/08_hamming_distance.py`

**How it works:** Hamming distance counts unequal positions between equal-length strings. It cannot model insertions or deletions.

**Expected output:**

```text
Distance: 2
Approximate hits: [0, 4, 9]
```

### Problem 2.9: Find approximate matches using exact seeds

Find matches of `GCTACG` with at most two substitutions in `GCTTCGTTGCTACA`. Compare with a full scan.

**Script:** [09_pigeonhole_matching.py](02-preprocessing-indexing-and-approximate-matching/09_pigeonhole_matching.py)

Run: `python3 02-preprocessing-indexing-and-approximate-matching/09_pigeonhole_matching.py`

**How it works:** For at most d substitutions, split the pattern into d+1 nonempty blocks: at least one block must match exactly. Convert seed positions back into candidate starts, reject out-of-bounds windows, verify Hamming distance and remove duplicate hits.

**Expected output:**

```text
Verified hits: [0, 8]
```

## 3. Edit distance, alignment and overlaps

Edit distance counts the minimum insertions, deletions and substitutions needed to transform one sequence into another. Dynamic programming reuses optimal costs for shorter prefixes rather than enumerating edit histories. Global alignment compares full strings; local alignment searches for similar regions. Approximate substring matching allows a reference prefix or suffix to remain outside the alignment. For assembly, a suffix of one read that resembles the prefix of another provides evidence of shared origin. Higher read coverage generally provides more opportunity for overlaps; errors and genetic variation may make overlaps imperfect. Overlap graphs encode candidate relationships, not established genomic adjacency.

**Key ideas:** dynamic programming, edit distance, alignment scoring, coverage, suffix-prefix matching, directed overlap graphs.

### Problem 3.1: Compute edit distance with dynamic programming

Build the edit-distance matrix for `GATCA` and `GTCCA`, with unit cost for insertions, deletions and substitutions.

**Script:** [01_edit_distance.py](03-edit-distance-alignment-and-overlaps/01_edit_distance.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/01_edit_distance.py`

**How it works:** Cell D[i][j] is the smallest edit cost between the first i and j characters. The first row and column represent editing an empty string. Fill the matrix using the minimum of the three possible operations. The final cell gives the distance.

**Expected output:**

```text
[0, 1, 2, 3, 4, 5]
[1, 0, 1, 2, 3, 4]
[2, 1, 1, 2, 3, 3]
[3, 2, 1, 2, 3, 4]
[4, 3, 2, 1, 2, 3]
[5, 4, 3, 2, 2, 2]
Edit distance: 2
```

### Problem 3.2: Recover an edit alignment

Recover one optimal alignment of `ACGTCA` and `ACTCA` using the edit matrix.

**Script:** [02_edit_distance_traceback.py](03-edit-distance-alignment-and-overlaps/02_edit_distance_traceback.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/02_edit_distance_traceback.py`

**How it works:** Starting in the bottom-right cell, choose an operation that achieves the current minimum and trace backwards. A dash represents a gap. There may be several equally optimal alignments.

**Expected output:**

```text
ACGTCA
AC-TCA
Cost: 1
```

### Problem 3.3: Match a pattern with gaps allowed

Find the minimum edit cost of matching `GACTA` to any substring of `TTGACCTAAG`.

**Script:** [03_approximate_substring_edit.py](03-edit-distance-alignment-and-overlaps/03_approximate_substring_edit.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/03_approximate_substring_edit.py`

**How it works:** Unlike full-string edit distance, initialize the top row to zero so any reference prefix may be skipped without penalty. The smallest value in the final row gives the best substring cost; the column gives the exclusive end coordinate, not necessarily the start.

**Expected output:**

```text
Minimum edit cost: 1
Exclusive end offsets: [8]
```

### Problem 3.4: Use biological mismatch penalties

Compare `ACTG` with `AGTG`, `GCTG` and `ATG` using transition cost 2, transversion cost 4 and gap cost 5.

**Script:** [04_weighted_global_alignment.py](03-edit-distance-alignment-and-overlaps/04_weighted_global_alignment.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/04_weighted_global_alignment.py`

**How it works:** A transition exchanges two purines (A/G) or two pyrimidines (C/T). A transversion exchanges bases from different groups. This global alignment minimizes total penalty over both complete sequences. These costs are illustrative, not estimated from a real dataset.

**Expected output:**

```text
ACTG AGTG cost: 4
ACTG GCTG cost: 2
ACTG ATG cost: 5
```

### Problem 3.5: Find a high-scoring local match

Find an optimal local alignment between `TTACGTC` and `GGACGTAA` with match reward 2, mismatch penalty 1 and gap penalty 2.

**Script:** [05_local_alignment.py](03-edit-distance-alignment-and-overlaps/05_local_alignment.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/05_local_alignment.py`

**How it works:** Local alignment seeks matching regions rather than forcing alignment of both complete strings. The score matrix is allowed to restart at zero (Smith–Waterman). Trace back from the maximum until reaching zero. This is a supplementary implementation of the local alignment concept.

**Expected output:**

```text
Score: 8
ACGT
ACGT
Half-open intervals: (2, 6) (2, 6)
```

### Problem 3.6: Calculate sequencing coverage

For a synthetic ten-base genome, place reads of lengths 4, 5 and 3 at offsets 0, 2 and 7. Compute per-base and average depth.

**Script:** [06_coverage.py](03-edit-distance-alignment-and-overlaps/06_coverage.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/06_coverage.py`

**How it works:** Depth is the number of reads covering a base. Average depth is the total number of aligned bases divided by reference length. Here origins are known, so the exercise does not solve the mapping problem.

**Expected output:**

```text
Depth: [1, 1, 2, 2, 1, 1, 1, 1, 1, 1]
Mean coverage: 1.2
```

### Problem 3.7: Measure a suffix-prefix overlap

Find the longest overlap from `TTCGAT` to `GATACC`, then reverse the direction.

**Script:** [07_pairwise_overlap.py](03-edit-distance-alignment-and-overlaps/07_pairwise_overlap.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/07_pairwise_overlap.py`

**How it works:** Compare the end of the first read with the beginning of the second, starting with the largest possible overlap. This is directional and assumes exact matches.

**Expected output:**

```text
A -> B: 3
B -> A: 0
Merged: TTCGATACC
```

### Problem 3.8: Build a directed overlap graph

Compare all ordered pairs of four synthetic reads and retain edges with overlaps of at least three bases.

**Script:** [08_overlap_graph.py](03-edit-distance-alignment-and-overlaps/08_overlap_graph.py)

Run: `python3 03-edit-distance-alignment-and-overlaps/08_overlap_graph.py`

**How it works:** Treat reads as nodes and suffix-prefix overlaps as directed weighted edges. Keep read IDs distinct, even if their sequences are identical. Brute-force comparison is suitable only for small examples.

**Expected output:**

```text
Read 0: TTCGAT
Read 1: GATACC
Read 2: ACCGTA
Read 3: GTATTT
0 -> 1: 3 bases
1 -> 2: 3 bases
2 -> 3: 3 bases
```

## 4. Algorithms for genome assembly

The shortest common superstring is one mathematical model of assembly: find a short sequence containing each read. Exhaustive enumeration becomes infeasible for many reads, and greedy merging sacrifices optimality for speed. Repeats may collapse even in a mathematically optimal superstring. De Bruijn graphs represent overlapping k-mers with directed edges; an Eulerian trail can spell a sequence under ideal assumptions. Different valid trails, uneven coverage, errors and repeats can create ambiguity. Practical assemblers use graph simplification, error handling and other evidence; longer reads can bridge repeats, but the toy algorithms here do not model production assembly.

**Key ideas:** exhaustive and greedy superstrings; repeat ambiguity; de Bruijn graphs; Eulerian trails; limitations of idealized assembly; longer reads and practical assemblers.

### Problem 4.1: Search for a shortest common superstring

Find one shortest string containing `TTCGA`, `CGATT`, `ATTGC` and `CGA` as substrings.

**Script:** [01_shortest_superstring.py](04-genome-assembly/01_shortest_superstring.py)

Run: `python3 04-genome-assembly/01_shortest_superstring.py`

**How it works:** Remove duplicate and contained strings, try every ordering of the remaining reads and merge by maximum suffix-prefix overlaps. Choose the shortest result. The search grows factorially; this demo deliberately limits the number of distinct noncontained reads.

**Expected output:**

```text
Superstring: TTCGATTGC
Length: 9
```

### Problem 4.2: Merge reads greedily

Repeatedly merge the pair with the largest overlap. Compare the resulting length with the exact method for a tiny synthetic read set.

**Script:** [02_greedy_superstring.py](04-genome-assembly/02_greedy_superstring.py)

Run: `python3 04-genome-assembly/02_greedy_superstring.py`

**How it works:** The greedy approach makes a locally attractive choice at each step. It is faster than enumerating permutations but is not guaranteed to find the shortest solution. When no positive overlaps remain, this toy algorithm concatenates the remaining strings; that does not prove they are adjacent in a genome.

**Expected output:**

```text
Greedy: TTCGATTGC 9
Exact: TTCGATTGC 9
```

### Problem 4.3: Explore why repeats complicate assembly

Compare the 3-mer counts of `ACACAC` and `ACACACAC`. Observe what information is lost if only distinct k-mers are retained.

**Script:** [03_repeat_ambiguity.py](04-genome-assembly/03_repeat_ambiguity.py)

Run: `python3 04-genome-assembly/03_repeat_ambiguity.py`

**How it works:** A distinct k-mer set can hide repeat multiplicity; short reads may not establish repeat copy number or order. Even counts are affected by coverage, and do not alone establish genomic copy number.

**Expected output:**

```text
First counts: {'ACA': 2, 'CAC': 2}
Second counts: {'ACA': 3, 'CAC': 3}
Same distinct k-mers: True
```

### Problem 4.4: Build a de Bruijn multigraph

Split `TACGACGTT` into 3-mers and build edges between each k-mer prefix and suffix.

**Script:** [04_debruijn_graph.py](04-genome-assembly/04_debruijn_graph.py)

Run: `python3 04-genome-assembly/04_debruijn_graph.py`

**How it works:** Each k-mer occurrence contributes one directed edge from its first k-1 characters to its last k-1 characters. Repeated edges must remain separate or carry multiplicities. This is the idealized graph built from one sequence.

**Expected output:**

```text
Nodes: ['AC', 'CG', 'GA', 'GT', 'TA', 'TT']
AC -> CG: 2
CG -> GA: 1
CG -> GT: 1
GA -> AC: 1
GT -> TT: 1
TA -> AC: 1
```

### Problem 4.5: Reconstruct a string using an Eulerian walk

Use the complete multiset of 3-mers from `TACGACGTT` and traverse each graph edge once.

**Script:** [05_eulerian_walk.py](04-genome-assembly/05_eulerian_walk.py)

Run: `python3 04-genome-assembly/05_eulerian_walk.py`

**How it works:** An Eulerian trail uses every edge exactly once, including parallel edges. Check degree balance and verify all edges were traversed. Hierholzer-style traversal gives one possible reconstruction, not proof of a unique genome. This is a supplementary implementation.

**Expected output:**

```text
Walk: TA -> AC -> CG -> GA -> AC -> CG -> GT -> TT
Reconstruction: TACGACGTT
```

### Problem 4.6: Compare alternative assemblies

Show that `ACAGACA` and `AGACACA` have the same multiset of 2-mers.

**Script:** [06_ambiguous_reconstruction.py](04-genome-assembly/06_ambiguous_reconstruction.py)

Run: `python3 04-genome-assembly/06_ambiguous_reconstruction.py`

**How it works:** Even with complete k-mer counts, different strings may produce the same graph. The Eulerian model therefore does not guarantee the original order. Longer reads that span repetitive regions can provide extra evidence.

**Expected output:**

```text
Assembly A: ACAGACA
Assembly B: AGACACA
Same 2-mer multiset: True
Same 4-mer multiset: False
```

## Working with your own data

The small synthetic fixtures generated by `python3 generate_demo_data.py` are intended for manual checking and are not tracked by Git. No downloaded course datasets or assembled genomes are distributed. File-based scripts also accept user-supplied files:

```bash
python3 01-dna-sequencing-strings-and-matching/03_parse_fasta.py /path/to/reference.fasta
python3 01-dna-sequencing-strings-and-matching/05_read_fastq.py /path/to/reads.fastq
python3 01-dna-sequencing-strings-and-matching/06_read_quality_by_position.py /path/to/reads.fastq
python3 01-dna-sequencing-strings-and-matching/09_match_fastq_reads.py /path/to/reference.fasta /path/to/reads.fastq
```

For larger public data, obtain the original files from an appropriate repository such as [NCBI](https://www.ncbi.nlm.nih.gov/) and check data-use terms. Keep separate FASTA records separate, and do not submit or publish identifiable or restricted human sequence data. These parsers are intentionally small educational examples (four-line uncompressed FASTQ; ordinary text FASTA). They are not replacements for validated genomic I/O libraries.

## Verification and limitations

All 32 numbered demonstrations were rerun with Python 3 during preparation of this public version, and the example outputs above were checked against their actual output. The [test script](tests/test_algorithms.py) runs the demonstrations and checks selected algorithmic and input-parsing cases against simple reference calculations. These are small educational tests, not a performance benchmark or validation on real sequencing data. Sequence comparisons are literal; ambiguous bases are not wildcards. The reverse-complement helper supports A, C, G, T and N. Dynamic-programming matrices use quadratic space, exhaustive superstring enumeration is capped at eight reads, and the graph exercises assume exact error-free input unless stated otherwise.

## Completed coursework overview

The four programming assignments provided practice with progressively more complex DNA sequence-analysis tasks. The assessment work is kept privately; this overview describes the methods without reproducing assignment prompts, solutions, exact assessment inputs or numerical answers.

| Area | Skills practised |
|---|---|
| Sequence matching and read quality | FASTA/FASTQ parsing, reverse complements, exact matching, substitution-limited searches and Phred quality summaries |
| Search preprocessing and indexes | Comparing search operations, Boyer–Moore, contiguous and spaced seeds, candidate verification and duplicate removal |
| Alignment and read overlaps | Dynamic programming, edit distance, directional overlaps and indexed overlap graphs |
| Genome assembly | Exhaustive and greedy superstring methods, repeat ambiguity, assembly validation and nucleotide composition |

The public scripts above are separate supplementary examples using artificial inputs. They illustrate the methods, not the graded assignment implementations. The educational algorithms are not production-grade read aligners or genome assemblers.

## Repository layout

```text
algorithms-for-dna-sequencing/
├── README.md
├── .gitignore
├── generate_demo_data.py
├── 01-dna-sequencing-strings-and-matching/          # 9 practice scripts
├── 02-preprocessing-indexing-and-approximate-matching/ # 9 practice scripts
├── 03-edit-distance-alignment-and-overlaps/         # 8 practice scripts
├── 04-genome-assembly/                              # 6 practice scripts
```

## Learning outcomes

After completing these practice exercises, a learner should be able to:

- Parse FASTA and unwrapped FASTQ, interpret quality scores and summarize reads.
- Implement and compare basic exact string-matching algorithms.
- Build k-mer indexes and verify approximate matches under a substitution budget.
- Use dynamic programming for edit distance and alignment.
- Compute read coverage and directional overlaps and construct overlap graphs.
- Explain and implement small-scale superstring and de Bruijn graph approaches to assembly, including their limitations.

## References and academic integrity

The course and teaching material are credited to Ben Langmead and Jacob Pritt, Johns Hopkins University, through Coursera. This collection contains newly written AI-assisted practice exercises and implementations inspired by the course topics, with deliberately different toy examples. It is neither an official course repository nor a submission of graded work. No lecture slides, subtitle files, assessment questions, graded assignment implementations or answers, course datasets, assembled assessment genomes, instructor-supplied modules or copied notebooks are included. The instructors' source materials remain with their respective rights holders. Do not publish your assessed solutions or restricted materials without permission. If you adapt any third-party code later, retain attribution and comply with its license.

- [Algorithms for DNA Sequencing — Coursera](https://www.coursera.org/learn/dna-sequencing)
- [Ben Langmead and Jacob Pritt's practical notebooks](https://github.com/BenLangmead/ads1-notebooks/tree/master) — primary practical topic reference; notebooks are not redistributed here.
- [Python documentation](https://docs.python.org/3/)
- [NCBI](https://www.ncbi.nlm.nih.gov/)
- [Coursera Terms of Use and Honor Code](https://www.coursera.org/about/terms)
