# Section 3: Edit distance, alignment and overlaps

[Return to course overview](../README.md)

## Conceptual overview

Sequencing reads may differ from a reference through substitutions, insertions or deletions. Hamming distance cannot model changes in length; dynamic programming provides a systematic way to optimise an edit or alignment objective across prefix pairs. Global alignment accounts for complete input strings, approximate substring matching allows free reference flanks, and local alignment identifies a high-scoring region of similarity. The initialisation, recurrence, optimisation direction and traceback conditions determine the biological question answered by each method.

Assembly introduces a different task: comparing reads with one another when no reference is assumed. Coverage matters because reads must represent the target sequence adequately, while directional overlaps provide possible adjacency information. The first assembly principles emphasise sufficient coverage and sufficient overlap; neither alone guarantees reconstruction. The laboratories here use explicit placements and error-free overlaps to isolate these ideas.

## Section learning outcomes

- Construct edit-distance matrices and recover optimal alignments.
- Distinguish global, local and approximate substring objectives.
- Compute coverage depth and distinguish it from breadth.
- Construct directional weighted overlap graphs.

## Computational laboratories

### Laboratory 3.1: Dynamic programming for edit distance

**Objective.** Build the edit-distance matrix for `GATCA` and `GTCCA`, with unit cost for insertions, deletions and substitutions.

**Conceptual foundations**

Levenshtein edit distance is the minimum number of substitutions, insertions and deletions required to transform one string into another. Let $D_{ij}$ represent the edit distance between prefixes $X[:i]$ and $Y[:j]$. Initialise $D_{i0}=i$ and $D_{0j}=j$. Then compute

$$D_{ij}=\min\{D_{i-1,j}+1,\ D_{i,j-1}+1,\ D_{i-1,j-1}+\mathbf{1}(X_{i-1}\ne Y_{j-1})\}.$$

The three candidates correspond to deleting, inserting or aligning a character (match or substitution).

**Worked methodology**

For `GATCA` and `GTCCA`, start at the empty-prefix cell D[0][0]=0. At D[1][1], G matches G, so the diagonal contribution is zero and the minimum is zero. At D[2][2], A differs from T; the diagonal contribution is $0+1=1$, while insertion and deletion cost more. Fill successive rows using previously computed cells. The final cell compares the complete strings.

**Implementation:** [01_edit_distance.py](01_edit_distance.py)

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

**Implementation:** [02_edit_distance_traceback.py](02_edit_distance_traceback.py)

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

**Implementation:** [03_approximate_substring_edit.py](03_approximate_substring_edit.py)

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

**Implementation:** [04_weighted_global_alignment.py](04_weighted_global_alignment.py)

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

**Implementation:** [05_local_alignment.py](05_local_alignment.py)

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

**Implementation:** [06_coverage.py](06_coverage.py)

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

**Implementation:** [07_pairwise_overlap.py](07_pairwise_overlap.py)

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

**Implementation:** [08_overlap_graph.py](08_overlap_graph.py)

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

