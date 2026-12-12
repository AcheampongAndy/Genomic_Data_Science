# Section 2: Preprocessing, indexing and approximate matching

[Return to course overview](../README.md)

## Conceptual overview

Repeatedly scanning a long reference is inefficient when millions of reads must be aligned. Preprocessing reorganises information before searching. Boyer–Moore preprocesses the pattern to derive safe shifts; reference indexes preprocess the text to retrieve candidate positions efficiently. These strategies involve different trade-offs in memory, construction cost and query time. Sorted indexes, hash tables and spaced seeds provide accessible examples of this idea. Research-scale genome indexes may also use compressed representations, such as the Burrows–Wheeler transform and FM-index; their implementation lies outside these introductory laboratories.

Repetitive elements produce many plausible seed hits. Candidate generation must therefore be separated from full verification. For substitution-only matching, Hamming distance provides a natural cost, and the pigeonhole principle guarantees that at least one disjoint block survives within a fixed mismatch budget. The next section extends this model to insertions and deletions.

## Section learning outcomes

- Derive safe bad-character and good-suffix shifts.
- Compare search work with consistent counters.
- Build and query contiguous and spaced-seed indexes.
- Prove and implement the substitution-only pigeonhole guarantee.

## Computational laboratories

### Laboratory 2.1: Boyer–Moore bad-character rule

**Objective.** Search for `GATC` in `TGGATCGATCT` by comparing from the right.

**Conceptual foundations**

The bad-character rule skips alignments that cannot match. Compare the pattern from right to left. At mismatch index $j$, let $c=T_{s+j}$ be the conflicting text character and $L(c)$ its rightmost position in the pattern, or $-1$ if absent. A conservative safe shift is

$$\Delta_{BC}=\max(1,j-L(c)).$$

This implementation uses a single rightmost-occurrence table rather than an extended table indexed by mismatch position.

**Worked methodology**

With pattern `GATC` and text `TGGATCGATCT`, the first alignment compares pattern C against text A at index 3. A occurs at pattern index 1, so the algorithm shifts by $3-1=2$, reaching the occurrence at offset 2. After a full match it shifts by one, retaining overlapping matches. The table is constructed once using a dictionary comprehension.

**Implementation:** [01_bad_character_rule.py](01_bad_character_rule.py)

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

**Implementation:** [02_boyer_moore.py](02_boyer_moore.py)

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

**Implementation:** [03_compare_search_algorithms.py](03_compare_search_algorithms.py)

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

**Implementation:** [04_kmer_hash_index.py](04_kmer_hash_index.py)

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

**Implementation:** [05_sorted_kmer_index.py](05_sorted_kmer_index.py)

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

**Implementation:** [06_indexed_exact_matching.py](06_indexed_exact_matching.py)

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

**Implementation:** [07_spaced_seed_index.py](07_spaced_seed_index.py)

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

**Implementation:** [08_hamming_distance.py](08_hamming_distance.py)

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

**Implementation:** [09_pigeonhole_matching.py](09_pigeonhole_matching.py)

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

