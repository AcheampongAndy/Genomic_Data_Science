# Section 4: Algorithms for genome assembly

[Return to course overview](../README.md)

## Conceptual overview

Genome assembly combines overlapping reads to infer longer sequences. The shortest common superstring formulation is mathematically intuitive but cannot in general be solved efficiently by exhaustive search. Greedy merging provides a heuristic alternative. The third assembly principle concerns repeats: repeated sequence can make different genomes compatible with the same observations, even when reads are accurate.

The de Bruijn graph formulation represents k-mers by directed edges between shorter contexts. In an ideal complete multiset of error-free k-mers, an Eulerian trail yields a compatible sequence. Real read data differ from this ideal through uneven coverage, sequencing error, diploidy and structural variation. Longer reads and paired-end or other linkage information may bridge repeats, while production assemblers incorporate error correction, graph simplification and validation. These laboratories establish the mathematical concepts rather than replace production software.

## Section learning outcomes

- Explain exhaustive and greedy superstring methods and their trade-offs.
- Quantify information loss caused by repeats and distinct k-mer sets.
- Construct de Bruijn multigraphs and determine Eulerian feasibility.
- Explain why reconstruction may remain nonunique despite exact k-mer counts.

## Computational laboratories

### Laboratory 4.1: Exhaustive shortest common superstring

**Objective.** Find one shortest string containing `TTCGA`, `CGATT`, `ATTGC` and `CGA` as substrings.

**Conceptual foundations**

The shortest common superstring (SCS) problem seeks a minimum-length string containing every input read as a substring. It is computationally hard in general. For tiny sets, remove duplicate and contained reads, enumerate all permutations and merge consecutive strings using maximum suffix–prefix overlap. For r remaining reads there are $r!$ orderings; the implementation caps r at eight.

**Worked methodology**

The input is `TTCGA`, `CGATT`, `ATTGC` and `CGA`. The last string is contained in the first two, so removing it does not alter the feasible solutions. One ordering is `TTCGA → CGATT → ATTGC`. The first merge uses the overlap `CGA` (length three), giving `TTCGATT`. The second uses `ATT` (length three), yielding `TTCGATTGC`. The resulting length is $5+5+5-3-3=9$.

**Implementation:** [01_shortest_superstring.py](01_shortest_superstring.py)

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

**Implementation:** [02_greedy_superstring.py](02_greedy_superstring.py)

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

**Implementation:** [03_repeat_ambiguity.py](03_repeat_ambiguity.py)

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

**Implementation:** [04_debruijn_graph.py](04_debruijn_graph.py)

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

**Implementation:** [05_eulerian_walk.py](05_eulerian_walk.py)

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

**Implementation:** [06_ambiguous_reconstruction.py](06_ambiguous_reconstruction.py)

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

