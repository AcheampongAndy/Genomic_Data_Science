# Section 3: Data Structures

Representation of biological records

[Return to the complete tutorial](../README.md)

**Learning objectives:** Select lists, tuples, sets or dictionaries according to ordering, mutability, uniqueness and lookup requirements.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 3.1: Store and update gene information using a list

**Objective.** Store a gene name and three example measurements in a list. Retrieve the name, last value and measurements, then change the name.

**Conceptual foundations and methodology.** Lists are ordered, mutable collections. Indexing selects an element, slicing selects a range and assignment replaces an element. A mixed list can store a label and measurements, although named fields or a structured table are preferable when a larger analysis depends on clearly defined columns.

**Implementation:** [01_gene_data_list.py](01_gene_data_list.py)

```python
"""Store and update gene information using a list."""

gene_data = ["GENE1", 0.02, 0.001, 0.05]

print(gene_data[0])      # Gene name
print(gene_data[-1])     # Last measurement
print(gene_data[1:])     # All measurements

gene_data[0] = "GENE2"  # Update the gene name
print(gene_data)
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/01_gene_data_list.py
```

**Example output**

```text
GENE1
0.05
[0.02, 0.001, 0.05]
['GENE2', 0.02, 0.001, 0.05]
```

**Independent exercise.** Create a record with a gene label and four measurements; calculate their arithmetic mean without including the label.

### Laboratory 3.2: Add, remove and count items in a list

**Objective.** Start with sample names S1 and S2. Add three samples, remove the last and first entries, count S2 and reverse the remaining list.

**Conceptual foundations and methodology.** `append()` adds one object, whereas `extend()` adds each element of an iterable. `pop()` removes and returns an element; `del` removes by position. `count()` counts equal elements and `reverse()` reverses the list in place.

**Implementation:** [02_list_operations.py](02_list_operations.py)

```python
"""Add, remove and count items in a list."""

samples = ["S1", "S2"]
samples.append("S3")
samples.extend(["S4", "S5"])
print(samples)

removed = samples.pop() # Remove the last item
print(removed)
del samples[0]          # Delete the first item
print(samples.count("S2"))
print(len(samples))

samples.reverse()
print(samples)
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/02_list_operations.py
```

**Example output**

```text
['S1', 'S2', 'S3', 'S4', 'S5']
S5
1
3
['S4', 'S3', 'S2']
```

**Independent exercise.** Add a duplicate sample identifier and identify how many times it occurs before removing it.

### Laboratory 3.3: Copy, concatenate and replace list elements

**Objective.** Copy the list A, C, G, T. Replace the first two elements of the copy with N, append N to a new list, and clear the copy without changing the original.

**Conceptual foundations and methodology.** A slice such as `bases[:]` creates a shallow copy. Assigning to a slice may change the length of a list, as replacing two elements with one does here. Concatenation creates a new list. A shallow copy is sufficient for immutable strings, but nested mutable objects may still be shared.

**Implementation:** [03_copy_lists.py](03_copy_lists.py)

```python
"""Copy, concatenate and replace list elements."""

bases = ["A", "C", "G", "T"]
copy_bases = bases[:]
copy_bases[0:2] = ["N"]
print(bases)       # Original stays unchanged
print(copy_bases)  # ['N', 'G', 'T']
print(bases + ["N"])
copy_bases[:] = []
print(copy_bases)  # []
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/03_copy_lists.py
```

**Example output**

```text
['A', 'C', 'G', 'T']
['N', 'G', 'T']
['A', 'C', 'G', 'T', 'N']
[]
```

**Independent exercise.** Compare `copy_bases = bases` with `copy_bases = bases[:]` and observe how changing the copy affects the original.

### Laboratory 3.4: Sort sequence lengths

**Objective.** Sort the sequence lengths 300, 120, 450 and 200. Compare sorting a copy with sorting the original list.

**Conceptual foundations and methodology.** `sorted()` returns a new sorted list; `.sort()` modifies the original. Numeric sorting orders by magnitude, while strings are sorted lexicographically. Sequence lengths must therefore be numeric values when computing ordered summaries.

**Implementation:** [04_sort_lengths.py](04_sort_lengths.py)

```python
"""Sort sequence lengths."""

lengths = [300, 120, 450, 200]
print(sorted(lengths))
print(lengths)
lengths.sort()
print(lengths)
print(sorted(["T", "G", "A", "C"]))
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/04_sort_lengths.py
```

**Example output**

```text
[120, 200, 300, 450]
[300, 120, 450, 200]
[120, 200, 300, 450]
['A', 'C', 'G', 'T']
```

**Independent exercise.** Sort `["100", "20", "3"]`, then convert the elements to integers and sort again.

### Laboratory 3.5: Store fixed information using a tuple

**Objective.** Store a sample ID, a length value and a DNA string in a tuple. Retrieve the ID, remaining values and tuple length.

**Conceptual foundations and methodology.** A tuple is an ordered, immutable container. It is useful for records whose fields should not be reassigned, or as a dictionary key when all components are hashable. Slicing a tuple produces another tuple.

**Implementation:** [05_tuples.py](05_tuples.py)

```python
"""Store fixed information using a tuple."""

record = ("sample_01", 120, "ATGC")
print(record[0])
print(record[1:])
print(len(record))
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/05_tuples.py
```

**Example output**

```text
sample_01
(120, 'ATGC')
3
```

**Independent exercise.** Store a genomic interval as `(chromosome, start, end)` and extract the chromosome and interval length under a stated coordinate convention.

### Laboratory 3.6: Compare gene annotations using sets

**Objective.** Use sets to compare two lists of example gene annotations. Find unique, shared and different terms.

**Conceptual foundations and methodology.** A set contains distinct elements, making it useful for comparing annotation terms or gene identifiers. Union (`|`) combines members, intersection (`&`) selects shared members, and difference (`-`) selects members in one set but not the other. Sorting the result gives a reproducible display order.

**Implementation:** [06_compare_sets.py](06_compare_sets.py)

```python
"""Compare gene annotations using sets."""

gene_a = {"DNA repair", "cell cycle", "DNA repair"}
gene_b = {"DNA repair", "recombination"}

print(sorted(gene_a))           # Duplicate removed
print(sorted(gene_a | gene_b))  # All unique terms (union)
print(sorted(gene_a & gene_b))  # Shared terms (intersection)
print(sorted(gene_a - gene_b))  # Terms found only in gene_a
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/06_compare_sets.py
```

**Example output**

```text
['DNA repair', 'cell cycle']
['DNA repair', 'cell cycle', 'recombination']
['DNA repair']
['cell cycle']
```

**Independent exercise.** Define a third set of annotation terms and calculate the intersection of all three sets.

### Laboratory 3.7: Store sequences by name using a dictionary

**Objective.** Store DNA motifs by name in a dictionary. Look up a motif, handle a missing key, add and update entries, and remove one entry.

**Conceptual foundations and methodology.** A dictionary maps unique keys to values. Indexing with a missing key raises `KeyError`, whereas `get()` can supply a default. Assigning an existing key replaces its value rather than creating a second entry. Dictionaries are a natural representation for sequence IDs and nucleotide strings.

**Implementation:** [07_sequence_dictionary.py](07_sequence_dictionary.py)

```python
"""Store sequences by name using a dictionary."""

motifs = {"motif_1": "ATG", "motif_2": "TATA"}

print(motifs["motif_1"])
print("motif_3" in motifs)
print(motifs.get("motif_3", "Not found"))

motifs["motif_3"] = "CGCG"    # Add
motifs["motif_1"] = "ATGC"    # Update
motifs.update({"motif_4": "GGAA", "motif_5": "TTAA"})
del motifs["motif_2"]

print(len(motifs))
print(list(motifs.keys()))
print(list(motifs.values()))
print(sorted(motifs))
```

**Execution** (from the course directory):

```bash
python3 03-data-structures/07_sequence_dictionary.py
```

**Example output**

```text
ATG
False
Not found
4
['motif_1', 'motif_3', 'motif_4', 'motif_5']
['ATGC', 'CGCG', 'GGAA', 'TTAA']
['motif_1', 'motif_3', 'motif_4', 'motif_5']
```

**Independent exercise.** Add a new motif, retrieve its length, and test how the dictionary behaves when its identifier is assigned a different sequence.

