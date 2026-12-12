# Python for Genomic Data Science

**Academic tutorials and reproducible computational laboratories**  
*Python programming, sequence analysis, genomic file processing and bioinformatics*

[![Python 3](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![Biopython](https://img.shields.io/badge/Biopython-Bioinformatics-16803C)](https://biopython.org/)

## Overview

This educational resource introduces computational approaches to biological sequence analysis using Python. It is designed for students in genomics, bioinformatics, computational biology and related quantitative disciplines. The tutorials progress from elementary programming concepts to reusable sequence-analysis functions, file processing and database-assisted sequence comparison. No prior programming experience is assumed for the introductory laboratories.

Each laboratory integrates an explicit objective, conceptual explanation, implementation, executable command, example output and an independent exercise. The aim is to enable readers to reproduce the computation and understand its assumptions, rather than merely execute a script.

## Learning outcomes

On completion of the tutorials, readers should be able to:

- Formulate computational problems with defined inputs, algorithms and outputs.
- Manipulate DNA strings and calculate nucleotide composition under explicit denominator conventions.
- Select appropriate data structures for sequence records, annotations and numerical measurements.
- Apply conditionals, iteration and indexing to biological sequence searches.
- Design reusable functions for strand orientation, codon analysis and sequence statistics.
- Organise code into modules and packages and implement command-line workflows.
- Parse multi-FASTA data, preserve record identifiers and filter sequences by length.
- Explain the role of Biopython and BLAST, and interpret alignment evidence without overstating biological conclusions.

## Academic context and course credential

| Item | Details |
|---|---|
| Institution | Johns Hopkins University |
| Platform | Coursera |
| Specialization | Genomic Data Science |
| Course instructors | Mihaela Pertea and Steven L. Salzberg |
| Official course | [Python for Genomic Data Science](https://www.coursera.org/learn/python-genomics) |
| Completion | December 3, 2026 |
| Credential | [View course certificate](https://coursera.org/verify/0WJS681UUCKP) |

The tutorials are supplementary educational materials; they are not an official university course publication.

## Laboratory setup and execution

Open a terminal in the `python-for-genomic-data-science` directory. Python 3 and a Unix-like terminal are sufficient for Sections 1–7. Biopython is required for Section 8. To create an isolated environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python3 generate_demo_data.py
```

The generator creates a small artificial FASTA file locally for Section 7. It preserves an existing fixture. No course datasets or assessed solutions are distributed. Execute commands from the course directory unless otherwise indicated. The scripts are provided separately so that each concept can be examined in isolation.

Numerical outputs in the offline laboratories were checked by execution. Environment-dependent output is identified as such. Online BLAST exercises are protocols; database contents and results change, and no online search result is asserted here.

## Coordinate and sequence conventions

| Convention | Interpretation |
|---|---|
| Python indexing | Zero-based positions; slices exclude their stop index. |
| DNA representation | Strings are written in the 5′ to 3′ direction unless stated otherwise. |
| Ambiguous bases | N represents an unspecified nucleotide; other ambiguity symbols may require explicit handling. |
| GC content | The full-length and known-base denominators are distinguished in the relevant laboratories. |
| Reading frames | Python offsets 0, 1 and 2 correspond to forward frames 1, 2 and 3. |
| Biological interpretation | Sequence motifs and potential coding regions are computational observations, not experimental validation. |

## Course content

1. [Overview of Python](#1-overview-of-python) — 2 laboratories ([section guide](01-overview-of-python/README.md))
2. [First Steps Toward Programming](#2-first-steps-toward-programming) — 10 laboratories ([section guide](02-first-steps-toward-programming/README.md))
3. [Data Structures](#3-data-structures) — 7 laboratories ([section guide](03-data-structures/README.md))
4. [Ifs and Loops](#4-ifs-and-loops) — 11 laboratories ([section guide](04-ifs-and-loops/README.md))
5. [Functions](#5-functions) — 8 laboratories ([section guide](05-functions/README.md))
6. [Modules and Packages](#6-modules-and-packages) — 3 laboratories ([section guide](06-modules-and-packages/README.md))
7. [Communicating with the Outside](#7-communicating-with-the-outside) — 8 laboratories ([section guide](07-communicating-with-the-outside/README.md))
8. [Biopython](#8-biopython) — 3 laboratories ([section guide](08-biopython/README.md))
9. [Final project: DNA sequence analysis](#9-final-project-dna-sequence-analysis)

## 1. Overview of Python

**Focus:** Algorithm design and scientific computation.

**Learning objectives:** Define computational inputs and outputs; express a scientific calculation as an algorithm; execute a Python script.

### Laboratory 1.1: Plan a program to calculate GC content

**Objective.** Plan a program to calculate the percentage of G and C bases in ATGCGCTA. Write the steps first, then turn them into a program.

**Conceptual foundations and methodology.** An algorithm specifies the input, operations and output independently of a programming language. For a sequence of length $L$, GC percentage is $100(n_G+n_C)/L$. Here four of the eight nucleotides are G or C. The denominator is the full sequence length; the example assumes unambiguous DNA.

**Implementation:** [01_plan_gc_content.py](01-overview-of-python/01_plan_gc_content.py)

```python
"""Plan a program to calculate GC content."""

dna = "ATGCGCTA"
# Count G and C, then divide by the sequence length.
gc_count = dna.count("G") + dna.count("C")
percentage = 100 * gc_count / len(dna)
print(f"{percentage:.1f}%")
```

**Execution** (from the course directory):

```bash
python3 01-overview-of-python/01_plan_gc_content.py
```

**Example output**

```text
50.0%
```

**Independent exercise.** Calculate GC percentage for `GGCCAT` by hand, then change the sequence in the script and compare the results.

### Laboratory 1.2: Run a first Python program

**Objective.** Write a program that displays the message Hello, genomics! on the screen.

**Conceptual foundations and methodology.** `print()` writes a representation of its argument to standard output. Quotation marks define a string literal and are not printed. The interpreter executes top-level statements in order.

**Implementation:** [02_hello_genomics.py](01-overview-of-python/02_hello_genomics.py)

```python
"""Run a first Python program."""

print("Hello, genomics!")
```

**Execution** (from the course directory):

```bash
python3 01-overview-of-python/02_hello_genomics.py
```

**Example output**

```text
Hello, genomics!
```

**Independent exercise.** Add a second print statement that displays a DNA sequence and its length.

## 2. First Steps Toward Programming

**Focus:** Numerical operations, strings and nucleotide composition.

**Learning objectives:** Distinguish data types, apply arithmetic and string operations, explain zero-based indexing, and format quantitative results.

### Laboratory 2.1: Use Python as a calculator

**Objective.** Use Python to add, subtract, multiply and divide 8 and 4. Also try powers, floor division, remainders and order of operations.

**Conceptual foundations and methodology.** The operators `+`, `-`, `*` and `/` perform arithmetic; `/` returns a floating-point result. `**` denotes exponentiation, `//` floor division and `%` remainder. Multiplication takes precedence over addition unless parentheses change the evaluation order. These operations are useful for estimating coverage, counting complete codons and computing proportions.

**Implementation:** [01_arithmetic.py](02-first-steps-toward-programming/01_arithmetic.py)

```python
"""Use Python as a calculator."""

print(8 + 4)      # Addition
print(8 - 4)      # Subtraction
print(8 * 4)      # Multiplication
print(8 / 4)      # Division
print(8 ** 2)     # Power
print(17 // 5)    # Floor division
print(17 % 5)     # Remainder
print(3 + 2 * 4)  # Multiplication comes first
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/01_arithmetic.py
```

**Example output**

```text
12
4
32
2.0
64
3
2
11
```

**Independent exercise.** For a 101-base read, use floor division and remainder to calculate the number of complete codons and leftover bases.

### Laboratory 2.2: Understand basic data types

**Objective.** Find the Python data types of 12, 2.5, 2 + 3j, the DNA string ATGC and True.

**Conceptual foundations and methodology.** Python associates each value with a type. Integers represent discrete counts, floats represent approximate real numbers, strings represent sequences, and Boolean values express logical conditions. Complex numbers have real and imaginary parts. `type()` inspects the type of a value; it does not convert it.

**Implementation:** [02_data_types.py](02-first-steps-toward-programming/02_data_types.py)

```python
"""Understand basic data types."""

print(type(12))       # int: whole number
print(type(2.5))      # float: decimal number
print(type(2 + 3j))   # complex: complex number
print(type("ATGC"))   # str: text
print(type(True))     # bool: True or False
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/02_data_types.py
```

**Example output**

```text
<class 'int'>
<class 'float'>
<class 'complex'>
<class 'str'>
<class 'bool'>
```

**Independent exercise.** Inspect the type of `"12"`, `12` and `12.0`, and explain why these values cannot always be used interchangeably.

### Laboratory 2.3: Work with text and variables

**Objective.** Join ATG and CCGTA, repeat ATG three times, and check whether ATG occurs in CCGTA. Copy a numerical variable and increase the copy by 2.

**Conceptual foundations and methodology.** String concatenation joins sequences in their given order, while multiplication repeats a string. The `in` operator tests for a contiguous substring and returns a Boolean. Assigning an integer to a second variable does not cause later reassignment of the second variable to change the first.

**Implementation:** [03_string_variables.py](02-first-steps-toward-programming/03_string_variables.py)

```python
"""Work with text and variables."""

codon = "ATG"
sequence = "CCGTA"

print(codon + sequence)  # Join two strings
print(codon * 3)         # Repeat a string
print(codon in sequence) # Check if a string occurs in another

length = 4
new_length = length
new_length = new_length + 2
print(length, new_length)
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/03_string_variables.py
```

**Example output**

```text
ATGCCGTA
ATGATGATG
False
4 6
```

**Independent exercise.** Construct a tandem repeat of `CAG` four times and test whether `AGC` occurs within it.

### Laboratory 2.4: Display text on separate lines

**Objective.** Display DNA and RNA on separate lines, use a tab between labels and sequences, and print text containing an apostrophe.

**Conceptual foundations and methodology.** Escape sequences control text representation: `\n` inserts a newline and `\t` a tab. Triple-quoted strings can span several lines. Tab-separated output is particularly useful when preparing tables for shell utilities or statistical software.

**Implementation:** [04_print_text.py](02-first-steps-toward-programming/04_print_text.py)

```python
"""Display text on separate lines."""

print("DNA\tATGC\nRNA\tAUGC")
print("It's a DNA sequence.")
print("""First sequence: ATGC
Second sequence: GGTA""")
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/04_print_text.py
```

**Example output**

```text
DNA	ATGC
RNA	AUGC
It's a DNA sequence.
First sequence: ATGC
Second sequence: GGTA
```

**Independent exercise.** Print a two-column table containing a sequence identifier and its nucleotide sequence, with one record per line.

### Laboratory 2.5: Extract part of a DNA sequence

**Objective.** Given ATGCCGTA, display its first, last and second-to-last bases, the first three bases, the remaining bases and its length.

**Conceptual foundations and methodology.** Python uses zero-based indices. Negative indices count backward from the end. A slice `dna[start:stop]` includes the start position but excludes the stop position; therefore `dna[:3]` extracts exactly three bases. A biological one-based position $q$ corresponds to Python index $q-1$.

**Implementation:** [05_dna_slicing.py](02-first-steps-toward-programming/05_dna_slicing.py)

```python
"""Extract part of a DNA sequence."""

dna = "ATGCCGTA"

print(dna[0])     # First base
print(dna[-1])    # Last base
print(dna[-2])    # Second-to-last base
print(dna[0:3])   # First three bases
print(dna[:3])    # Same as dna[0:3]
print(dna[3:])    # Everything after the first three bases
print(len(dna))   # Number of bases
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/05_dna_slicing.py
```

**Example output**

```text
A
A
T
ATG
ATG
CCGTA
8
```

**Independent exercise.** Extract bases at biological positions 2 through 5 of `ATGCCGTA` using one slice.

### Laboratory 2.6: Search and modify a DNA string

**Objective.** Use atgcgcat to count g and gc, change letter case, find the first and last gc, search for tt and replace t with u.

**Conceptual foundations and methodology.** Strings are immutable: methods such as `upper()` and `replace()` produce new strings. `find()` returns the first matching offset or `-1`; `rfind()` returns the last. `count()` counts non-overlapping matches, which is an important distinction in repeat analysis. Replacing T with U illustrates RNA spelling, not a complete model of transcription.

**Implementation:** [06_string_methods.py](02-first-steps-toward-programming/06_string_methods.py)

```python
"""Search and modify a DNA string."""

dna = "atgcgcat"

print(dna.count("g"))    # Count G bases
print(dna.count("gc"))   # Count GC patterns
print(dna.upper())       # Convert to uppercase
print(dna.lower())       # Convert to lowercase
print(dna.find("gc"))    # First position of GC
print(dna.find("gc", 3)) # Search from position 3
print(dna.rfind("gc"))   # Last position of GC
print(dna.find("tt"))    # -1 means not found
print(dna.islower())     # Is the text lowercase?
print(dna.isupper())     # Is the text uppercase?
print(dna.replace("t", "u")) # Replace T with U in a new string
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/06_string_methods.py
```

**Example output**

```text
2
2
ATGCGCAT
atgcgcat
2
4
4
-1
True
False
augcgcau
```

**Independent exercise.** Compare `"AAAA".count("AA")` with a one-base sliding-window search for `AA`.

### Laboratory 2.7: Calculate the GC content of a DNA sequence

**Objective.** Calculate the GC content of ATGCGCTA by counting G and C, dividing by the sequence length and multiplying by 100.

**Conceptual foundations and methodology.** GC content describes nucleotide composition rather than gene expression or coding potential. For the eight-base example, two G bases and two C bases produce a percentage of 50. The calculation uses all positions in the denominator; ambiguous positions require a stated policy.

**Implementation:** [07_gc_content.py](02-first-steps-toward-programming/07_gc_content.py)

```python
"""Calculate the GC content of a DNA sequence."""

dna = "ATGCGCTA"

# Count guanine and cytosine bases
number_g = dna.count("G")
number_c = dna.count("C")

# Convert the fraction into a percentage
gc_percentage = 100 * (number_g + number_c) / len(dna)
print(gc_percentage)
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/07_gc_content.py
```

**Example output**

```text
50.0
```

**Independent exercise.** Calculate the GC percentages of `ATATAT` and `GGCCGG` and explain the difference.

### Laboratory 2.8: Ask the user to enter a DNA sequence

**Objective.** Ask the user for a nonempty DNA sequence and calculate its GC percentage. Accept lowercase or uppercase letters.

**Conceptual foundations and methodology.** `input()` returns text. Applying `strip()` removes leading and trailing whitespace, and `upper()` normalises case. The empty-string check prevents division by zero. The original exercise accepts other characters, so it is a demonstration rather than a complete DNA validation routine.

**Implementation:** [08_gc_content_input.py](02-first-steps-toward-programming/08_gc_content_input.py)

```python
"""Ask the user to enter a DNA sequence."""

dna = input("Enter a DNA sequence: ").strip().upper()
if not dna:
    raise SystemExit("Please enter a nonempty DNA sequence.")

gc_percentage = 100 * (dna.count("G") + dna.count("C")) / len(dna)

print(f"GC content: {gc_percentage:.2f}%")
```

**Execution** (from the course directory):

```bash
printf 'atgcgcta\n' | python3 02-first-steps-toward-programming/08_gc_content_input.py
```

**Example output**

```text
Enter a DNA sequence: GC content: 50.00%
```

**Independent exercise.** Extend the script to reject characters outside `ACGTN` and state how unknown bases should affect the denominator.

### Laboratory 2.9: Convert input into the correct data type

**Objective.** Convert the text 25 to an integer and add 5. Try converting decimal text, a number to text, and characters to and from Unicode code points.

**Conceptual foundations and methodology.** Explicit conversion is necessary because input read from the terminal is a string. `int()` and `float()` interpret numerical text; `str()` creates a text representation. `ord()` maps a character to its Unicode code point and `chr()` performs the inverse. ASCII-based sequencing-quality encodings use a related idea, but the quality offset must be known.

**Implementation:** [09_type_conversion.py](02-first-steps-toward-programming/09_type_conversion.py)

```python
"""Convert input into the correct data type."""

text = "25"
number = int(text)

print(number + 5)
print(float("2.5"))
print(str(100))
print(chr(65))
print(ord("A"))
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/09_type_conversion.py
```

**Example output**

```text
30
2.5
100
A
65
```

**Independent exercise.** Convert the text `"42"` into an integer and calculate `ord("I") - 33` as a Phred+33 encoding exercise.

### Laboratory 2.10: Format numerical and text output

**Objective.** Display 53.12589 to two decimal places, then practise field widths, scientific notation, octal, hexadecimal and string formatting.

**Conceptual foundations and methodology.** Formatting controls the displayed representation without changing the underlying numeric value. `:.2f` gives two digits after the decimal point; `%e` produces scientific notation. Field width assists alignment of text reports. Python f-strings provide a readable alternative to older percent-style formatting.

**Implementation:** [10_output_formatting.py](02-first-steps-toward-programming/10_output_formatting.py)

```python
"""Format numerical and text output."""

gc = 53.12589
print("GC content: %.2f%%" % gc)  # Older formatting style
print(f"GC content: {gc:.2f}%")  # Python 3 f-string
print("%4d" % 12)                # Width of four characters
print("%e" % 0.000002)           # Scientific notation
print("%o %x" % (10, 10))        # Octal and hexadecimal
print("Sequence: %s" % "ATGC")   # String substitution
```

**Execution** (from the course directory):

```bash
python3 02-first-steps-toward-programming/10_output_formatting.py
```

**Example output**

```text
GC content: 53.13%
GC content: 53.13%
  12
2.000000e-06
12 a
Sequence: ATGC
```

**Independent exercise.** Print 0.0000317 in scientific notation and as a fixed-point value with six decimal places.

## 3. Data Structures

**Focus:** Representation of biological records.

**Learning objectives:** Select lists, tuples, sets or dictionaries according to ordering, mutability, uniqueness and lookup requirements.

### Laboratory 3.1: Store and update gene information using a list

**Objective.** Store a gene name and three example measurements in a list. Retrieve the name, last value and measurements, then change the name.

**Conceptual foundations and methodology.** Lists are ordered, mutable collections. Indexing selects an element, slicing selects a range and assignment replaces an element. A mixed list can store a label and measurements, although named fields or a structured table are preferable when a larger analysis depends on clearly defined columns.

**Implementation:** [01_gene_data_list.py](03-data-structures/01_gene_data_list.py)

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

**Implementation:** [02_list_operations.py](03-data-structures/02_list_operations.py)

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

**Implementation:** [03_copy_lists.py](03-data-structures/03_copy_lists.py)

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

**Implementation:** [04_sort_lengths.py](03-data-structures/04_sort_lengths.py)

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

**Implementation:** [05_tuples.py](03-data-structures/05_tuples.py)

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

**Implementation:** [06_compare_sets.py](03-data-structures/06_compare_sets.py)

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

**Implementation:** [07_sequence_dictionary.py](03-data-structures/07_sequence_dictionary.py)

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

## 4. Ifs and Loops

**Focus:** Control flow and sequence scanning.

**Learning objectives:** Construct branching logic and iterative searches, report positions, and distinguish early termination from skipping iterations.

### Laboratory 4.1: Check whether a DNA sequence contains unknown bases

**Objective.** Check whether ATGCNNA contains N, a symbol for an unknown base. If it does, count the unknown bases.

**Conceptual foundations and methodology.** An `if` statement evaluates a Boolean condition and executes its indented block only when the condition is true. Here `N` denotes an unknown or unspecified nucleotide. Counting unknown symbols provides a basic sequence-quality summary, but is not equivalent to a sequencing error estimate.

**Implementation:** [01_unknown_bases.py](04-ifs-and-loops/01_unknown_bases.py)

```python
"""Check whether a DNA sequence contains unknown bases."""

dna = "ATGCNNA"

if "N" in dna:
    print("Unknown bases:", dna.count("N"))
else:
    print("No unknown bases")
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/01_unknown_bases.py
```

**Example output**

```text
Unknown bases: 2
```

**Independent exercise.** Calculate the fraction of unknown bases in `ACNNNGT` and report whether it exceeds 20%.

### Laboratory 4.2: Work with comparison and logical operators

**Objective.** Practise equality, inequality, membership and logical operators with DNA strings. Compare two lists with the same contents using equality and identity.

**Conceptual foundations and methodology.** Equality compares values, while `is` compares object identity. Membership tests whether an item or substring is present. Logical operators combine conditions; `and` requires both operands to be truthy, `or` requires at least one. String comparisons are case-sensitive unless normalised.

**Implementation:** [02_logical_operators.py](04-ifs-and-loops/02_logical_operators.py)

```python
"""Work with comparison and logical operators."""

dna = "ATGCN"
print(len(dna) >= 5)
print("A" == "a")
print("AT" != "GC")
print("A" < "C")
print("AT" in dna)
print("T" not in dna)
print("A" in dna and "G" in dna)
print("N" in dna or "n" in dna)
print(not dna.islower())

alphabet = ["A", "C", "G", "T"]
copy_alphabet = alphabet[:]
print(alphabet == copy_alphabet)  # Same contents: True
print(alphabet is copy_alphabet)  # Same object: False
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/02_logical_operators.py
```

**Example output**

```text
True
False
True
True
True
False
True
True
True
True
False
```

**Independent exercise.** Construct a condition that accepts a nonempty sequence containing only A, C, G and T.

### Laboratory 4.3: Make a decision with more than two possibilities

**Objective.** Check atgnc for uppercase N, lowercase n or neither, using if, elif and else.

**Conceptual foundations and methodology.** An `if`/`elif`/`else` chain executes only the first branch whose condition is true. Since strings are case-sensitive, the uppercase and lowercase checks differ. If both forms are present, the first branch takes precedence.

**Implementation:** [03_if_elif_else.py](04-ifs-and-loops/03_if_elif_else.py)

```python
"""Make a decision with more than two possibilities."""

dna = "atgnc"

if "N" in dna:
    print("Uppercase unknown base found")
elif "n" in dna:
    print("Lowercase unknown base found")
else:
    print("No unknown base found")
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/03_if_elif_else.py
```

**Example output**

```text
Lowercase unknown base found
```

**Independent exercise.** Test a sequence containing both `N` and `n`; then normalise case and replace the branching logic with a single test.

### Laboratory 4.4: Find every GT pattern using a while loop

**Objective.** Use a while loop to find every occurrence of GT in AGTCCGTAGT. Report zero-based positions.

**Conceptual foundations and methodology.** `find()` returns an offset or the sentinel `-1`. The loop restarts the search one character beyond the previous hit, allowing overlapping occurrences to be detected. Each iteration advances the start position, which guarantees termination on a finite string.

**Implementation:** [04_find_gt.py](04-ifs-and-loops/04_find_gt.py)

```python
"""Find every GT pattern using a while loop."""

dna = "AGTCCGTAGT"
position = dna.find("GT")

while position != -1:
    print("GT found at position", position)
    position = dna.find("GT", position + 1)
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/04_find_gt.py
```

**Example output**

```text
GT found at position 1
GT found at position 5
GT found at position 8
```

**Independent exercise.** Find every occurrence of `AA` in `AAAAA`, including overlaps, and compare with `count()`.

### Laboratory 4.5: Measure several DNA sequences using a for loop

**Objective.** Use a for loop to display the lengths of ATG, CGTAA and GGCC.

**Conceptual foundations and methodology.** A `for` loop retrieves one item at a time from a collection. Applying the same calculation to every sequence avoids repetitive code and supports reproducible summaries. The example reports length for each record rather than pooling the sequences.

**Implementation:** [05_sequence_lengths.py](04-ifs-and-loops/05_sequence_lengths.py)

```python
"""Measure several DNA sequences using a for loop."""

sequences = ["ATG", "CGTAA", "GGCC"]

for dna in sequences:
    print(dna, len(dna))
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/05_sequence_lengths.py
```

**Example output**

```text
ATG 3
CGTAA 5
GGCC 4
```

**Independent exercise.** Calculate the total length and mean length of the three sequences using a running sum.

### Laboratory 4.6: Understand range and sequence positions

**Objective.** Practise range with different start, stop and step values. Then print each base of ATGC with its zero-based position.

**Conceptual foundations and methodology.** `range(start, stop, step)` generates integer positions with an exclusive stop. Using `range(len(dna))` visits every valid index. Unlike direct iteration over characters, this gives explicit access to the position, which is essential for reporting motifs and sequence anomalies.

**Implementation:** [06_range_positions.py](04-ifs-and-loops/06_range_positions.py)

```python
"""Understand range and sequence positions."""

print(list(range(4)))
print(list(range(2, 6)))
print(list(range(0, 9, 3)))

dna = "ATGC"
for i in range(len(dna)):
    print(i, dna[i])
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/06_range_positions.py
```

**Example output**

```text
[0, 1, 2, 3]
[2, 3, 4, 5]
[0, 3, 6]
0 A
1 T
2 G
3 C
```

**Independent exercise.** Use `range(1, len(dna), 2)` to print the bases at indices 1 and 3 of `ATGC`.

### Laboratory 4.7: Detect unexpected protein characters

**Objective.** Check MKTQJXA against the 20 standard amino-acid letters and report any other characters and their positions.

**Conceptual foundations and methodology.** Membership in a defined alphabet provides an explicit validation rule. The exercise uses the 20 canonical amino-acid letters; `X` can indicate an unknown residue and `J` an ambiguous residue in some conventions. A character outside the selected alphabet is not necessarily biologically impossible.

**Implementation:** [07_validate_protein.py](04-ifs-and-loops/07_validate_protein.py)

```python
"""Detect unexpected protein characters."""

protein = "MKTQJXA"
standard_amino_acids = "ACDEFGHIKLMNPQRSTVWY"

for i in range(len(protein)):
    if protein[i] not in standard_amino_acids:
        print(protein[i], "at position", i)
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/07_validate_protein.py
```

**Example output**

```text
J at position 4
X at position 5
```

**Independent exercise.** Modify the validator to allow `X` while still reporting other characters outside the selected alphabet.

### Laboratory 4.8: Stop a loop at the first unexpected character

**Objective.** Scan MKTQJXA and stop as soon as a character outside the 20 standard amino acids is found.

**Conceptual foundations and methodology.** `break` terminates the nearest enclosing loop. Python loop `else` executes when the loop finishes without a break, including when the iterable is empty. This pattern can distinguish a complete validation scan from an early termination.

**Implementation:** [08_break_loop.py](04-ifs-and-loops/08_break_loop.py)

```python
"""Stop a loop at the first unexpected character."""

protein = "MKTQJXA"
allowed = "ACDEFGHIKLMNPQRSTVWY"

for base in protein:
    if base not in allowed:
        print("First unexpected character:", base)
        break
else:
    print("All characters are standard amino acids")
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/08_break_loop.py
```

**Example output**

```text
First unexpected character: J
```

**Independent exercise.** Run the validator with `MKTQA` and an empty string, and explain why the loop-else branch executes in both cases.

### Laboratory 4.9: Skip unwanted characters using continue

**Objective.** Practise continue by skipping nonstandard characters in the toy protein MKTQJXA. Do not use this as a real biological cleaning rule without justification.

**Conceptual foundations and methodology.** `continue` skips the remaining statements in the current iteration but does not terminate the loop. The example constructs a new string from accepted characters. Deleting residues changes sequence length and coordinates, so biological data cleaning must not silently remove symbols without justification.

**Implementation:** [09_continue_loop.py](04-ifs-and-loops/09_continue_loop.py)

```python
"""Skip unwanted characters using continue."""

protein = "MKTQJXA"
allowed = "ACDEFGHIKLMNPQRSTVWY"
cleaned = ""

for amino_acid in protein:
    if amino_acid not in allowed:
        continue
    cleaned += amino_acid

print(cleaned)
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/09_continue_loop.py
```

**Example output**

```text
MKTQA
```

**Independent exercise.** Instead of deleting unexpected symbols, replace them with `X` and preserve the original sequence length.

### Laboratory 4.10: Find prime numbers using a nested loop

**Objective.** Use nested loops to find all prime numbers from 2 to 14.

**Conceptual foundations and methodology.** The outer loop proposes a candidate integer and the inner loop searches for a divisor. If any divides the candidate exactly, `break` prevents the loop-else branch from executing. This exercise illustrates nested loops and early stopping, patterns also used in sequence comparisons.

**Implementation:** [10_prime_numbers.py](04-ifs-and-loops/10_prime_numbers.py)

```python
"""Find prime numbers using a nested loop."""

for number in range(2, 15):
    for divisor in range(2, number):
        if number % divisor == 0:
            break
    else:
        print(number)
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/10_prime_numbers.py
```

**Example output**

```text
2
3
5
7
11
13
```

**Independent exercise.** Extend the range to 30 and compare the output with a hand-written list of prime numbers.

### Laboratory 4.11: Leave a placeholder for future code

**Objective.** Create an if statement that checks for the absence of TAA in ATGC. Use pass as a placeholder for code to be added later.

**Conceptual foundations and methodology.** `pass` is a syntactically valid no-operation statement. It does not skip an iteration or terminate a loop. It can reserve a code block during development, but a production analysis should not silently omit required processing.

**Implementation:** [11_pass_statement.py](04-ifs-and-loops/11_pass_statement.py)

```python
"""Leave a placeholder for future code."""

dna = "ATGC"
if "TAA" not in dna:
    pass  # Add a suitable action later
```

**Execution** (from the course directory):

```bash
python3 04-ifs-and-loops/11_pass_statement.py
```

**Example output**

```text
No output (the pass statement performs no operation).
```

**Independent exercise.** Replace `pass` with a message stating that the motif TAA was not found.

## 5. Functions

**Focus:** Reusable sequence-analysis routines.

**Learning objectives:** Define parameters and return values; compare GC-content conventions; implement reading-frame and strand operations.

### Laboratory 5.1: Create a reusable GC content function

**Objective.** Write a reusable function to calculate GC content using only known A, C, G and T bases in the denominator. Try ATGCNN and GGCC.

**Conceptual foundations and methodology.** A function separates inputs, calculation and returned output. This version defines GC percentage among known A/C/G/T positions, unlike the earlier full-length definition. For `ATGCNN`, the known-base denominator is 4, giving 50%; dividing by all six positions would instead give 33.33%. Returning `None` for no known bases avoids an undefined percentage.

**Implementation:** [01_gc_content_function.py](05-functions/01_gc_content_function.py)

```python
"""Create a reusable GC content function."""

def gc_content(dna):
    """Return GC percentage among known A, C, G and T bases."""
    dna = dna.upper()
    known_bases = sum(dna.count(base) for base in "ACGT")
    if known_bases == 0:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / known_bases

print(gc_content("ATGCNN"))
print(gc_content("GGCC"))
```

**Execution** (from the course directory):

```bash
python3 05-functions/01_gc_content_function.py
```

**Example output**

```text
50.0
100.0
```

**Independent exercise.** Test `NNNN`, lowercase `ggcc`, and `ATGCNN`; explain why `None` is preferable to a fabricated zero for the first input.

### Laboratory 5.2: Understand local and global variables

**Objective.** Write a function to measure the length of ATGC. Store the length in a local variable and return it to the caller.

**Conceptual foundations and methodology.** A local variable exists within its function call. The parameter receives the supplied sequence and `return` passes the result back to the caller. This differs from `print()`, which displays a value but does not return it for subsequent calculations.

**Implementation:** [02_variable_scope.py](05-functions/02_variable_scope.py)

```python
"""Understand local and global variables."""

sequence = "ATGC"

def sequence_length(dna):
    number_of_bases = len(dna)
    return number_of_bases

print(sequence_length(sequence))
```

**Execution** (from the course directory):

```bash
python3 05-functions/02_variable_scope.py
```

**Example output**

```text
4
```

**Independent exercise.** Use the returned lengths of two sequences to calculate their combined length outside the function.

### Laboratory 5.3: Check for an in-frame stop codon

**Objective.** Write a function to check ATGCCCTAA for an in-frame TAA, TAG or TGA stop codon. Test the three forward reading frames.

**Conceptual foundations and methodology.** Codons are triplets. The loop advances by three bases from a frame offset of 0, 1 or 2 and excludes incomplete terminal codons. Under the standard genetic code, TAA, TAG and TGA are stop codons. A stop-codon test alone is not an ORF detector: start position, orientation and genetic code also matter.

**Implementation:** [03_stop_codons.py](05-functions/03_stop_codons.py)

```python
"""Check for an in-frame stop codon."""

def has_stop_codon(dna, frame=0):
    stop_codons = {"TAA", "TAG", "TGA"}
    dna = dna.upper()
    for i in range(frame, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        if codon in stop_codons:
            return True
    return False

sequence = "ATGCCCTAA"
print(has_stop_codon(sequence))
print(has_stop_codon(sequence, 1))
print(has_stop_codon(frame=2, dna=sequence))
```

**Execution** (from the course directory):

```bash
python3 05-functions/03_stop_codons.py
```

**Example output**

```text
True
False
False
```

**Independent exercise.** List the codons in each of the three frames of `ATGCCCTAA`, then verify the function results.

### Laboratory 5.4: Reverse a DNA sequence

**Objective.** Reverse ATGC using slicing. Also select every second base of ATGCCG.

**Conceptual foundations and methodology.** The third slice parameter specifies step size. A step of `-1` reverses the sequence; a step of `2` selects alternating positions. Reversal alone does not produce the opposite DNA strand in 5′ to 3′ orientation; a complement is also required.

**Implementation:** [04_reverse_sequence.py](05-functions/04_reverse_sequence.py)

```python
"""Reverse a DNA sequence."""

def reverse_sequence(dna):
    return dna[::-1]

print(reverse_sequence("ATGC"))
print("ATGCCG"[::2])
```

**Execution** (from the course directory):

```bash
python3 05-functions/04_reverse_sequence.py
```

**Example output**

```text
CGTA
AGC
```

**Independent exercise.** Reverse `ACGTTA` and compare the result with its reverse complement.

### Laboratory 5.5: Understand list comprehensions, split and join

**Objective.** Use a list comprehension to measure ATG, GGCC and ATGCGA and keep lengths of at least four. Practise splitting and joining text.

**Conceptual foundations and methodology.** A list comprehension combines iteration and an optional condition to create a list. `split()` tokenises a string; `join()` constructs a string by placing a separator between items. These operations are common when parsing identifiers and assembling sequence fragments.

**Implementation:** [05_list_comprehensions.py](05-functions/05_list_comprehensions.py)

```python
"""Understand list comprehensions, split and join."""

lengths = [len(dna) for dna in ["ATG", "GGCC", "ATGCGA"]]
long_lengths = [length for length in lengths if length >= 4]
print(lengths)
print(long_lengths)

words = "sample1 ATGC".split()
print(words)
print("".join(["A", "T", "G", "C"]))
print("-".join(words))
```

**Execution** (from the course directory):

```bash
python3 05-functions/05_list_comprehensions.py
```

**Example output**

```text
[3, 4, 6]
[4, 6]
['sample1', 'ATGC']
ATGC
sample1-ATGC
```

**Independent exercise.** Rewrite the length-filtering comprehension using a standard for loop and compare the two results.

### Laboratory 5.6: Find the complement and reverse complement of DNA

**Objective.** Write functions that find the complement and reverse complement of ATGC using A–T and C–G pairing.

**Conceptual foundations and methodology.** Complementation uses the A–T and C–G pairing rules. Because DNA strands are antiparallel, the reverse complement is obtained by complementing and reversing the sequence. This implementation accepts A/C/G/T/N after case normalisation; other ambiguity symbols require an extended mapping.

**Implementation:** [06_reverse_complement.py](05-functions/06_reverse_complement.py)

```python
"""Find the complement and reverse complement of DNA."""

def complement(dna):
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    letters = [pairs[base] for base in dna.upper()]
    return "".join(letters)

def reverse_complement(dna):
    return complement(dna)[::-1]

print(complement("ATGC"))
print(reverse_complement("ATGC"))
```

**Execution** (from the course directory):

```bash
python3 05-functions/06_reverse_complement.py
```

**Example output**

```text
TACG
GCAT
```

**Independent exercise.** Verify that applying the reverse-complement function twice restores `AAGTCN`.

### Laboratory 5.7: Use a translation table to complement DNA

**Objective.** Use a character translation table to complement AtGcN while retaining the original letter case.

**Conceptual foundations and methodology.** `str.maketrans()` constructs a character mapping that `translate()` applies to every character. Separate entries for uppercase and lowercase preserve case. Unmapped characters remain unchanged, so translation is not a validation procedure.

**Implementation:** [07_translation_table.py](05-functions/07_translation_table.py)

```python
"""Use a translation table to complement DNA."""

def complement(dna):
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return dna.translate(table)

print(complement("AtGcN"))
```

**Execution** (from the course directory):

```bash
python3 05-functions/07_translation_table.py
```

**Example output**

```text
TaCgN
```

**Independent exercise.** Add mappings for the IUPAC ambiguity symbols R and Y and test the updated translation table.

### Laboratory 5.8: Pass a variable number of arguments

**Objective.** Write a function that accepts any number of DNA sequences and returns their combined length. Test ATG, GGCC and TA.

**Conceptual foundations and methodology.** A parameter written as `*sequences` collects positional arguments into a tuple. The function can therefore receive a variable number of sequence strings. An accumulator starts at zero and adds each sequence length.

**Implementation:** [08_variable_arguments.py](05-functions/08_variable_arguments.py)

```python
"""Pass a variable number of arguments."""

def total_length(*sequences):
    total = 0
    for dna in sequences:
        total += len(dna)
    return total

print(total_length("ATG", "GGCC", "TA"))
```

**Execution** (from the course directory):

```bash
python3 05-functions/08_variable_arguments.py
```

**Example output**

```text
9
```

**Independent exercise.** Call the function with no arguments, one argument and four arguments; explain the zero-argument result.

## 6. Modules and Packages

**Focus:** Modular software organisation.

**Learning objectives:** Separate computational functions from calling scripts and explain module imports and package namespaces.

### Laboratory 6.1: Save a useful DNA function in a module

**Objective.** Save a GC content function in a module and call it from another Python file. Try importing the entire module and importing just the function.

**Conceptual foundations and methodology.** Importing a module gives access to definitions stored in another file. A qualified call such as `dna_tools.gc_content()` retains the module namespace; `from dna_tools import gc_content` binds the function name directly. Both use the same implementation, which divides by full sequence length.

**Implementation:** [analyse.py](06-modules-and-packages/analyse.py) and [dna_tools.py](06-modules-and-packages/dna_tools.py)

```python
"""Save a useful DNA function in a module."""

import dna_tools

print(dna_tools.gc_content("ATGC"))

# Another way: import only the function.
from dna_tools import gc_content

print(gc_content("ATGC"))
```

Supporting module:

```python
"""Reusable DNA functions for Problem 6.1."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/analyse.py
```

**Example output**

```text
50.0
50.0
```

**Independent exercise.** Add a sequence-length function to `dna_tools.py` and import it using both approaches.

### Laboratory 6.2: Find where Python looks for modules

**Objective.** Display the locations where Python searches for modules using sys.path.

**Conceptual foundations and methodology.** `sys.path` is the ordered list of locations consulted when Python resolves imports. Its contents depend on the interpreter, environment and script location. Prefer a deliberate package structure or virtual environment over modifying the path globally.

**Implementation:** [02_module_search_path.py](06-modules-and-packages/02_module_search_path.py)

```python
"""Find where Python looks for modules."""

import sys

print(sys.path)
# If needed, append the actual folder containing your module:
# sys.path.append("/path/to/my/modules")
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/02_module_search_path.py
```

**Example output**

The script prints a list of module search paths. Paths are environment-specific.

**Independent exercise.** Compare the printed search path when running in an activated virtual environment and outside it.

### Laboratory 6.3: Organise reusable code into a package

**Objective.** Place the GC content function inside a bioseq package and import it in a separate script. Test it on GGCA.

**Conceptual foundations and methodology.** A package groups related modules under a common namespace. The `bioseq` directory contains `__init__.py` and `dna_tools.py`; the dotted import identifies a specific module within the package. The GC implementation in this lesson uses the full length as denominator.

**Implementation:** [03_analyse_package.py](06-modules-and-packages/03_analyse_package.py) and [bioseq package](06-modules-and-packages/bioseq/)

```python
"""Organise reusable code into a package."""

from bioseq.dna_tools import gc_content

print(gc_content("GGCA"))
```

Supporting module:

```python
"""DNA utilities used in Problem 6.3."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
```

**Execution** (from the course directory):

```bash
python3 06-modules-and-packages/03_analyse_package.py
```

**Example output**

```text
75.0
```

**Independent exercise.** Add a complement function to the package and import it from the analysis script.

## 7. Communicating with the Outside

**Focus:** File processing and command-line workflows.

**Learning objectives:** Read and write text and FASTA records, handle input errors, filter records and connect command-line processes.

### Laboratory 7.1: Write, read and append to a text file

**Objective.** Write ATGC into a text file, append GGCC on another line, and read the file back.

**Conceptual foundations and methodology.** File modes determine how data are accessed: `w` creates or truncates, `a` appends and `r` reads. A `with` block closes the file automatically. `Path(__file__).resolve().parent` anchors the file path to the script location rather than the current terminal directory.

**Implementation:** [01_write_read_append.py](07-communicating-with-the-outside/01_write_read_append.py)

```python
"""Write, read and append to a text file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

with open(folder / "sequence.txt", "w", encoding="utf-8") as file:
    file.write("ATGC\n")

with open(folder / "sequence.txt", "a", encoding="utf-8") as file:
    file.write("GGCC\n")

with open(folder / "sequence.txt", "r", encoding="utf-8") as file:
    print(file.read(), end="")
```

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/01_write_read_append.py
```

**Example output**

```text
ATGC
GGCC
```

**Independent exercise.** Append a third sequence on a new line and confirm that all three records are retained.

### Laboratory 7.2: Read lines and move back to the beginning of a file

**Objective.** Use the file from Problem 7.1. Read the first line, return to the beginning, and print each line.

**Conceptual foundations and methodology.** A file object maintains a cursor. `readline()` advances it by one line; `seek(0)` resets it to the beginning. Iterating over the file then reads each line in order. The first sequence is displayed twice here because it is read before and after the reset.

**Implementation:** [02_read_lines.py](07-communicating-with-the-outside/02_read_lines.py)

```python
"""Read lines and move back to the beginning of a file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

with open(folder / "sequence.txt", encoding="utf-8") as file:
    print(file.readline().strip())
    file.seek(0)
    for line in file:
        print(line.strip())
```

Run Laboratory 7.1 first to create `sequence.txt`.

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/02_read_lines.py
```

**Example output**

```text
ATGC
ATGC
GGCC
```

**Independent exercise.** Remove `seek(0)` and predict which lines will be displayed.

### Laboratory 7.3: Handle a missing file

**Objective.** Attempt to open a file that does not exist and display a helpful message instead of a traceback.

**Conceptual foundations and methodology.** Exception handling separates expected failures from successful execution. `FileNotFoundError` is a specific exception for an absent path. Catching this exception provides a useful message without suppressing unrelated errors such as programming mistakes.

**Implementation:** [03_missing_file.py](07-communicating-with-the-outside/03_missing_file.py)

```python
"""Handle a missing file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

try:
    with open(folder / "missing.fa", encoding="utf-8") as file:
        print(file.read())
except FileNotFoundError:
    print("The requested file was not found.")
```

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/03_missing_file.py
```

**Example output**

```text
The requested file was not found.
```

**Independent exercise.** Create the missing file temporarily and rerun the script to observe the successful branch.

### Laboratory 7.4: Read DNA sequences from a FASTA file

**Objective.** Read the supplied sample.fa file. Join multiline sequences and store each sequence with its identifier in a dictionary. Print the sequences and lengths.

**Conceptual foundations and methodology.** A FASTA header begins with `>` and is followed by one or more sequence lines. The parser uses the first whitespace-delimited header token as its identifier, appends subsequent lines to that record and rejects duplicate identifiers. Blank lines are ignored. The resulting dictionary preserves record boundaries; it does not validate the biological alphabet.

**Implementation:** [04_read_fasta.py](07-communicating-with-the-outside/04_read_fasta.py)

```python
"""Read DNA sequences from a FASTA file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

sequences = {}
name = None

with open(folder / "sample.fa", encoding="utf-8") as file:
    for line in file:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in sequences:
                raise ValueError("Duplicate FASTA identifier: " + name)
            sequences[name] = ""
        elif name is None:
            raise ValueError("Sequence appears before a FASTA header")
        else:
            sequences[name] += line

for name, dna in sequences.items():
    print(name, dna, len(dna))
```

Run `python3 generate_demo_data.py` before this laboratory.

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/04_read_fasta.py
```

**Example output**

```text
sample_1 ATGCGGTA 8
sample_2 CCGGTTAA 8
```

**Independent exercise.** Generate a third synthetic FASTA record spread over three lines and verify its sequence and total length.

### Laboratory 7.5: Read a filename from the command line

**Objective.** Write a program that accepts a filename from the terminal and prints its contents. Handle missing arguments and file errors.

**Conceptual foundations and methodology.** `sys.argv` contains the script name followed by command-line arguments. Checking its length prevents attempts to access a missing filename. `sys.exit()` with a message reports an error and a nonzero status. Quoting a filename in the shell protects spaces in the path.

**Implementation:** [show_file.py](07-communicating-with-the-outside/show_file.py)

```python
"""Read a filename from the command line."""

import sys

if len(sys.argv) != 2:
    sys.exit("Usage: python3 show_file.py FILE")

filename = sys.argv[1]
try:
    with open(filename, encoding="utf-8") as file:
        print(file.read(), end="")
except OSError as error:
    sys.exit(str(error))
```

Run `python3 generate_demo_data.py` before this laboratory.

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/show_file.py 07-communicating-with-the-outside/sample.fa
```

**Example output**

```text
>sample_1 first example
ATGC
GGTA
>sample_2 second example
CCGG
TTAA
```

**Independent exercise.** Run the script without an argument and with a nonexistent path; compare the messages and shell exit status.

### Laboratory 7.6: Filter FASTA records using command-line options

**Objective.** Write a command-line program that keeps FASTA sequences at or above a chosen minimum length. Add a help option using getopt.

**Conceptual foundations and methodology.** `getopt` separates options from positional arguments. `-l` requires a value, converted to an integer; `-h` displays usage. The script retains complete FASTA records whose lengths are at least the threshold. It is a record filter, not a trimming operation.

**Implementation:** [filter_fasta.py](07-communicating-with-the-outside/filter_fasta.py)

```python
"""Filter FASTA records using command-line options."""

import getopt
import sys

usage = "Usage: python3 filter_fasta.py [-l MIN_LENGTH] FILE"

try:
    options, files = getopt.getopt(sys.argv[1:], "hl:")
    settings = dict(options)
    if "-h" in settings:
        print(usage)
        sys.exit(0)
    if len(files) != 1:
        sys.exit(usage)
    minimum_length = int(settings.get("-l", 0))
    if minimum_length < 0:
        raise ValueError("Minimum length must be nonnegative")
except (getopt.GetoptError, ValueError) as error:
    sys.exit(str(error))

# Collect sequence lines belonging to each FASTA header.
records = {}
name = None
try:
    with open(files[0], encoding="utf-8") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError("Duplicate FASTA identifier: " + name)
                records[name] = ""
            elif name is None:
                raise ValueError("Missing FASTA header")
            else:
                records[name] += line
except (OSError, ValueError) as error:
    sys.exit(str(error))

# Display only sequences that meet the length requirement.
for name, dna in records.items():
    if len(dna) >= minimum_length:
        print(f">{name}\n{dna}")
```

Run `python3 generate_demo_data.py` before this laboratory. For usage information, run `python3 07-communicating-with-the-outside/filter_fasta.py -h`.

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/filter_fasta.py -l 8 07-communicating-with-the-outside/sample.fa
```

**Example output**

```text
>sample_1
ATGCGGTA
>sample_2
CCGGTTAA
```

**Independent exercise.** Run the filter with thresholds of 8 and 9, then explain why the second output is empty.

### Laboratory 7.7: Use standard input, output and error streams

**Objective.** Read a DNA sequence from standard input and print its length to standard output. Send an error to standard error when input is empty.

**Conceptual foundations and methodology.** Standard input, output and error are independent streams. Shell pipes connect one process’s output to another process’s input. Diagnostics sent to standard error need not contaminate a data stream redirected to a file. The example measures the length of stripped input; embedded newlines are not removed.

**Implementation:** [read_sequence.py](07-communicating-with-the-outside/read_sequence.py)

```python
"""Use standard input, output and error streams."""

import sys

sequence = sys.stdin.read().strip().upper()
if not sequence:
    sys.stderr.write("No sequence was provided.\n")
    sys.exit(1)
sys.stdout.write(f"Length: {len(sequence)}\n")
```

**Execution** (from the course directory):

```bash
printf 'ATGC' | python3 07-communicating-with-the-outside/read_sequence.py
```

**Example output**

```text
Length: 4
```

**Independent exercise.** Send empty input and inspect the exit code using `echo $?`; then redirect valid output to a file.

### Laboratory 7.8: Run an external program from Python

**Objective.** Run the external ls command from Python using subprocess and display its return code.

**Conceptual foundations and methodology.** `subprocess.run()` executes an external command from Python. Supplying arguments as a list avoids implicit shell expansion. `check=True` raises an exception if the command exits unsuccessfully. The listing depends on the working directory, so only the successful exit status is invariant in this example.

**Implementation:** [08_external_program.py](07-communicating-with-the-outside/08_external_program.py)

```python
"""Run an external program from Python."""

import subprocess

result = subprocess.run(["ls", "-l"], check=True)
print("Return code:", result.returncode)
```

**Execution** (from the course directory):

```bash
python3 07-communicating-with-the-outside/08_external_program.py
```

**Example output**

```text
[Directory listing varies with the working directory.]
Return code: 0
```

**Independent exercise.** Change the command to `pwd` and explain the relationship between its output and the current working directory.

## 8. Biopython

**Focus:** Biological computation and sequence database searches.

**Learning objectives:** Configure Biopython, explain nucleotide BLAST queries, and interpret alignment evidence and E-values.

### Laboratory 8.1: Install Biopython and check its version

**Objective.** Install Biopython and write a program that prints its installed version.

**Conceptual foundations and methodology.** Biopython provides libraries for biological sequence representation, file parsing and external analysis services. A virtual environment isolates the dependency from other projects. Inspecting `Bio.__version__` records the installed version for reproducibility.

**Implementation:** [01_biopython_version.py](08-biopython/01_biopython_version.py)

```python
"""Install Biopython and check its version."""

import Bio

print(Bio.__version__)
```

Install Biopython using the setup instructions above.

**Execution** (from the course directory):

```bash
python3 08-biopython/01_biopython_version.py
```

**Example output**

```text
1.86
(The installed version may differ.)
```

**Independent exercise.** Record the Python and Biopython versions used in your environment alongside the results of an analysis.

### Laboratory 8.2: Search for a DNA sequence using BLAST

**Objective.** Use Biopython to submit a suitable public DNA sequence in FASTA format to NCBI BLAST and save the XML response.

**Conceptual foundations and methodology.** BLAST searches sequence databases for local alignments. `blastn` compares a nucleotide query with a nucleotide database; `nt` is the specified database in this example. The request is submitted to an external NCBI service and XML is saved for later parsing. Use a single suitable publicly shareable query, follow service usage guidance, and record the database and search date. Never submit confidential data.

**Implementation:** [02_blast_search.py](08-biopython/02_blast_search.py)

```python
"""Search for a DNA sequence using BLAST."""

from pathlib import Path

folder = Path(__file__).resolve().parent

from Bio.Blast import NCBIWWW

if not (folder / "query.fa").is_file():
    raise SystemExit("Add a suitable public DNA sequence to query.fa first.")

with open(folder / "query.fa", encoding="utf-8") as file:
    query = file.read()

# Search nucleotide sequences against a nucleotide database.
with NCBIWWW.qblast("blastn", "nt", query, format_type="XML") as handle:
    with open(folder / "blast_results.xml", "w", encoding="utf-8") as output:
        output.write(handle.read())
```

Install Biopython and provide a single suitable public FASTA query at `08-biopython/query.fa`. Internet access is required.

**Execution** (from the course directory):

```bash
python3 08-biopython/02_blast_search.py
```

**Example output**

If the online request succeeds, the script writes `08-biopython/blast_results.xml`. No numerical outcome is specified; this online exercise was not executed.

**Independent exercise.** Choose a documented public nucleotide accession, record its provenance, and describe which evidence would be needed to interpret a match.

### Laboratory 8.3: Read BLAST results and find significant matches

**Objective.** Read the XML file from the previous problem and display alignments with E-values below 0.01, including the matching sequences.

**Conceptual foundations and methodology.** An alignment can contain multiple high-scoring segment pairs (HSPs). The parser iterates through each alignment and HSP, retaining E-values strictly below 0.01. An E-value estimates the number of chance hits at least as strong under the search model; it is not a probability that a species identification is correct. Evaluate coverage, identity, database composition and competing hits as well.

**Implementation:** [03_read_blast_results.py](08-biopython/03_read_blast_results.py)

```python
"""Read BLAST results and find significant matches."""

from pathlib import Path

folder = Path(__file__).resolve().parent

from Bio.Blast import NCBIXML

if not (folder / "blast_results.xml").is_file():
    raise SystemExit("Run the BLAST search in Problem 8.2 first.")

with open(folder / "blast_results.xml", encoding="utf-8") as file:
    record = NCBIXML.read(file)  # One query sequence

print("Number of alignments:", len(record.alignments))

threshold = 0.01
for alignment in record.alignments:
    for hsp in alignment.hsps:
        if hsp.expect < threshold:
            print("Sequence:", alignment.title)
            print("Subject length:", alignment.length)
            print("E-value:", hsp.expect)
            print("Query:  ", hsp.query)
            print("Match:  ", hsp.match)
            print("Subject:", hsp.sbjct)
            print()
```

Provide a single-query BLAST XML response at `08-biopython/blast_results.xml` before execution.

**Execution** (from the course directory):

```bash
python3 08-biopython/03_read_blast_results.py
```

**Example output**

The number of alignments and retained HSPs depends on the XML input. This exercise was not run against a real BLAST response.

**Independent exercise.** Compare thresholds of 0.01 and 0.001 on the same saved result, and report how the number of retained HSPs changes.

## 9. Final Project: DNA Sequence Analysis

**Status:** Completed as part of the course.  
**Language:** Python 3  
**Availability:** Technical overview only; assessed implementation is not distributed.

### Project overview

The completed coursework integrated foundational programming techniques into a modular command-line workflow for analysing multi-FASTA sequence records. This overview describes its computational architecture, methodological assumptions and limitations without reproducing the assessment or its implementation.

The program reads sequence records, calculates sequence lengths, searches for open reading frames (ORFs) and measures the frequency of repeated DNA patterns. The workflow separates the individual calculations into modules to support reuse and independent testing. The project uses standard Python features and does not require Biopython for these analyses.

### Project structure

The following diagram documents the architecture of the completed coursework. These assessment files are intentionally not included in the public repository. 

```text
final_project/
├── index.py          # Main program and user interaction
├── sequences.py      # FASTA file reader
├── numOfRecords.py   # Record counting
├── lenSeq.py         # Sequence length analysis
├── readFrame.py      # Reading frames and ORF detection
└── repeats.py        # DNA substring frequency analysis
```

### How the modules work

| Module | Function | Responsibility |
|---|---|---|
| `sequences.py` | `sequences()` | Reads the FASTA file and associates each sequence identifier with its DNA sequence. |
| `numOfRecords.py` | `numOfRecords()` | Counts FASTA records using their headers. |
| `lenSeq.py` | `seqLength()` | Calculates sequence lengths and reports the longest and shortest records, including ties. |
| `readFrame.py` | `complement()`, `reverse_complement()`, `readFrame()` | Constructs the reverse complement and searches reading frames for complete ORFs. |
| `repeats.py` | `findRepeats()` | Counts fixed-length DNA substrings and returns those occurring more than once. |
| `index.py` | Main script | Imports the modules, accepts user input, filters the results and displays the requested summaries. |

#### FASTA reading and sequence statistics

FASTA is a text format for storing biological sequences. A record contains a header with an identifier and one or more lines of sequence data. The parser joins the sequence lines belonging to each record and stores them in a dictionary, with the sequence identifier as the key.

The record-counting module reports the number of entries in the file. The length module uses the stored sequence strings to calculate their lengths and identify the longest and shortest sequences. The summary accounts for the possibility that several identifiers share the same extreme length.

#### Reading frames and open reading frames

A reading frame determines how a nucleotide sequence is divided into codons. The program searches three frames on the original strand and three on its reverse complement. The reverse complement is constructed using DNA base-pairing rules; simply reversing the original string would not represent the opposite strand correctly.

The ORF analysis searches for complete regions beginning with `ATG` and ending at the first in-frame `TAA`, `TAG` or `TGA`. It stores the strand, frame, start and end positions, length and nucleotide sequence for each region it reports. The main script then filters the results by the selected strand and frame and reports the longest ORF in the file or in a specified sequence.

The implementation uses one-based positions for reporting and includes the stop codon in the length. This is a computational search for potential coding regions, not experimental evidence that a region encodes a functional protein.

#### DNA repeat analysis

The repeat module uses a sliding-window approach to examine fixed-length substrings on the forward strand. Moving the window one base at a time allows overlapping occurrences to be counted. A frequency dictionary combines the counts across records without creating substrings across record boundaries.

The main program reports the maximum frequency, the patterns that share that frequency, and the number of distinct patterns tied for the maximum. It also allows a user to look up a particular repeated substring interactively. A substring occurring only once is not retained in the repeat dictionary.

### Analytical workflow and interpretation

```text
Multi-FASTA records
        |
        v
Parse records and preserve identifiers
        |
        +--> Record counts and sequence length summaries
        +--> Strand and reading-frame analysis
        +--> Sliding-window substring frequency analysis
        |
        v
Report results with coordinate and counting conventions
```

The workflow distinguishes codon-based searches, which advance in steps of three, from repeat searches, which advance one nucleotide at a time. Reverse-complement analysis extends the forward-strand search to three additional reading frames. Repeated substrings are counted on the forward strand only. The reported ORFs are sequence-based candidates rather than confirmed protein-coding genes.

The independent laboratories in Sections 5 and 7 provide public demonstrations of the underlying sequence and parsing methods. The project architecture is documented for educational context; it is not an executable assessment distribution.

### Implementation notes and limitations

- The ORF search version developed in this project retains the earliest start before an in-frame stop and skips nested starts in the same frame. This is sufficient for finding maximum lengths under that definition, but an exhaustive ORF enumeration would need to retain nested starts as well.
- Reverse-strand positions are measured on the reverse complement, not mapped back to the original FASTA coordinates.
- The complement function handles `A`, `T`, `C`, `G` and `N`; other ambiguity symbols need additional handling.
- The main script's maximum-ORF lookup returns the first maximum if multiple ORFs tie. The repeat and sequence-length summaries explicitly account for ties.
- The current command-line workflow exits if the selected frame has no complete ORF; separating the analyses would allow repeat analysis to continue independently.

### Integration of computational concepts

The project demonstrates how file parsing, dictionaries, nested iteration, coordinate conventions, modular design and summary statistics can be combined in a single sequence-analysis workflow. Reliable analysis depends on explicit definitions of the biological features being counted, consistent coordinate conventions and appropriate validation of input sequences.

## Reproducibility and academic integrity

The laboratories use independently prepared illustrative inputs and supplementary scripts. The original graded project, assessment questions, answer keys, lecture files and course datasets are excluded. The project overview documents completed coursework without distributing its implementation. The materials were developed with AI-assisted drafting and review and are not presented as original research findings. Third-party software and course concepts remain attributed to their respective authors and institutions. See [Coursera’s Terms of Use and Honor Code](https://www.coursera.org/about/terms).

## References

- Pertea, M., and Salzberg, S. L. *Python for Genomic Data Science*. Johns Hopkins University, Coursera. [Course page](https://www.coursera.org/learn/python-genomics).
- Python Software Foundation. [Python 3 documentation](https://docs.python.org/3/).
- Biopython Project. [Documentation](https://biopython.org/wiki/Documentation).
- National Center for Biotechnology Information. [BLAST](https://blast.ncbi.nlm.nih.gov/Blast.cgi).
- Johns Hopkins University. [Genomic Data Science Specialization](https://www.coursera.org/specializations/genomic-data-science).
