# Section 5: Functions

Reusable sequence-analysis routines

[Return to the complete tutorial](../README.md)

**Learning objectives:** Define parameters and return values; compare GC-content conventions; implement reading-frame and strand operations.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 5.1: Create a reusable GC content function

**Objective.** Write a reusable function to calculate GC content using only known A, C, G and T bases in the denominator. Try ATGCNN and GGCC.

**Conceptual foundations and methodology.** A function separates inputs, calculation and returned output. This version defines GC percentage among known A/C/G/T positions, unlike the earlier full-length definition. For `ATGCNN`, the known-base denominator is 4, giving 50%; dividing by all six positions would instead give 33.33%. Returning `None` for no known bases avoids an undefined percentage.

**Implementation:** [01_gc_content_function.py](01_gc_content_function.py)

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

**Implementation:** [02_variable_scope.py](02_variable_scope.py)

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

**Implementation:** [03_stop_codons.py](03_stop_codons.py)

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

**Implementation:** [04_reverse_sequence.py](04_reverse_sequence.py)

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

**Implementation:** [05_list_comprehensions.py](05_list_comprehensions.py)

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

**Implementation:** [06_reverse_complement.py](06_reverse_complement.py)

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

**Implementation:** [07_translation_table.py](07_translation_table.py)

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

**Implementation:** [08_variable_arguments.py](08_variable_arguments.py)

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

