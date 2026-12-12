# Section 4: Ifs and Loops

Control flow and sequence scanning

[Return to the complete tutorial](../README.md)

**Learning objectives:** Construct branching logic and iterative searches, report positions, and distinguish early termination from skipping iterations.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 4.1: Check whether a DNA sequence contains unknown bases

**Objective.** Check whether ATGCNNA contains N, a symbol for an unknown base. If it does, count the unknown bases.

**Conceptual foundations and methodology.** An `if` statement evaluates a Boolean condition and executes its indented block only when the condition is true. Here `N` denotes an unknown or unspecified nucleotide. Counting unknown symbols provides a basic sequence-quality summary, but is not equivalent to a sequencing error estimate.

**Implementation:** [01_unknown_bases.py](01_unknown_bases.py)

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

**Implementation:** [02_logical_operators.py](02_logical_operators.py)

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

**Implementation:** [03_if_elif_else.py](03_if_elif_else.py)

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

**Implementation:** [04_find_gt.py](04_find_gt.py)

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

**Implementation:** [05_sequence_lengths.py](05_sequence_lengths.py)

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

**Implementation:** [06_range_positions.py](06_range_positions.py)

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

**Implementation:** [07_validate_protein.py](07_validate_protein.py)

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

**Implementation:** [08_break_loop.py](08_break_loop.py)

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

**Implementation:** [09_continue_loop.py](09_continue_loop.py)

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

**Implementation:** [10_prime_numbers.py](10_prime_numbers.py)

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

**Implementation:** [11_pass_statement.py](11_pass_statement.py)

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

