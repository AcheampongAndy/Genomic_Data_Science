# Section 2: First Steps Toward Programming

Numerical operations, strings and nucleotide composition

[Return to the complete tutorial](../README.md)

**Learning objectives:** Distinguish data types, apply arithmetic and string operations, explain zero-based indexing, and format quantitative results.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 2.1: Use Python as a calculator

**Objective.** Use Python to add, subtract, multiply and divide 8 and 4. Also try powers, floor division, remainders and order of operations.

**Conceptual foundations and methodology.** The operators `+`, `-`, `*` and `/` perform arithmetic; `/` returns a floating-point result. `**` denotes exponentiation, `//` floor division and `%` remainder. Multiplication takes precedence over addition unless parentheses change the evaluation order. These operations are useful for estimating coverage, counting complete codons and computing proportions.

**Implementation:** [01_arithmetic.py](01_arithmetic.py)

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

**Implementation:** [02_data_types.py](02_data_types.py)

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

**Implementation:** [03_string_variables.py](03_string_variables.py)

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

**Implementation:** [04_print_text.py](04_print_text.py)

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

**Implementation:** [05_dna_slicing.py](05_dna_slicing.py)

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

**Implementation:** [06_string_methods.py](06_string_methods.py)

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

**Implementation:** [07_gc_content.py](07_gc_content.py)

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

**Implementation:** [08_gc_content_input.py](08_gc_content_input.py)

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

**Implementation:** [09_type_conversion.py](09_type_conversion.py)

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

**Implementation:** [10_output_formatting.py](10_output_formatting.py)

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

