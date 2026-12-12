# Section 1: Overview of Python

Algorithm design and scientific computation

[Return to the complete tutorial](../README.md)

**Learning objectives:** Define computational inputs and outputs; express a scientific calculation as an algorithm; execute a Python script.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 1.1: Plan a program to calculate GC content

**Objective.** Plan a program to calculate the percentage of G and C bases in ATGCGCTA. Write the steps first, then turn them into a program.

**Conceptual foundations and methodology.** An algorithm specifies the input, operations and output independently of a programming language. For a sequence of length $L$, GC percentage is $100(n_G+n_C)/L$. Here four of the eight nucleotides are G or C. The denominator is the full sequence length; the example assumes unambiguous DNA.

**Implementation:** [01_plan_gc_content.py](01_plan_gc_content.py)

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

**Implementation:** [02_hello_genomics.py](02_hello_genomics.py)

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

