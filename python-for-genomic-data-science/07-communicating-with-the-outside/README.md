# Section 7: Communicating with the Outside

File processing and command-line workflows

[Return to the complete tutorial](../README.md)

**Learning objectives:** Read and write text and FASTA records, handle input errors, filter records and connect command-line processes.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 7.1: Write, read and append to a text file

**Objective.** Write ATGC into a text file, append GGCC on another line, and read the file back.

**Conceptual foundations and methodology.** File modes determine how data are accessed: `w` creates or truncates, `a` appends and `r` reads. A `with` block closes the file automatically. `Path(__file__).resolve().parent` anchors the file path to the script location rather than the current terminal directory.

**Implementation:** [01_write_read_append.py](01_write_read_append.py)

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

**Implementation:** [02_read_lines.py](02_read_lines.py)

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

**Implementation:** [03_missing_file.py](03_missing_file.py)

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

**Implementation:** [04_read_fasta.py](04_read_fasta.py)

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

**Implementation:** [show_file.py](show_file.py)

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

**Implementation:** [filter_fasta.py](filter_fasta.py)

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

**Implementation:** [read_sequence.py](read_sequence.py)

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

**Implementation:** [08_external_program.py](08_external_program.py)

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

