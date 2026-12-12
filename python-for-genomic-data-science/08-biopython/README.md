# Section 8: Biopython

Biological computation and sequence database searches

[Return to the complete tutorial](../README.md)

**Learning objectives:** Configure Biopython, explain nucleotide BLAST queries, and interpret alignment evidence and E-values.

Execute the commands from the course root after completing the [laboratory setup](../README.md#laboratory-setup-and-execution).

### Laboratory 8.1: Install Biopython and check its version

**Objective.** Install Biopython and write a program that prints its installed version.

**Conceptual foundations and methodology.** Biopython provides libraries for biological sequence representation, file parsing and external analysis services. A virtual environment isolates the dependency from other projects. Inspecting `Bio.__version__` records the installed version for reproducibility.

**Implementation:** [01_biopython_version.py](01_biopython_version.py)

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

**Implementation:** [02_blast_search.py](02_blast_search.py)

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

**Implementation:** [03_read_blast_results.py](03_read_blast_results.py)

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

