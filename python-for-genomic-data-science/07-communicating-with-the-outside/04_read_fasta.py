"""Laboratory 7.4: Read DNA sequences from a FASTA file."""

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
