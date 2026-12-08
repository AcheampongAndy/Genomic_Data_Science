#!/usr/bin/env python3
"""Read a reference FASTA file. Independent practice example."""

from collections import Counter
from pathlib import Path
import sys


def read_fasta(filename):
    records = {}
    name = None
    with open(filename) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields or fields[0] in records:
                    raise ValueError("Missing or duplicate FASTA identifier")
                name = fields[0]
                records[name] = []
            else:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                records[name].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reference.fasta"
    records = read_fasta(sys.argv[1] if len(sys.argv) > 1 else default)
    for name, dna in records.items():
        print(name, len(dna), dict(sorted(Counter(dna).items())))
