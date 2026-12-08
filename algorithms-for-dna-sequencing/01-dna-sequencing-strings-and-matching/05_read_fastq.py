#!/usr/bin/env python3
"""Parse sequencing reads. Independent practice example."""

from pathlib import Path
import sys
from importlib import import_module
phred33 = import_module("04_phred_quality").phred33


def read_fastq(filename):
    records = []
    with open(filename) as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError("Incomplete FASTQ record")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("Invalid FASTQ record")
            seq = seq.rstrip("\r\n").upper()
            qual = qual.rstrip("\r\n")
            if not seq or len(seq) != len(qual):
                raise ValueError("Sequence and quality lengths differ or are empty")
            records.append((header[1:].strip(), seq, [phred33(c) for c in qual]))
    return records


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reads.fastq"
    for record in read_fastq(sys.argv[1] if len(sys.argv) > 1 else default):
        print(*record)
