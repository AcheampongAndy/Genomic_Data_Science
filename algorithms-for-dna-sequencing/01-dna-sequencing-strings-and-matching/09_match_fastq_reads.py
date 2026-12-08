#!/usr/bin/env python3
"""Search a reference for FASTQ reads. Independent practice example."""

from pathlib import Path
from importlib import import_module
import sys
read_fasta = import_module("03_parse_fasta").read_fasta
read_fastq = import_module("05_read_fastq").read_fastq
reverse_complement = import_module("02_dna_string_functions").reverse_complement
naive_match = import_module("07_naive_exact_matching").naive_match

if __name__ == "__main__":
    data = Path(__file__).resolve().parents[1] / "data"
    if len(sys.argv) not in (1, 3):
        sys.exit("Usage: python3 09_match_fastq_reads.py [reference.fasta reads.fastq]")
    ref, fq = sys.argv[1:] if len(sys.argv) == 3 else (data / "reference.fasta", data / "reads.fastq")
    genome = read_fasta(ref)
    for name, read, qualities in read_fastq(fq):
        hits = []
        for ref_id, seq in genome.items():
            for strand, pattern in [("+", read), ("-", reverse_complement(read))]:
                for start in naive_match(pattern, seq)[0]:
                    hits.append((ref_id, strand, start))
        print(name, hits if hits else "no exact match")
