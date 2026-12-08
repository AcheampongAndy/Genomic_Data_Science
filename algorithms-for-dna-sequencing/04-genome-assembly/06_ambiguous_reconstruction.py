#!/usr/bin/env python3
"""Compare alternative assemblies. Independent practice example."""

from importlib import import_module
kmer_counts = import_module("03_repeat_ambiguity").kmer_counts

if __name__ == "__main__":
    a, b = "ACAGACA", "AGACACA"
    print("Assembly A:", a)
    print("Assembly B:", b)
    print("Same 2-mer multiset:", kmer_counts(a, 2) == kmer_counts(b, 2))
    print("Same 4-mer multiset:", kmer_counts(a, 4) == kmer_counts(b, 4))
