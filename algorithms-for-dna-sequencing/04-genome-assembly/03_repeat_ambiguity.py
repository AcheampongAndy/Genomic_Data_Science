#!/usr/bin/env python3
"""Explore why repeats complicate assembly. Independent practice example."""

from collections import Counter


def kmer_counts(seq, k):
    if k < 1:
        raise ValueError("k must be positive")
    return Counter(seq[i:i + k] for i in range(len(seq) - k + 1))


if __name__ == "__main__":
    a = kmer_counts("ACACAC", 3)
    b = kmer_counts("ACACACAC", 3)
    print("First counts:", dict(a))
    print("Second counts:", dict(b))
    print("Same distinct k-mers:", set(a) == set(b))
