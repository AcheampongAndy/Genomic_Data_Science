#!/usr/bin/env python3
"""Verify an indexed seed match. Independent practice example."""

from importlib import import_module
kmer_index = import_module("04_kmer_hash_index").kmer_index


def indexed_match(pattern, text, k):
    if not 1 <= k <= len(pattern):
        raise ValueError("Choose 1 <= k <= pattern length")
    index = kmer_index(text, k)
    candidates = index.get(pattern[:k], [])
    hits = []
    for start in candidates:
        if text[start:start + len(pattern)] == pattern:
            hits.append(start)
    return hits


if __name__ == "__main__":
    print("Exact matches:", indexed_match("GATCG", "GATGATCGATCG", 3))
