#!/usr/bin/env python3
"""Find approximate matches using exact seeds. Independent practice example."""

from importlib import import_module
hamming_module = import_module("08_hamming_distance")
kmer_index = import_module("04_kmer_hash_index").kmer_index


def seed_match(pattern, text, limit):
    if not 0 <= limit < len(pattern):
        raise ValueError("Require 0 <= limit < pattern length")
    blocks = limit + 1
    candidates = set()
    indexes = {}
    for block in range(blocks):
        left = block * len(pattern) // blocks
        right = (block + 1) * len(pattern) // blocks
        seed = pattern[left:right]
        k = len(seed)
        if k not in indexes:
            indexes[k] = kmer_index(text, k)
        for hit in indexes[k].get(seed, []):
            start = hit - left
            if 0 <= start <= len(text) - len(pattern):
                candidates.add(start)
    return sorted(start for start in candidates
                  if hamming_module.hamming(pattern, text[start:start + len(pattern)]) <= limit)


if __name__ == "__main__":
    p, t = "GCTACG", "GCTTCGTTGCTACA"
    hits = seed_match(p, t, 2)
    assert hits == hamming_module.approximate_scan(p, t, 2)
    print("Verified hits:", hits)
