#!/usr/bin/env python3
"""Simulate reads and align them exactly. Independent practice example."""

import random
from importlib import import_module
naive_match = import_module("07_naive_exact_matching").naive_match


def simulate(genome, length, count, error_rate=0.0, seed=17):
    if not 0 < length <= len(genome) or not 0 <= error_rate <= 1 or count < 0:
        raise ValueError("Invalid simulation settings")
    rng = random.Random(seed)
    reads = []
    for _ in range(count):
        start = rng.randrange(len(genome) - length + 1)
        read = list(genome[start:start + length])
        for i, base in enumerate(read):
            if rng.random() < error_rate:
                read[i] = rng.choice([b for b in "ACGT" if b != base])
        reads.append((start, "".join(read)))
    return reads


if __name__ == "__main__":
    genome = "TACGTGCTAGCTTACGATGGCATGT"
    for rate in (0.0, 0.15):
        reads = simulate(genome, 7, 12, rate)
        found = sum(start in naive_match(read, genome)[0] for start, read in reads)
        print(f"Error rate {rate}: true position recovered for {found}/{len(reads)} reads")
