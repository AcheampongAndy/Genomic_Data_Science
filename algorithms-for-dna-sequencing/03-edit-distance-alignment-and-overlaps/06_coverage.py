#!/usr/bin/env python3
"""Calculate sequencing coverage. Independent practice example."""

def coverage(genome_length, placements):
    if genome_length <= 0:
        raise ValueError("Genome length must be positive")
    depth = [0] * genome_length
    for start, length in placements:
        if start < 0 or length < 0 or start + length > genome_length:
            raise ValueError("Read is outside reference")
        for i in range(start, start + length):
            depth[i] += 1
    return depth, sum(depth) / genome_length


if __name__ == "__main__":
    depth, mean = coverage(10, [(0, 4), (2, 5), (7, 3)])
    print("Depth:", depth)
    print("Mean coverage:", mean)
