#!/usr/bin/env python3
"""Build a de Bruijn multigraph. Independent practice example."""

from collections import Counter


def debruijn(kmers):
    kmers = list(kmers)
    if not kmers:
        return set(), []
    k = len(kmers[0])
    if k < 2 or any(len(word) != k for word in kmers):
        raise ValueError("Use equal-length k-mers with k >= 2")
    nodes, edges = set(), []
    for word in kmers:
        start, end = word[:-1], word[1:]
        nodes.update((start, end))
        edges.append((start, end))
    return nodes, edges


if __name__ == "__main__":
    seq, k = "TACGACGTT", 3
    nodes, edges = debruijn(seq[i:i + k] for i in range(len(seq) - k + 1))
    print("Nodes:", sorted(nodes))
    for (a, b), count in sorted(Counter(edges).items()):
        print(f"{a} -> {b}: {count}")
