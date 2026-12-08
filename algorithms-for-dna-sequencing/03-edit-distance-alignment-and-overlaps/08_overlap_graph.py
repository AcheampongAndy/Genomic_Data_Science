#!/usr/bin/env python3
"""Build a directed overlap graph. Independent practice example."""

from importlib import import_module
overlap = import_module("07_pairwise_overlap").overlap


def overlap_graph(reads, minimum):
    edges = []
    for i, first in enumerate(reads):
        for j, second in enumerate(reads):
            if i != j:
                weight = overlap(first, second, minimum)
                if weight:
                    edges.append((i, j, weight))
    return edges


if __name__ == "__main__":
    reads = ["TTCGAT", "GATACC", "ACCGTA", "GTATTT"]
    for i, read in enumerate(reads):
        print(f"Read {i}: {read}")
    for i, j, weight in overlap_graph(reads, 3):
        print(f"{i} -> {j}: {weight} bases")
