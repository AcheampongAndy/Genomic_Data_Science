#!/usr/bin/env python3
"""Merge reads greedily. Independent practice example."""

from importlib import import_module
scs = import_module("01_shortest_superstring")
overlap = scs.overlap


def greedy_superstring(reads):
    pool = scs.remove_contained(reads)
    while len(pool) > 1:
        best, pair = -1, None
        for i, first in enumerate(pool):
            for j, second in enumerate(pool):
                if i != j:
                    size = overlap(first, second)
                    if size > best:
                        best, pair = size, (i, j)
        i, j = pair
        merged = pool[i] + pool[j][best:]
        pool = scs.remove_contained([read for k, read in enumerate(pool) if k not in (i, j)] + [merged])
    return pool[0] if pool else ""


if __name__ == "__main__":
    reads = ["TTCGA", "CGATT", "ATTGC", "CGA"]
    greedy = greedy_superstring(reads)
    exact = scs.shortest_superstring(reads)
    assert all(read in greedy for read in reads)
    print("Greedy:", greedy, len(greedy))
    print("Exact:", exact, len(exact))
