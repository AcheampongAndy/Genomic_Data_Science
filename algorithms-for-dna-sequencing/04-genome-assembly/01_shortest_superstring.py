#!/usr/bin/env python3
"""Search for a shortest common superstring. Independent practice example."""

from itertools import permutations
from pathlib import Path
from importlib import import_module
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / "03-edit-distance-alignment-and-overlaps"))
overlap = import_module("07_pairwise_overlap").overlap


def remove_contained(reads):
    unique = sorted(set(reads) - {""})
    return [read for read in unique if not any(read != other and read in other for other in unique)]


def shortest_superstring(reads):
    reads = remove_contained(reads)
    if len(reads) > 8:
        raise ValueError("Use at most eight noncontained reads in brute force")
    best = None
    for order in permutations(reads):
        result = ""
        for read in order:
            if read not in result:
                result += read[overlap(result, read):]
        if best is None or (len(result), result) < (len(best), best):
            best = result
    return best


if __name__ == "__main__":
    reads = ["TTCGA", "CGATT", "ATTGC", "CGA"]
    result = shortest_superstring(reads)
    assert all(read in result for read in reads)
    print("Superstring:", result)
    print("Length:", len(result))
