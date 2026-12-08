#!/usr/bin/env python3
"""Measure a suffix-prefix overlap. Independent practice example."""

def overlap(first, second, minimum=1):
    if minimum < 1:
        raise ValueError("Minimum overlap must be positive")
    for size in range(min(len(first), len(second)), minimum - 1, -1):
        if first[-size:] == second[:size]:
            return size
    return 0


if __name__ == "__main__":
    a, b = "TTCGAT", "GATACC"
    print("A -> B:", overlap(a, b))
    print("B -> A:", overlap(b, a))
    print("Merged:", a + b[overlap(a, b):])
