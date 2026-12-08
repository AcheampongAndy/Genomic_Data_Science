#!/usr/bin/env python3
"""Count substitutions. Independent practice example."""

def hamming(first, second):
    if len(first) != len(second):
        raise ValueError("Hamming distance requires equal lengths")
    return sum(a != b for a, b in zip(first, second))


def approximate_scan(pattern, text, limit):
    if not pattern or limit < 0:
        raise ValueError("Invalid pattern or mismatch limit")
    hits = []
    for i in range(len(text) - len(pattern) + 1):
        if hamming(pattern, text[i:i + len(pattern)]) <= limit:
            hits.append(i)
    return hits


if __name__ == "__main__":
    print("Distance:", hamming("TCGATA", "TCCACA"))
    print("Approximate hits:", approximate_scan("GCTA", "GCTAGCTTACCTA", 1))
