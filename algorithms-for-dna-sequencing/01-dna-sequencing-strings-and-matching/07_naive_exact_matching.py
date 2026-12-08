#!/usr/bin/env python3
"""Find exact pattern matches. Independent practice example."""

def naive_match(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    hits = []
    alignments = comparisons = 0
    for offset in range(len(text) - len(pattern) + 1):
        alignments += 1
        for j, base in enumerate(pattern):
            comparisons += 1
            if base != text[offset + j]:
                break
        else:
            hits.append(offset)
    return hits, alignments, comparisons


if __name__ == "__main__":
    hits, alignments, comparisons = naive_match("TGT", "TGTGTACGTGT")
    print("Matches:", hits)
    print("Alignments:", alignments, "Comparisons:", comparisons)
