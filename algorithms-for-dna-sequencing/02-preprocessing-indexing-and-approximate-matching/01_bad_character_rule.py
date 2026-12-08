#!/usr/bin/env python3
"""Implement the bad-character rule. Independent practice example."""

def bad_character_search(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    last = {base: i for i, base in enumerate(pattern)}
    hits = []
    offset = comparisons = alignments = 0
    while offset <= len(text) - len(pattern):
        alignments += 1
        for j in range(len(pattern) - 1, -1, -1):
            comparisons += 1
            base = text[offset + j]
            if pattern[j] != base:
                offset += max(1, j - last.get(base, -1))
                break
        else:
            hits.append(offset)
            offset += 1
    return hits, alignments, comparisons


if __name__ == "__main__":
    print("Matches, alignments, comparisons:", bad_character_search("GATC", "TGGATCGATCT"))
