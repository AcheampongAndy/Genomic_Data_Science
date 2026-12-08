#!/usr/bin/env python3
"""Combine bad-character and good-suffix shifts. Independent practice example."""

def suffix_shifts(pattern):
    m = len(pattern)
    shifts = []
    # j is the index at which the comparison failed; -1 means full match.
    for j in range(-1, m):
        for shift in range(1, m + 1):
            consistent = True
            for old in range(max(j + 1, shift), m):
                if pattern[old] != pattern[old - shift]:
                    consistent = False
                    break
            if j >= shift and pattern[j - shift] == pattern[j]:
                consistent = False
            if consistent:
                shifts.append(shift)
                break
    return shifts


def boyer_moore(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    last = {base: i for i, base in enumerate(pattern)}
    good = suffix_shifts(pattern)
    hits = []
    offset = comparisons = alignments = 0
    while offset <= len(text) - len(pattern):
        alignments += 1
        for j in range(len(pattern) - 1, -1, -1):
            comparisons += 1
            base = text[offset + j]
            if pattern[j] != base:
                bad = max(1, j - last.get(base, -1))
                offset += max(bad, good[j + 1])
                break
        else:
            hits.append(offset)
            offset += good[0]
    return hits, alignments, comparisons


if __name__ == "__main__":
    print("Matches, alignments, comparisons:", boyer_moore("ACGAC", "TTACGACGACGGACGAC"))
