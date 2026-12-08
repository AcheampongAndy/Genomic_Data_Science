#!/usr/bin/env python3
"""Search an ordered k-mer index. Independent practice example."""

from bisect import bisect_left


def build_index(text, k):
    if k < 1:
        raise ValueError("k must be positive")
    return sorted((text[i:i + k], i) for i in range(len(text) - k + 1))


def lookup(index, word):
    start = bisect_left(index, (word, -1))
    hits = []
    while start < len(index) and index[start][0] == word:
        hits.append(index[start][1])
        start += 1
    return hits


if __name__ == "__main__":
    index = build_index("GATGATCGAT", 3)
    print("Sorted index:", index)
    print("GAT offsets:", lookup(index, "GAT"))
