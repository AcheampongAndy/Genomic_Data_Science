#!/usr/bin/env python3
"""Build a dictionary-based k-mer index. Independent practice example."""

def kmer_index(text, k):
    if k < 1:
        raise ValueError("k must be positive")
    index = {}
    for i in range(len(text) - k + 1):
        word = text[i:i + k]
        if word not in index:
            index[word] = []
        index[word].append(i)
    return index


if __name__ == "__main__":
    index = kmer_index("GATGATCGAT", 3)
    print("Index:", dict(sorted(index.items())))
    print("GAT offsets:", index.get("GAT", []))
