#!/usr/bin/env python3
"""Compute edit distance with dynamic programming. Independent practice example."""

def edit_matrix(first, second):
    rows, cols = len(first) + 1, len(second) + 1
    d = [[0] * cols for _ in range(rows)]
    for i in range(rows):
        d[i][0] = i
    for j in range(cols):
        d[0][j] = j
    for i in range(1, rows):
        for j in range(1, cols):
            deletion = d[i - 1][j] + 1
            insertion = d[i][j - 1] + 1
            substitution = d[i - 1][j - 1] + (first[i - 1] != second[j - 1])
            d[i][j] = min(deletion, insertion, substitution)
    return d


def edit_distance(first, second):
    return edit_matrix(first, second)[-1][-1]


if __name__ == "__main__":
    d = edit_matrix("GATCA", "GTCCA")
    for row in d:
        print(row)
    print("Edit distance:", d[-1][-1])
