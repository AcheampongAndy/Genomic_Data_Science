#!/usr/bin/env python3
"""Use biological mismatch penalties. Independent practice example."""

def substitution_cost(a, b):
    if a == b:
        return 0
    if {a, b} in ({"A", "G"}, {"C", "T"}):
        return 2
    return 4


def global_cost(first, second, gap=5):
    if gap < 0 or set(first + second) - set("ACGT"):
        raise ValueError("Use uppercase ACGT and nonnegative gap cost")
    d = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    for i in range(len(first) + 1):
        d[i][0] = i * gap
    for j in range(len(second) + 1):
        d[0][j] = j * gap
    for i in range(1, len(first) + 1):
        for j in range(1, len(second) + 1):
            d[i][j] = min(d[i - 1][j] + gap, d[i][j - 1] + gap,
                          d[i - 1][j - 1] + substitution_cost(first[i - 1], second[j - 1]))
    return d[-1][-1]


if __name__ == "__main__":
    for second in ("AGTG", "GCTG", "ATG"):
        print("ACTG", second, "cost:", global_cost("ACTG", second))
