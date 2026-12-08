#!/usr/bin/env python3
"""Recover an edit alignment. Independent practice example."""

from importlib import import_module
edit_matrix = import_module("01_edit_distance").edit_matrix


def traceback(first, second):
    d = edit_matrix(first, second)
    i, j = len(first), len(second)
    a, b = [], []
    while i or j:
        if i and j and d[i][j] == d[i - 1][j - 1] + (first[i - 1] != second[j - 1]):
            a.append(first[i - 1]); b.append(second[j - 1])
            i -= 1; j -= 1
        elif i and d[i][j] == d[i - 1][j] + 1:
            a.append(first[i - 1]); b.append("-")
            i -= 1
        else:
            a.append("-"); b.append(second[j - 1])
            j -= 1
    return "".join(reversed(a)), "".join(reversed(b)), d[-1][-1]


if __name__ == "__main__":
    a, b, cost = traceback("ACGTCA", "ACTCA")
    print(a, b, sep="\n")
    print("Cost:", cost)
