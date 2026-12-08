#!/usr/bin/env python3
"""Find a high-scoring local match. Independent practice example."""

def local_alignment(first, second):
    d = [[0] * (len(second) + 1) for _ in range(len(first) + 1)]
    best, end_i, end_j = 0, 0, 0
    for i in range(1, len(first) + 1):
        for j in range(1, len(second) + 1):
            score = 2 if first[i - 1] == second[j - 1] else -1
            d[i][j] = max(0, d[i - 1][j - 1] + score,
                          d[i - 1][j] - 2, d[i][j - 1] - 2)
            if d[i][j] > best:
                best, end_i, end_j = d[i][j], i, j
    i, j = end_i, end_j
    a, b = [], []
    while d[i][j] > 0:
        score = 2 if first[i - 1] == second[j - 1] else -1
        if d[i][j] == d[i - 1][j - 1] + score:
            a.append(first[i - 1]); b.append(second[j - 1]); i -= 1; j -= 1
        elif d[i][j] == d[i - 1][j] - 2:
            a.append(first[i - 1]); b.append("-"); i -= 1
        else:
            a.append("-"); b.append(second[j - 1]); j -= 1
    return best, "".join(reversed(a)), "".join(reversed(b)), (i, end_i), (j, end_j)


if __name__ == "__main__":
    score, a, b, x, y = local_alignment("TTACGTC", "GGACGTAA")
    print("Score:", score)
    print(a, b, sep="\n")
    print("Half-open intervals:", x, y)
