#!/usr/bin/env python3
"""Match a pattern with gaps allowed. Independent practice example."""

def best_substring(pattern, text):
    if not pattern:
        raise ValueError("Empty pattern")
    d = [[0] * (len(text) + 1) for _ in range(len(pattern) + 1)]
    for i in range(1, len(pattern) + 1):
        d[i][0] = i
        for j in range(1, len(text) + 1):
            d[i][j] = min(d[i - 1][j] + 1, d[i][j - 1] + 1,
                          d[i - 1][j - 1] + (pattern[i - 1] != text[j - 1]))
    best = min(d[-1])
    ends = [j for j, cost in enumerate(d[-1]) if cost == best]
    return best, ends


if __name__ == "__main__":
    cost, ends = best_substring("GACTA", "TTGACCTAAG")
    print("Minimum edit cost:", cost)
    print("Exclusive end offsets:", ends)
