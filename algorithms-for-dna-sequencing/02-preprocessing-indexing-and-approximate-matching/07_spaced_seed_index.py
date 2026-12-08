#!/usr/bin/env python3
"""Explore a spaced seed. Independent practice example."""

def spaced_index(text, positions):
    if not positions or sorted(set(positions)) != list(positions) or positions[0] < 0:
        raise ValueError("Use increasing nonnegative seed positions")
    span = positions[-1] + 1
    index = {}
    for i in range(len(text) - span + 1):
        seed = "".join(text[i + p] for p in positions)
        index.setdefault(seed, []).append(i)
    return index


if __name__ == "__main__":
    positions = [0, 2, 4]
    text = "ACGTATCGGACGTA"
    pattern = "ACGTA"
    seed = "".join(pattern[p] for p in positions)
    print("Seed:", seed)
    print("Candidates:", spaced_index(text, positions).get(seed, []))
