#!/usr/bin/env python3
"""Measure matching work. Independent practice example."""

from pathlib import Path
import sys
from importlib import import_module
sys.path.append(str(Path(__file__).resolve().parents[1] / "01-dna-sequencing-strings-and-matching"))
naive = import_module("07_naive_exact_matching").naive_match
bad = import_module("01_bad_character_rule").bad_character_search
bm = import_module("02_boyer_moore").boyer_moore

if __name__ == "__main__":
    text = "T" * 35 + "ACGACGAC" + "G" * 20 + "ACGAC"
    pattern = "ACGAC"
    expected = naive(pattern, text)[0]
    for name, search in [("Naive", naive), ("Bad character", bad), ("Boyer-Moore", bm)]:
        hits, alignments, comparisons = search(pattern, text)
        assert hits == expected
        print(name, hits, "alignments:", alignments, "comparisons:", comparisons)
