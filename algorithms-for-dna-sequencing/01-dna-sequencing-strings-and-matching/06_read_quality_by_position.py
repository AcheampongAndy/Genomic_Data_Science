#!/usr/bin/env python3
"""Summarize sequencing reads by position. Independent practice example."""

from collections import Counter
from pathlib import Path
from importlib import import_module
import sys
read_fastq = import_module("05_read_fastq").read_fastq


def position_summary(records):
    depth, gc, quality = Counter(), Counter(), Counter()
    histogram = Counter()
    for name, seq, scores in records:
        for i, (base, q) in enumerate(zip(seq, scores)):
            depth[i] += 1
            gc[i] += base in "GC"
            quality[i] += q
            histogram[q] += 1
    return histogram, [(i, depth[i], gc[i] / depth[i], quality[i] / depth[i])
                       for i in sorted(depth)]


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "data" / "reads.fastq"
    hist, rows = position_summary(read_fastq(sys.argv[1] if len(sys.argv) > 1 else default))
    print("Quality histogram:", dict(sorted(hist.items())))
    print("Index depth GC_fraction mean_Q")
    for i, depth, gc, mean in rows:
        print(f"{i:5d} {depth:5d} {gc:11.3f} {mean:6.2f}")
