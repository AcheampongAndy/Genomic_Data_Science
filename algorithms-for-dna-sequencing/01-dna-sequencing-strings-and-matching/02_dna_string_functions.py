#!/usr/bin/env python3
"""Compare prefixes and reverse-complement DNA. Independent practice example."""

def common_prefix(first, second):
    result = ""
    for a, b in zip(first, second):
        if a != b:
            break
        result += a
    return result


def reverse_complement(dna):
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(pairs[base] for base in reversed(dna.upper()))


if __name__ == "__main__":
    print("Common prefix:", common_prefix("CGTAC", "CGTAG"))
    print("Reverse complement:", reverse_complement("TACGN"))
