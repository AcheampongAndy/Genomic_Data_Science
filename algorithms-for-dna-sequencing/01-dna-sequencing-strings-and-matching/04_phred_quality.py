#!/usr/bin/env python3
"""Interpret base quality scores. Independent practice example."""

def phred33(character):
    if len(character) != 1 or not 33 <= ord(character) <= 126:
        raise ValueError("Invalid Phred+33 character")
    return ord(character) - 33


def error_probability(q):
    return 10 ** (-q / 10)


if __name__ == "__main__":
    for character in "I5!":
        q = phred33(character)
        print(f"{character}: Q={q}, error probability={error_probability(q):.4g}")
