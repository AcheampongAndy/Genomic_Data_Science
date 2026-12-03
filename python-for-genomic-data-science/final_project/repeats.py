#!/usr/bin/env python3


def findRepeats(dna_seq, n):

    repeats = {}

    if n <= 0:
        raise ValueError("Repeat length must be positive")

    for seq_id in dna_seq:

        seq = dna_seq[seq_id].upper()

        for i in range(len(seq) - n + 1):

            substring = seq[i:i+n]

            if substring in repeats:
                repeats[substring] += 1
            else:
                repeats[substring] = 1

    actual_repeats = {}

    for substring in repeats:

        if repeats[substring] > 1:

            actual_repeats[substring] = repeats[substring]

    return actual_repeats
