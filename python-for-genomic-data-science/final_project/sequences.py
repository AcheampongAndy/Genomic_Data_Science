#!/usr/bin/env python3

"""
This program return the number of dna sequences in a fasta file.
"""

def sequences(filename):
    # Defining empty dictionary, to use later
    sequences = {}

    # Opening the file to work with
    with open(filename, encoding='utf-8') as file:

        for line in file:
            line = line.strip()

            if line.startswith('>'):
                name = line[1:].split()[0]

                if name not in sequences:
                    sequences[name] = ''
                else:
                    raise ValueError("The sequence exits %s" % name)
            else:
                sequences[name] += line
    return sequences
