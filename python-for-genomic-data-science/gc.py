#!/usr/bin/python3

"""
This is my first Python program in this course
It completes the GC content of a DNA sequence.
"""

# get the DNA sequence
dna = 'acgctcgcgcggcgatagctagtcgatcggcgcgcttttttttaaaaaattttaag'

num_c = dna.count('c')  # count C's in the DNA sequence

num_g = dna.count('g') # count G's in the DNA sequence

dna_len = len(dna) # get the lenght of the DNA sequence

gc_percent = (num_c + num_g) * 100 / dna_len # compute the gc percentage

print(f"GC content: {gc_percent:.2f} %") # print GC% to screen

