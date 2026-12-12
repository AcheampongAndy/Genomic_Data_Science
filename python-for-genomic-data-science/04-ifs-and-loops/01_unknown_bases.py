"""Laboratory 4.1: Check whether a DNA sequence contains unknown bases."""

dna = "ATGCNNA"

if "N" in dna:
    print("Unknown bases:", dna.count("N"))
else:
    print("No unknown bases")
