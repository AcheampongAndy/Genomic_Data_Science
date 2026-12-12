"""Laboratory 2.7: Calculate the GC content of a DNA sequence."""

dna = "ATGCGCTA"

# Count guanine and cytosine bases
number_g = dna.count("G")
number_c = dna.count("C")

# Convert the fraction into a percentage
gc_percentage = 100 * (number_g + number_c) / len(dna)
print(gc_percentage)
