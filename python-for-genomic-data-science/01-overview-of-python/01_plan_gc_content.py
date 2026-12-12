"""Laboratory 1.1: Plan a program to calculate GC content."""

dna = "ATGCGCTA"
# Count G and C, then divide by the sequence length.
gc_count = dna.count("G") + dna.count("C")
percentage = 100 * gc_count / len(dna)
print(f"{percentage:.1f}%")
