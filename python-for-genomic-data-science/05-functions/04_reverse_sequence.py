"""Laboratory 5.4: Reverse a DNA sequence."""

def reverse_sequence(dna):
    return dna[::-1]

print(reverse_sequence("ATGC"))
print("ATGCCG"[::2])
