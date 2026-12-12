"""Laboratory 5.6: Find the complement and reverse complement of DNA."""

def complement(dna):
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    letters = [pairs[base] for base in dna.upper()]
    return "".join(letters)

def reverse_complement(dna):
    return complement(dna)[::-1]

print(complement("ATGC"))
print(reverse_complement("ATGC"))
