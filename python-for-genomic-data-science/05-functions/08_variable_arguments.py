"""Laboratory 5.8: Pass a variable number of arguments."""

def total_length(*sequences):
    total = 0
    for dna in sequences:
        total += len(dna)
    return total

print(total_length("ATG", "GGCC", "TA"))
