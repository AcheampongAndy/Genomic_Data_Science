"""Laboratory 5.7: Use a translation table to complement DNA."""

def complement(dna):
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return dna.translate(table)

print(complement("AtGcN"))
