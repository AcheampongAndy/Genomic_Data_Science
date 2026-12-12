"""Laboratory 4.7: Detect unexpected protein characters."""

protein = "MKTQJXA"
standard_amino_acids = "ACDEFGHIKLMNPQRSTVWY"

for i in range(len(protein)):
    if protein[i] not in standard_amino_acids:
        print(protein[i], "at position", i)
