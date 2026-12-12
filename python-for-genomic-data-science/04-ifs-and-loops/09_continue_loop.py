"""Laboratory 4.9: Skip unwanted characters using continue."""

protein = "MKTQJXA"
allowed = "ACDEFGHIKLMNPQRSTVWY"
cleaned = ""

for amino_acid in protein:
    if amino_acid not in allowed:
        continue
    cleaned += amino_acid

print(cleaned)
