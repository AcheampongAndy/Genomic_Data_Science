"""Laboratory 4.8: Stop a loop at the first unexpected character."""

protein = "MKTQJXA"
allowed = "ACDEFGHIKLMNPQRSTVWY"

for base in protein:
    if base not in allowed:
        print("First unexpected character:", base)
        break
else:
    print("All characters are standard amino acids")
