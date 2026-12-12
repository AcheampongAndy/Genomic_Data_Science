"""Laboratory 4.3: Make a decision with more than two possibilities."""

dna = "atgnc"

if "N" in dna:
    print("Uppercase unknown base found")
elif "n" in dna:
    print("Lowercase unknown base found")
else:
    print("No unknown base found")
