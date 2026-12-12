"""Laboratory 2.8: Ask the user to enter a DNA sequence."""

dna = input("Enter a DNA sequence: ").strip().upper()
if not dna:
    raise SystemExit("Please enter a nonempty DNA sequence.")

gc_percentage = 100 * (dna.count("G") + dna.count("C")) / len(dna)

print(f"GC content: {gc_percentage:.2f}%")
