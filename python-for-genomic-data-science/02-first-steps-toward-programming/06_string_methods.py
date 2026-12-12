"""Laboratory 2.6: Search and modify a DNA string."""

dna = "atgcgcat"

print(dna.count("g"))    # Count G bases
print(dna.count("gc"))   # Count GC patterns
print(dna.upper())       # Convert to uppercase
print(dna.lower())       # Convert to lowercase
print(dna.find("gc"))    # First position of GC
print(dna.find("gc", 3)) # Search from position 3
print(dna.rfind("gc"))   # Last position of GC
print(dna.find("tt"))    # -1 means not found
print(dna.islower())     # Is the text lowercase?
print(dna.isupper())     # Is the text uppercase?
print(dna.replace("t", "u")) # Replace T with U in a new string
