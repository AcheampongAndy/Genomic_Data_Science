"""Laboratory 4.2: Work with comparison and logical operators."""

dna = "ATGCN"
print(len(dna) >= 5)
print("A" == "a")
print("AT" != "GC")
print("A" < "C")
print("AT" in dna)
print("T" not in dna)
print("A" in dna and "G" in dna)
print("N" in dna or "n" in dna)
print(not dna.islower())

alphabet = ["A", "C", "G", "T"]
copy_alphabet = alphabet[:]
print(alphabet == copy_alphabet)  # Same contents: True
print(alphabet is copy_alphabet)  # Same object: False
