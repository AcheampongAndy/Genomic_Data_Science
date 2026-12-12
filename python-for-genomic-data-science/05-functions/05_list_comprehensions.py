"""Laboratory 5.5: Understand list comprehensions, split and join."""

lengths = [len(dna) for dna in ["ATG", "GGCC", "ATGCGA"]]
long_lengths = [length for length in lengths if length >= 4]
print(lengths)
print(long_lengths)

words = "sample1 ATGC".split()
print(words)
print("".join(["A", "T", "G", "C"]))
print("-".join(words))
