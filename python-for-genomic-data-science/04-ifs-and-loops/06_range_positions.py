"""Laboratory 4.6: Understand range and sequence positions."""

print(list(range(4)))
print(list(range(2, 6)))
print(list(range(0, 9, 3)))

dna = "ATGC"
for i in range(len(dna)):
    print(i, dna[i])
