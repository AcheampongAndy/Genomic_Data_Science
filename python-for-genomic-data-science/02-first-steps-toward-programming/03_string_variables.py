"""Laboratory 2.3: Work with text and variables."""

codon = "ATG"
sequence = "CCGTA"

print(codon + sequence)  # Join two strings
print(codon * 3)         # Repeat a string
print(codon in sequence) # Check if a string occurs in another

length = 4
new_length = length
new_length = new_length + 2
print(length, new_length)
