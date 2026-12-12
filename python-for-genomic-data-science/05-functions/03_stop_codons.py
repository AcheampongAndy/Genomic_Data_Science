"""Laboratory 5.3: Check for an in-frame stop codon."""

def has_stop_codon(dna, frame=0):
    stop_codons = {"TAA", "TAG", "TGA"}
    dna = dna.upper()
    for i in range(frame, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        if codon in stop_codons:
            return True
    return False

sequence = "ATGCCCTAA"
print(has_stop_codon(sequence))
print(has_stop_codon(sequence, 1))
print(has_stop_codon(frame=2, dna=sequence))
