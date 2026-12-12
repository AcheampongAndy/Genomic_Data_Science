"""Laboratory 5.1: Create a reusable GC content function."""

def gc_content(dna):
    """Return GC percentage among known A, C, G and T bases."""
    dna = dna.upper()
    known_bases = sum(dna.count(base) for base in "ACGT")
    if known_bases == 0:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / known_bases

print(gc_content("ATGCNN"))
print(gc_content("GGCC"))
