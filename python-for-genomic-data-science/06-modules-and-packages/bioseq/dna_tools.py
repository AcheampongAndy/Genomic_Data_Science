"""DNA utilities used in Laboratory 6.3."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
