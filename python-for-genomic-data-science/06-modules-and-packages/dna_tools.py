"""Reusable DNA functions for Laboratory 6.1."""

def gc_content(dna):
    dna = dna.upper()
    if not dna:
        return None
    return 100 * (dna.count("G") + dna.count("C")) / len(dna)
