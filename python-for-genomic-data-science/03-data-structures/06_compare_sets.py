"""Laboratory 3.6: Compare gene annotations using sets."""

gene_a = {"DNA repair", "cell cycle", "DNA repair"}
gene_b = {"DNA repair", "recombination"}

print(sorted(gene_a))           # Duplicate removed
print(sorted(gene_a | gene_b))  # All unique terms (union)
print(sorted(gene_a & gene_b))  # Shared terms (intersection)
print(sorted(gene_a - gene_b))  # Terms found only in gene_a
