"""Laboratory 3.1: Store and update gene information using a list."""

gene_data = ["GENE1", 0.02, 0.001, 0.05]

print(gene_data[0])      # Gene name
print(gene_data[-1])     # Last measurement
print(gene_data[1:])     # All measurements

gene_data[0] = "GENE2"  # Update the gene name
print(gene_data)
