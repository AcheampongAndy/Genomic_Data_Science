"""Laboratory 3.7: Store sequences by name using a dictionary."""

motifs = {"motif_1": "ATG", "motif_2": "TATA"}

print(motifs["motif_1"])
print("motif_3" in motifs)
print(motifs.get("motif_3", "Not found"))

motifs["motif_3"] = "CGCG"    # Add
motifs["motif_1"] = "ATGC"    # Update
motifs.update({"motif_4": "GGAA", "motif_5": "TTAA"})
del motifs["motif_2"]

print(len(motifs))
print(list(motifs.keys()))
print(list(motifs.values()))
print(sorted(motifs))
