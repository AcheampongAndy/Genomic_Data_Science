#!/usr/bin/env python3


def complement(dna):
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    letters = [pairs[base] for base in dna.upper()]
    return "".join(letters)

def reverse_complement(dna):
    return complement(dna)[::-1]


stop_codons = {'TAA', 'TAG', 'TGA'}
ORF = {}
def readFrame(dna_seq):
    for seq_id in dna_seq:
        seq = dna_seq[seq_id]
        ORF[seq_id] = []
        seq = seq.upper()
        strand = ['F', 'R']
        for r in strand:
            if r == 'R':
                seq = reverse_complement(seq)
            for frame in range(3):
                next_start = frame
                for i in range(frame, len(seq) - 2, 3):
                    if i < next_start:
                        continue
                    codon = seq[i:i+3]

                    if codon == 'ATG':
                        j = i + 3
                        for k in range(j, len(seq) -2, 3):
                            codon = seq[k:k+3]
                            if codon in stop_codons:
                                ORF[seq_id].append({
                                    "strand": r,
                                    "frame": frame + 1,
                                    "start": i + 1,
                                    "end": k + 3,
                                    "length": len(seq[i:k+3]),
                                    "sequence": seq[i:k+3]})
                                next_start = k + 3
                                break
    return ORF

