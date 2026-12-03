#!/usr/bin/env python3

from sequences import sequences



def seqLength(filename):
    dna_sequence = sequences(filename)
    
    seq_len = {}

    for seq in dna_sequence:
        seq_len[seq] = len(dna_sequence[seq])
    
    max_len = max(seq_len.values())
    min_len = min(seq_len.values())

    max_iden = []
    min_iden = []

    for iden, length in seq_len.items():
        if length == max_len:
            max_iden.append(iden)
        elif length == min_len:
            min_iden.append(iden)


    if len(max_iden) > 1 or len(min_iden) > 1:
        output1 = "The maximum sequences (%s) with value %d" %(max_iden, max_len)
        output2 = "The minimum sequences (%s) with value %d" %(min_iden, min_len)
    else:
        output1 = "The maximum sequence is %s with value %d" %(max_iden, max_len)
        output2 = "The minimum sequence is %s with value %d" %(min_iden, min_len)

    return [seq_len, output1, output2]
