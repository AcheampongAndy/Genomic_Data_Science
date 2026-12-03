#!/usr/bin/env python3

from numOfRecords import numOfRecords
from lenSeq import seqLength
from sequences import sequences
from readFrame import readFrame
import sys

if len(sys.argv) != 2:
    sys.exit("Provide the fasta file")

filename = sys.argv[1]

# Number of records
num_of_records = numOfRecords(filename)

print(num_of_records)

# Length of DNA sequences
seq = seqLength(filename)

for item in seq[0]:
    print('The length of %s is %d' % (item, seq[0][item]))

print(seq[1])
print(seq[2])

# Read DNA sequences
dna_seq = sequences(filename)

# Identify ORFs
frame = readFrame(dna_seq)

# Ask the user for a reading frame
reading_frame = input("Enter reading frame (1, 2 or 3): ")

if reading_frame not in ["1", "2", "3"]:
    sys.exit("Invalid reading frame")

reading_frame = int(reading_frame)

# Store ORFs in the selected forward reading frame
selected_ORFs = []

for seq_id in frame:

    for orf in frame[seq_id]:

        if orf["strand"] == "F" and orf["frame"] == reading_frame:

            selected_ORFs.append((seq_id, orf))

# Check if any ORFs were found
if not selected_ORFs:
    sys.exit("No ORFs found in the selected reading frame")

# Find the longest ORF in the file
longest_ORF = max(
    selected_ORFs,
    key=lambda item: item[1]["length"]
)

print("\n===== ORF ANALYSIS =====")

print("Reading frame: %d" % reading_frame)

print("Total number of ORFs: %d" % len(selected_ORFs))

print("Length of longest ORF: %d" % longest_ORF[1]["length"])

print("Sequence identifier: %s" % longest_ORF[0])

print("Starting position: %d" % longest_ORF[1]["start"])

print("Ending position: %d" % longest_ORF[1]["end"])

# Find the longest ORF for a given identifier
identifier = input("\nEnter sequence identifier: ")

identifier_ORFs = []

for seq_id, orf in selected_ORFs:

    if seq_id == identifier:

        identifier_ORFs.append(orf)

if identifier_ORFs:

    longest = max(
        identifier_ORFs,
        key=lambda item: item["length"]
    )

    print("\n===== SEQUENCE ORF ANALYSIS =====")

    print("Sequence identifier: %s" % identifier)

    print("Reading frame: %d" % reading_frame)

    print("Number of ORFs: %d" % len(identifier_ORFs))

    print("Longest ORF length: %d" % longest["length"])

    print("Starting position: %d" % longest["start"])

    print("Ending position: %d" % longest["end"])

else:

    print("No ORFs found for this identifier")
