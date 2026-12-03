#!/usr/bin/env python3

from repeats import findRepeats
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

# Ask the user for a strand
strand = input("Enter strand (F or R): ").upper()

if strand not in ["F", "R"]:
    sys.exit("Invalid strand")

# Ask the user for a reading frame
reading_frame = input("Enter reading frame (1, 2 or 3): ")

if reading_frame not in ["1", "2", "3"]:
    sys.exit("Invalid reading frame")

reading_frame = int(reading_frame)

# Store ORFs in the selected strand and reading frame
selected_ORFs = []

for seq_id in frame:

    for orf in frame[seq_id]:

        if orf["strand"] == strand and orf["frame"] == reading_frame:

            selected_ORFs.append((seq_id, orf))

# Check if any ORFs were found
if not selected_ORFs:
    sys.exit("No ORFs found in the selected strand and reading frame")

# Find the longest ORF in the file
longest_ORF = max(
    selected_ORFs,
    key=lambda item: item[1]["length"]
)

print("\n===== ORF ANALYSIS =====")

print("Sequence strand: %s" % strand)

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

    print("Sequence strand: %s" % strand)

    print("Reading frame: %d" % reading_frame)

    print("Number of ORFs: %d" % len(identifier_ORFs))

    print("Longest ORF length: %d" % longest["length"])

    print("Starting position: %d" % longest["start"])

    print("Ending position: %d" % longest["end"])

else:

    print("No ORFs found for this identifier")


# Repeat analysis

n = int(input("\nEnter the repeat length: "))

repeats = findRepeats(dna_seq, n)

print("\n===== REPEAT ANALYSIS =====")

print("Repeat length: %d" % n)
print("Number of distinct repeats: %d" % len(repeats))

if repeats:

    max_frequency = max(repeats.values())

    most_frequent = []

    for substring in repeats:

        if repeats[substring] == max_frequency:

            most_frequent.append(substring)

    print("Most frequent repeats: %s" % most_frequent)

    print("Maximum frequency: %d" % max_frequency)

    print("Number of most frequent repeats: %d" % len(most_frequent))

    # Search for the frequency of specific repeats
    while True:

        substring = input("\nEnter a repeat to search (or exit): ")

        if substring.lower() == "exit":
            break

        substring = substring.upper()

        if len(substring) != n:
            print("Enter a sequence of length %d" % n)
            continue

        if substring in repeats:

            print("%s occurs %d times" % (
                substring, repeats[substring]
            ))

        else:
            print("The substring does not occur more than once")

else:

    print("No repeats of this length were found")
