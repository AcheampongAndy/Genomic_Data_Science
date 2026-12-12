"""Laboratory 7.6: Filter FASTA records using command-line options."""

import getopt
import sys

usage = "Usage: python3 filter_fasta.py [-l MIN_LENGTH] FILE"

try:
    options, files = getopt.getopt(sys.argv[1:], "hl:")
    settings = dict(options)
    if "-h" in settings:
        print(usage)
        sys.exit(0)
    if len(files) != 1:
        sys.exit(usage)
    minimum_length = int(settings.get("-l", 0))
    if minimum_length < 0:
        raise ValueError("Minimum length must be nonnegative")
except (getopt.GetoptError, ValueError) as error:
    sys.exit(str(error))

# Collect sequence lines belonging to each FASTA header.
records = {}
name = None
try:
    with open(files[0], encoding="utf-8") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError("Duplicate FASTA identifier: " + name)
                records[name] = ""
            elif name is None:
                raise ValueError("Missing FASTA header")
            else:
                records[name] += line
except (OSError, ValueError) as error:
    sys.exit(str(error))

# Display only sequences that meet the length requirement.
for name, dna in records.items():
    if len(dna) >= minimum_length:
        print(f">{name}\n{dna}")
