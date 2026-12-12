"""Laboratory 7.5: Read a filename from the command line."""

import sys

if len(sys.argv) != 2:
    sys.exit("Usage: python3 show_file.py FILE")

filename = sys.argv[1]
try:
    with open(filename, encoding="utf-8") as file:
        print(file.read(), end="")
except OSError as error:
    sys.exit(str(error))
