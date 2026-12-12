"""Laboratory 7.7: Use standard input, output and error streams."""

import sys

sequence = sys.stdin.read().strip().upper()
if not sequence:
    sys.stderr.write("No sequence was provided.\n")
    sys.exit(1)
sys.stdout.write(f"Length: {len(sequence)}\n")
