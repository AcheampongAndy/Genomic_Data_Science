"""Laboratory 7.1: Write, read and append to a text file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

with open(folder / "sequence.txt", "w", encoding="utf-8") as file:
    file.write("ATGC\n")

with open(folder / "sequence.txt", "a", encoding="utf-8") as file:
    file.write("GGCC\n")

with open(folder / "sequence.txt", "r", encoding="utf-8") as file:
    print(file.read(), end="")
