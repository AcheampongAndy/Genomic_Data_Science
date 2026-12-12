"""Laboratory 7.2: Read lines and move back to the beginning of a file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

with open(folder / "sequence.txt", encoding="utf-8") as file:
    print(file.readline().strip())
    file.seek(0)
    for line in file:
        print(line.strip())
