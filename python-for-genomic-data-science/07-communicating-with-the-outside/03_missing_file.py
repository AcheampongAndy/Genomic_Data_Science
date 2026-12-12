"""Laboratory 7.3: Handle a missing file."""

from pathlib import Path

folder = Path(__file__).resolve().parent

try:
    with open(folder / "missing.fa", encoding="utf-8") as file:
        print(file.read())
except FileNotFoundError:
    print("The requested file was not found.")
