"""Generate the synthetic FASTA fixture used in the file-processing laboratories."""

from pathlib import Path

folder = Path(__file__).resolve().parent / "07-communicating-with-the-outside"
file = folder / "sample.fa"

if not file.exists():
    file.write_text('>sample_1 first example\nATGC\nGGTA\n>sample_2 second example\nCCGG\nTTAA\n', encoding="utf-8")
    print("Created:", file)
else:
    print("Existing file preserved:", file)
