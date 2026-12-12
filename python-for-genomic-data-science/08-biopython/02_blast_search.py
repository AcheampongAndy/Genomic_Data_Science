"""Laboratory 8.2: Search for a DNA sequence using BLAST."""

from pathlib import Path

folder = Path(__file__).resolve().parent

from Bio.Blast import NCBIWWW

if not (folder / "query.fa").is_file():
    raise SystemExit("Add a suitable public DNA sequence to query.fa first.")

with open(folder / "query.fa", encoding="utf-8") as file:
    query = file.read()

# Search nucleotide sequences against a nucleotide database.
with NCBIWWW.qblast("blastn", "nt", query, format_type="XML") as handle:
    with open(folder / "blast_results.xml", "w", encoding="utf-8") as output:
        output.write(handle.read())
