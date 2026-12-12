"""Laboratory 8.3: Read BLAST results and find significant matches."""

from pathlib import Path

folder = Path(__file__).resolve().parent

from Bio.Blast import NCBIXML

if not (folder / "blast_results.xml").is_file():
    raise SystemExit("Run the BLAST search in Laboratory 8.2 first.")

with open(folder / "blast_results.xml", encoding="utf-8") as file:
    record = NCBIXML.read(file)  # One query sequence

print("Number of alignments:", len(record.alignments))

threshold = 0.01
for alignment in record.alignments:
    for hsp in alignment.hsps:
        if hsp.expect < threshold:
            print("Sequence:", alignment.title)
            print("Subject length:", alignment.length)
            print("E-value:", hsp.expect)
            print("Query:  ", hsp.query)
            print("Match:  ", hsp.match)
            print("Subject:", hsp.sbjct)
            print()
