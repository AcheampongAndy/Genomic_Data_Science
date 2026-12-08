#!/usr/bin/env python3
"""Generate the original tiny synthetic practice inputs locally.

No downloaded biological sequences or course datasets are used.
"""
from pathlib import Path


def generate_demo_data(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    reference = '>toy_ref_A synthetic sequence\nTACGTGCTAGCT\nTACGATGGCATGT\n>toy_ref_B synthetic sequence\nGATCCGTTACGA\n'
    reads = '@read_01\nTACGTG\n+\nIIIIII\n@read_02\nGCTAGC\n+\nIII555\n@read_03\nTACGA\n+\nII5!!\n@read_04\nTTTTTT\n+\n555555\n'

    files = {"reference.fasta": reference, "reads.fastq": reads}
    for name in files:
        path = folder / name
        if not path.exists():
            path.write_text(files[name], encoding="ascii")
        elif path.read_text(encoding="ascii") != files[name]:
            raise FileExistsError(f"Refusing to overwrite existing data: {path}")
    return folder


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "data"
    print("Synthetic practice data:", generate_demo_data(folder))
