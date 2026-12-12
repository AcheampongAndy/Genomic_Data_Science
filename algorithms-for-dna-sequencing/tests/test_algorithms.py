#!/usr/bin/env python3
"""Small reproducible checks for the public practice examples."""
from pathlib import Path
from importlib import import_module
from itertools import product
import os
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
for folder in sorted(root.glob('0[1-4]-*')):
    sys.path.insert(0, str(folder))
sys.path.insert(0, str(root))

from generate_demo_data import generate_demo_data

naive = import_module('07_naive_exact_matching').naive_match
bad = import_module('01_bad_character_rule').bad_character_search
bm = import_module('02_boyer_moore').boyer_moore
indexed = import_module('06_indexed_exact_matching').indexed_match
seed = import_module('09_pigeonhole_matching').seed_match
scan = import_module('08_hamming_distance').approximate_scan
edit = import_module('01_edit_distance').edit_distance
coverage = import_module('06_coverage').coverage
scs = import_module('01_shortest_superstring').shortest_superstring
read_fasta = import_module('03_parse_fasta').read_fasta
read_fastq = import_module('05_read_fastq').read_fastq


def test_matching():
    count = 0
    for n in range(1, 5):
        for bases in product('AC', repeat=n):
            text = ''.join(bases)
            for m in range(1, 4):
                for letters in product('AC', repeat=m):
                    pattern = ''.join(letters)
                    expected = []
                    for i in range(len(text)-len(pattern)+1):
                        if text[i:i+len(pattern)] == pattern:
                            expected.append(i)
                    for search in [naive, bad, bm]:
                        assert search(pattern, text)[0] == expected
                    assert indexed(pattern, text, 1) == expected
                    for limit in range(len(pattern)):
                        assert seed(pattern, text, limit) == scan(pattern, text, limit)
                    count += 1
    print('Exact and approximate matching cases:', count)


def test_small_examples():
    assert edit('', 'AG') == 2
    assert edit('ACT', 'AGT') == 1
    assert edit('GATT', 'GAT') == 1
    assert coverage(4, [(0, 2), (1, 3)]) == ([1, 2, 1, 1], 1.25)
    result = scs(['ACT', 'CTG', 'TGA'])
    assert len(result) == 5
    assert all(read in result for read in ['ACT', 'CTG', 'TGA'])
    with tempfile.TemporaryDirectory() as folder:
        folder = generate_demo_data(folder)
        assert len(read_fasta(folder / 'reference.fasta')) == 2
        assert len(read_fastq(folder / 'reads.fastq')) == 4
        invalid = folder / 'invalid.fastq'
        invalid.write_text('@read\nAC\n+\nI\n')
        try:
            read_fastq(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError('Invalid FASTQ was accepted')
    print('Edit distance, coverage, assembly and parsing: passed')


def test_demonstrations():
    env = dict(os.environ)
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    with tempfile.TemporaryDirectory() as folder:
        data = generate_demo_data(folder)
        scripts = sorted(root.glob('0[1-4]-*/*.py'))
        for script in scripts:
            args = [sys.executable, str(script)]
            if script.name == '03_parse_fasta.py':
                args.append(str(data / 'reference.fasta'))
            elif script.name in ('05_read_fastq.py', '06_read_quality_by_position.py'):
                args.append(str(data / 'reads.fastq'))
            elif script.name == '09_match_fastq_reads.py':
                args += [str(data / 'reference.fasta'), str(data / 'reads.fastq')]
            subprocess.run(args, cwd=root, check=True, capture_output=True, env=env)
    print('Numbered demonstrations passed:', len(scripts))


if __name__ == '__main__':
    test_matching()
    test_small_examples()
    test_demonstrations()
    print('All checks passed.')
