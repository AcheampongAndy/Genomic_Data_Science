#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
python3 - <<'EOF'
genome = {}
with open('demo_data/reference.fa') as f:
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            genome[name] = ''
        else:
            genome[name] += line
seq = genome['chrToy1']
exon1 = seq[100:200]
exon2 = seq[300:400]
print('Genomic span:',len(seq[100:400]))
print('Spliced transcript:',len(exon1+exon2))
print('First 10 bases:',exon1[:10])
EOF
